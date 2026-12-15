"""Corpus assembly: one JSONL file per function id, records in canonical stratum order."""

import dataclasses
import gzip
import hashlib
import json
import math
import os
import shutil
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from mpmath import mp, mpf

from . import fmt, manifest, memo, series, sim3coeff, switchref
from .fmt import Mat
from .manifest import Built
from .precision import RECHECK_DIGITS, RECHECK_DPS, is_binary32, setup
from .registry import FUNCTIONS, FunctionSpec
from .strata import DEEP, Stratum


class RecheckError(Exception):
    pass


class BinaryError(Exception):
    pass


def _flat(value) -> list:
    if isinstance(value, Mat):
        return list(value.data)
    return list(value) if isinstance(value, (list, tuple)) else [value]


def recheck_indices(n: int) -> set[int]:
    """Evenly spaced, at least 1% of a stratum and at least one record of every stratum."""
    m = max(1, -(-n // 100))
    return {(2 * j + 1) * n // (2 * m) for j in range(m)}


def evaluate(spec: FunctionSpec, inputs: dict, f32: bool) -> dict:
    """The reference: of the inputs alone, or for a conversion (0087) at the precision too."""
    return spec.evaluate(inputs, f32) if spec.converts else spec.evaluate(inputs)


def recheck(spec: FunctionSpec, inputs: dict, out: dict, f32: bool = False) -> None:
    with mp.workdps(RECHECK_DPS):
        hi = evaluate(spec, inputs, f32)
    if out.keys() != hi.keys():
        raise RecheckError(f"{spec.name} {inputs}: outputs {sorted(out)} vs {sorted(hi)}")
    tol = mpf(10) ** -RECHECK_DIGITS
    for key, value in out.items():
        lo_values, hi_values = _flat(value), _flat(hi[key])
        if len(lo_values) != len(hi_values):
            raise RecheckError(f"{spec.name} {key} {inputs}: {len(lo_values)} vs {len(hi_values)}")
        for a, b in zip(lo_values, hi_values, strict=True):
            if abs(a - b) > tol * max(abs(a), abs(b)):
                raise RecheckError(f"{spec.name} {key} {inputs}: dps disagreement, {a} vs {b}")


def recheck_stratum(
    spec: FunctionSpec, inputs: list[dict], outs: list[dict], f32: bool = False
) -> int:
    """Recheck the picked records of one stratum; how many is what the manifest reports."""
    picks = sorted(recheck_indices(len(inputs)))
    for i in picks:
        recheck(spec, inputs[i], outs[i], f32)
    return len(picks)


def _encode(values: dict, one) -> dict:
    """A vector is an array; a `Mat` is its column-major array beside a `"shape"` key: `[r, c]`
    where the part holds one `Mat`, so no record of one moves, and `{field: [r, c], ...}` where it
    holds several (docs/decisions/0101 decision 8)."""
    if "shape" in values:
        raise ValueError(f"a field named `shape` in a record part: {sorted(values)}")
    out: dict = {}
    shapes: dict = {}
    for k, v in values.items():
        if isinstance(v, Mat):
            out[k], shapes[k] = [one(x) for x in v.data], list(v.shape)
        else:
            out[k] = [one(x) for x in v] if isinstance(v, (list, tuple)) else one(v)
    if shapes:
        out["shape"] = next(iter(shapes.values())) if len(shapes) == 1 else shapes
    return out


def require_binary32(spec: FunctionSpec, stratum: Stratum, inputs: list[dict]) -> None:
    """Every input of an `@f32` stratum is exactly a binary32, so a binary32 subject receives it
    by a lossless cast and the reference is the function at what it evaluates (0016). A NaN is
    one too, though it compares equal to nothing (0123's `nonfinite`)."""
    for inp in inputs:
        for key, value in inp.items():
            for x in _flat(value):
                if not (is_binary32(x) or math.isnan(x)):
                    raise BinaryError(f"{spec.name} {stratum.name}: {key} = {x.hex()}")


def _build_stratum(spec: FunctionSpec, stratum: Stratum) -> tuple[list[dict], int]:
    """The records of one stratum (without their ids) and how many were rechecked."""
    setup()
    inputs = spec.inputs(stratum)
    if stratum.f32 and not spec.converts:
        require_binary32(spec, stratum, inputs)
    outs = [evaluate(spec, inp, stratum.f32) for inp in inputs]
    rechecked = recheck_stratum(spec, inputs, outs, stratum.f32)
    if spec.check is not None:
        for inp, out in zip(inputs, outs, strict=True):
            spec.check(inp, out)
    records = [
        {"stratum": stratum.name, "in": _encode(inp, fmt.hex_float), "out": _encode(out, fmt.dec30)}
        for inp, out in zip(inputs, outs, strict=True)
    ]
    return records, rechecked


def _assemble(parts: list[tuple[list[dict], int]]) -> tuple[bytes, int, int]:
    lines = []
    for records, _ in parts:
        lines += [fmt.dumps({"id": len(lines) + i, **r}) + "\n" for i, r in enumerate(records)]
    return "".join(lines).encode(), len(lines), sum(n for _, n in parts)


def build(spec: FunctionSpec, only: set[str] | None = None) -> tuple[bytes, int, int]:
    """(file bytes, record count, rechecked count). `only` restricts strata (tests)."""
    return _assemble(
        [_build_stratum(spec, s) for s in spec.strata if only is None or s.name in only]
    )


def _registered(name: str, stratum: str, cache: memo.Memo | None = None) -> tuple[list, str]:
    """A worker's task: names only, since a spec holds lambdas and does not pickle. Its value is
    `[records, rechecked]`, and how it was had (`memo.run`)."""
    setup()
    spec = FUNCTIONS[name]
    s = next(s for s in spec.strata if s.name == stratum)
    named = (dataclasses.replace(spec, strata=()), s)
    return memo.run(cache, (name, stratum), named, lambda: list(_build_stratum(spec, s)))


# The files `write` builds beside the registry's: (builder, kind). Each is one task.
SPECIAL = {
    "coeff_series.jsonl": (series.build, "series"),
    "coeff_switch_ref.jsonl": (switchref.build, "switch-ref"),
    "sim3_series.jsonl": (sim3coeff.build_series, "series"),
    "sim3_ref.jsonl": (sim3coeff.build_ref, "switch-ref"),
}
# Above every stratum's count, so the pool starts them first: each is one long task.
SPECIAL_WEIGHT = 10**9


def _special(file: str, cache: memo.Memo | None = None) -> tuple[list, str]:
    """A worker's task: one of `SPECIAL`, as `[text, records, checked]`."""
    setup()
    builder, _ = SPECIAL[file]

    def compute() -> list:
        data, n, checked = builder()
        return [data.decode(), n, checked]

    return memo.run(cache, ("@file", file), builder, compute)


# A task: (kind, name, stratum, weight). `kind` is "id" for one (id, stratum) of the registry and
# "file" for one of `SPECIAL`; the weight orders the pool, largest first.
Task = tuple[str, str, str, int]


def tasks(specials: bool = False) -> list[Task]:
    """Every task of a run in catalogue order: one per (id, stratum), then with `specials` each
    file of `SPECIAL`."""
    out = [("id", name, s.name, s.count) for name, spec in FUNCTIONS.items() for s in spec.strata]
    if specials:
        out += [("file", file, "", SPECIAL_WEIGHT) for file in SPECIAL]
    return out


def memo_name(task: Task) -> tuple[str, str]:
    """The name the memo keeps a task's entry under (`memo.run`)."""
    kind, name, stratum, _ = task
    return (name, stratum) if kind == "id" else ("@file", name)


def run_tasks(todo: list[Task], jobs: int | None, cache: memo.Memo | None) -> list[tuple]:
    """Each task's `(value, how)` in `todo`'s order, run on `jobs` workers (default: every core),
    largest first."""

    def call(kind: str, name: str, stratum: str):
        return (_registered, name, stratum, cache) if kind == "id" else (_special, name, cache)

    jobs = jobs or os.cpu_count() or 1
    if jobs == 1:
        return [f(*args) for f, *args in (call(k, n, s) for k, n, s, _ in todo)]
    with ProcessPoolExecutor(jobs) as pool:
        futures = {
            i: pool.submit(*call(k, n, s))
            for i, (k, n, s, _) in sorted(enumerate(todo), key=lambda t: -t[1][3])
        }
        return [futures[i].result() for i in range(len(todo))]


def build_all(
    jobs: int | None = None,
    cache: memo.Memo | None = None,
    specials: bool = False,
    stats: Counter | None = None,
) -> dict[str, tuple[bytes, int, int]]:
    """Every registered id, and with `specials` every file of `SPECIAL`, keyed by file name then.
    One task per (id, stratum) or file, joined in catalogue order: the bytes are those of a serial
    run whatever `jobs` and whatever `cache` replays. `stats` counts the tasks by how they were
    had."""
    todo = tasks(specials)
    results = run_tasks(todo, jobs, cache)
    if stats is not None:
        stats.update(how for _, how in results)
    parts: dict[str, list] = {name: [] for name in FUNCTIONS}
    out: dict[str, tuple[bytes, int, int]] = {}
    for (kind, name, _, _), (value, _) in zip(todo, results, strict=True):
        if kind == "id":
            parts[name].append(tuple(value))
        else:
            out[name] = (value[0].encode(), value[1], value[2])
    return {**{name: _assemble(p) for name, p in parts.items()}, **out}


def shard_of(task: Task, count: int) -> int:
    """The shard of `count` that runs `task`: a hash of its memo name, so every job of a run
    agrees with no plan passed between them, and a shard's cost is a uniform sample of the run's
    (docs/decisions/0121)."""
    digest = hashlib.sha256("\0".join(memo_name(task)).encode()).digest()
    return int.from_bytes(digest[:8], "big") % count


def fill_shard(
    cache: memo.Memo,
    index: int,
    count: int,
    export: Path,
    jobs: int | None = None,
    stats: Counter | None = None,
) -> int:
    """Run shard `index` of `count` through `cache`, then copy each of its tasks' entries to
    `export`: what a later run replays from (docs/decisions/0121). The number of tasks run."""
    if not 0 <= index < count:
        raise ValueError(f"shard {index} of {count}")
    mine = [t for t in tasks(specials=True) if shard_of(t, count) == index]
    results = run_tasks(mine, jobs, cache)
    if stats is not None:
        stats.update(how for _, how in results)
    export.mkdir(parents=True, exist_ok=True)
    for task in mine:
        entry = memo.entry(cache, memo_name(task))
        if entry.is_file():
            shutil.copyfile(entry, export / entry.name)
    return len(mine)


class PrefixError(Exception):
    pass


def _by_stratum(data: bytes) -> dict[str, list[str]]:
    """A file's records per stratum, in order, each without its `id`: what nesting compares."""
    out: dict[str, list[str]] = {}
    for line in data.decode().splitlines():
        record = json.loads(line)
        record.pop("id")
        out.setdefault(record["stratum"], []).append(fmt.dumps(record))
    return out


def check_prefix(name: str, committed: bytes, deep: bytes) -> None:
    """Every committed stratum of `name` is the first records of its deep namesake, byte for byte
    but the id, and the deep file has no stratum the committed one lacks (docs/decisions/0088)."""
    wide, narrow = _by_stratum(deep), _by_stratum(committed)
    if list(wide) != list(narrow):
        raise PrefixError(f"{name}: strata {list(narrow)} committed, {list(wide)} deep")
    for stratum, records in narrow.items():
        if wide[stratum][: len(records)] != records:
            raise PrefixError(f"{name} {stratum}: the committed records are not the deep prefix")


def write_deep(out_dir: Path, committed: Path, jobs: int | None = None) -> dict[str, Built]:
    """The deep tier (docs/decisions/0088): every id whose records grow under
    HELICOID_CORPUS_DEEP=1, each checked against the committed corpus with [`check_prefix`], and
    the manifest of those files alone. The series and switch references do not grow."""
    if not DEEP:
        raise SystemExit("gen deep draws the deep tier: run it with HELICOID_CORPUS_DEEP=1")
    listed = json.loads((committed / "MANIFEST.json").read_text())["files"]
    files: dict[str, Built] = {}
    for name, built in build_all(jobs).items():
        file = f"{name}.jsonl"
        if built[1] == listed[file]["records"]:
            continue
        check_prefix(name, (committed / file).read_bytes(), built[0])
        files[file] = Built(*built)
    out_dir.mkdir(parents=True, exist_ok=True)
    for stale in [*out_dir.glob("*.jsonl"), *out_dir.glob("*.jsonl.gz")]:
        if not stale.name.endswith(".gz") or stale.name.removesuffix(".gz") not in files:
            stale.unlink()
    for name, built in files.items():
        (out_dir / f"{name}.gz").write_bytes(gzip.compress(built.data, compresslevel=6, mtime=0))
    (out_dir / "MANIFEST.json").write_bytes(manifest.render(files))
    return files


def write(
    out_dir: Path,
    jobs: int | None = None,
    cache: memo.Memo | None = None,
    stats: Counter | None = None,
) -> dict[str, Built]:
    """Write every file and the manifest; a `*.jsonl` no function id owns any more is removed.
    Refused under HELICOID_CORPUS_DEEP=1, whose sample counts would rewrite the committed corpus at
    the deep tier's size (docs/decisions/0088). `cache` and `stats` are `build_all`'s."""
    if DEEP:
        raise SystemExit(
            "gen all writes the committed corpus: unset HELICOID_CORPUS_DEEP, or run `gen deep`"
        )
    out_dir.mkdir(parents=True, exist_ok=True)
    built = build_all(jobs, cache, specials=True, stats=stats)
    files = {f"{name}.jsonl": Built(*built[name]) for name in FUNCTIONS}
    files.update({file: Built(*built[file], kind=kind) for file, (_, kind) in SPECIAL.items()})
    for stale in out_dir.glob("*.jsonl"):
        if stale.name not in files:
            stale.unlink()
    for name, built in files.items():
        (out_dir / name).write_bytes(built.data)
    (out_dir / "MANIFEST.json").write_bytes(manifest.render(files))
    return files
