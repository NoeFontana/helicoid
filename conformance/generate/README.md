# Reference generator

Computes the conformance corpus from **definitions** with mpmath at 120 digits, never from the
closed forms in `docs/NUMERICS.md` (`docs/decisions/0006`). See `docs/PHASE1.md` §4 for the
normative record schemas, function id catalogue (§4.3), and stratum definitions (§4.4).

## Commands

Run from the workspace root with `just` (or `uv run --frozen` inside `conformance/generate/`):

```sh
just corpus           # regenerate ../corpus/ using .memo (pass `fresh` to run every task)
just corpus-check     # corpus-verify + byte-identical corpus-regen + corpus-test
just corpus-verify    # fast check: manifest matches this generator and every file SHA-256
just corpus-key       # print cache key (generator identity + interpreter + manifest)
just corpus-test      # run generator unit tests (one test class per core)
just corpus-deep      # generate git-ignored ../corpus-deep/ (64-record strata, 0088)
just atan-fit         # regenerate crates/helicoid-linalg/src/math/generated.rs (0105)
```

Direct CLI (`cd conformance/generate`):

```sh
uv run --frozen python -m gen list
uv run --frozen python -m gen all --out ../corpus --memo .memo [--fresh] [--audit 0.02] [--jobs N]
uv run --frozen python -m gen shard --memo .memo --index 0 --count 6 --export DIR [--fresh]
uv run --frozen python -m gen verify --corpus ../corpus
```

## Module layout

- `pyproject.toml`, `uv.lock`, `.python-version`: CPython 3.12 with pinned `mpmath` (no `numpy` or `gmpy2`).
- `gen/cli.py`, `gen/__main__.py`: CLI entrypoints (`list`, `all`, `shard`, `verify`, `key`, `deep`).
- `gen/registry.py`: `FUNCTIONS` map of `FunctionSpec` definitions (`docs/PHASE1.md` §4.3).
- `gen/strata.py`: stratum catalogues (`SCALAR_THETA_STRATA`, `QUAT_STRATA`, `SEN3_STRATA`, `SE2_STRATA`, `Drawn`).
- `gen/precision.py`, `gen/rng.py`, `gen/fmt.py`: `mp.dps = 120` (recheck at 150), `to_f64`/`to_f32`, `splitmix64` streams, hex-float/decimal/matrix formatting.
- `gen/corpus.py`, `gen/manifest.py`, `gen/memo.py`: task parallelization, 150-digit recheck, `MANIFEST.json`, and task memoization.
- `gen/{coeff,series,switchref,sim3coeff}.py` & `gen/check.py`: scalar coefficients, exact series, and switch reference grids.
- `gen/{so2,so3,se2,sen3,sim3,geodesic,charts,s2,inv_act,gaussian,chordal,frame,spline}.py` & `gen/check_*.py`: Lie group/geometry evaluators and independent cross-checks.
- `gen/{cubic,eig,eig_sym,svd,polar,rq,chol,quat,mat2,real,dense}.py` & `gen/check_{linalg,real}.py`: linear algebra / `Real` evaluators and cross-checks.
- `fit/`: `atan2.py` polynomial table generator (`0105`).
- `tests/`: `parallel.py` and `test_*.py` unit tests.

## Mechanics

- **Guard digits (`gen/coeff.py`, `gen/precision.py`):** Cancelling definitions evaluate via `coeff.stable` at doubling guard precision until consecutive evaluations agree to 120 digits. At least 1% of every stratum (minimum 1 record) is recomputed at 150 digits and must agree to 40 relative digits. Rounding uses exact integer true division (`to_f64`, `to_f32`), never `float(mpf)`.
- **Streams (`gen/rng.py`):** Each stratum draws from an independent `splitmix64` stream seeded by SHA-256 of `helicoid/<stratum>/<purpose>`, so adding a function id or stratum never reorders existing inputs.
- **Memoization (`gen/memo.py`, `docs/decisions/0108`):** Each `(id, stratum)` task is keyed on executed `gen/` files (`sys.monitoring`), their static import closure, spec/stratum description, and interpreter/mpmath/platform versions. Unchanged tasks replay from git-ignored `.memo/` with a 2% random `--audit`; any mismatch fails and marks `.memo/STALE` until a `--fresh` run.
- **CI sharding (`gen/cli.py`, `docs/decisions/0121`):** `gen shard` partitions tasks deterministically by `sha256(task_name) % count`. CI runs 6 `corpus-shard` jobs and joins them via `just corpus-regen memo 0`. Pull requests skip regeneration when `gen key` matches `main`'s verified cache.

## Adding a function id

1. Implement `evaluate(inputs) -> outputs` in a `gen/` math module from the mathematical definition at the current `mp.dps`, never from `docs/NUMERICS.md` closed forms.
2. Register a `FunctionSpec` in `gen/registry.py` (`FUNCTIONS`) with its strata and input builder; any new stratum family belongs in `gen/strata.py` with a backing decision record first.
3. Add a `check` cross-check and unit tests in `tests/`; document the id and strata in `docs/PHASE1.md` §4.3–§4.4 (respecting the 100 MiB budget of `0118`).
4. Run `just corpus` and `just corpus-check`, and commit the updated corpus and manifest.
