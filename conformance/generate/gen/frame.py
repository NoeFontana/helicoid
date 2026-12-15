"""`so3_from_x_z` and `so3_from_x_z_jac` (docs/decisions/0123 decision 6): the frame of an exact
axis `x` and a hint `z`, its sine, its mask, and its Jacobians, from the definition.

The definition on the stored inputs (docs/NUMERICS.md section 23, maths/so3.md SO.16-SO.17):
x^ = x/|x|, z^ the normalized z - (z.x^)x^, y^ = z^ x x^, R = [x^ y^ z^], at the working
precision; `q` its quaternion (`so3.quaternion_of`, w > 0), sin psi = |z x x|/(|z||x|), and `valid`
decided in rationals: every input finite, x != 0 and z x x != 0 exactly. The Jacobians are SO.17's
calculus formula, the right ones in the frame's own axes,

    dd/dx = [cot psi y^T; -z^T; y^T] / |x|,    dd/dz = -[y^T; 0; 0] / (|z| sin psi),

the left ones R times these; `check_frame` holds them to `mp.diff` of the definition. Where `valid`
is 0 no rotation is the reference: `q`, the sine and every Jacobian are stored 0, and the metric
weighs the rotation 0 there. A record with a non-finite input (`nonfinite`) stores the same zeros:
its inputs declare its answer non-finite (docs/NUMERICS.md section 11), and the corpus spells them
`nan`, `inf` and `-inf`, as `float.hex` does.

Strata, 12 records each (64 in the deep tier), then the binary32 ones on their own streams:

- `psi:<p>`, p in {1e-12, 1e-8, 1e-4, 1e-1, pi/2, pi-1e-4, pi-1e-8}: x uniform on S2 times a norm
  uniform in [1/2, 2], z at the angle p from x before rounding (its direction x^ cos p + e sin p,
  e uniform in the plane orthogonal to x^), its norm uniform in [1/2, 2].
- `scale:x:1e-150`, `scale:x:1e150`, `scale:z:1e-150`, `scale:z:1e150`, `scale:both:1e150`: the
  pair at psi = 0.7 with the named input (or both) times that power of ten.
- `exact:parallel`: z = r x exactly, x of integers below 2^10 times a power of two, r a power of
  two on even records and an odd integer below 2^10 over a power of two on odd ones, its sign
  drawn: every product exact at both precisions.
- `exact:zero-x`: x = 0 (signs of the zeros drawn), z drawn; `exact:zero-z`: the converse.
- `nonfinite`: one entry of x or z NaN, +inf or -inf, cycling through the six slots and three
  values.

The binary32 strata stop at `psi:1e-6` and `scale:*:1e+-30`: `psi:1e-6`, `psi:1e-4`, `psi:1e-1`,
`psi:pi/2`, `psi:pi-1e-4`, `scale:x:1e-30`, `scale:x:1e30`, `scale:z:1e-30`, `scale:z:1e30`,
`scale:both:1e30`, and the four `exact:*` and `nonfinite` twins, which read their namesakes'
streams: their values are binary32 already.
"""

import math
from fractions import Fraction

from mpmath import mp, mpf

from . import so3
from .fmt import Mat
from .strata import Draw, deep, drawn_strata

N_RECORDS = deep(12)
PSI_F64 = ("1e-12", "1e-8", "1e-4", "1e-1", "pi/2", "pi-1e-4", "pi-1e-8")
PSI_F32 = ("1e-6", "1e-4", "1e-1", "pi/2", "pi-1e-4")
SCALES = (("x", "1e-150"), ("x", "1e150"), ("z", "1e-150"), ("z", "1e150"), ("both", "1e150"))
SCALES_F32 = (("x", "1e-30"), ("x", "1e30"), ("z", "1e-30"), ("z", "1e30"), ("both", "1e30"))
SCALE_PSI = mpf("0.7")
NONFINITE = (math.nan, math.inf, -math.inf)


def _psi(p: str):
    if p == "pi/2":
        return mp.pi / 2
    if p.startswith("pi-"):
        return mp.pi - mpf(p[3:])
    return mpf(p)


def _direction(rng) -> list:
    """Uniform on S2, unrounded."""
    z = 2 * mpf(rng.uniform()) - 1
    a = 2 * mp.pi * mpf(rng.uniform())
    r = mp.sqrt(1 - z * z)
    return [r * mp.cos(a), r * mp.sin(a), z]


def _orthogonal(u: list, rng) -> list:
    """A unit vector uniform in the plane orthogonal to the unit `u`."""
    a = [mpf(1), 0, 0] if abs(u[0]) < mpf("0.9") else [0, mpf(1), 0]
    e1 = so3.normalize([ai - sum(x * y for x, y in zip(a, u)) * ui for ai, ui in zip(a, u)])
    e2 = [u[1] * e1[2] - u[2] * e1[1], u[2] * e1[0] - u[0] * e1[2], u[0] * e1[1] - u[1] * e1[0]]
    t = 2 * mp.pi * mpf(rng.uniform())
    return [mp.cos(t) * p + mp.sin(t) * q for p, q in zip(e1, e2)]


def _pair(draw: Draw, psi, sx=mpf(1), sz=mpf(1)) -> dict:
    """x and z at the angle `psi`, norms uniform in [1/2, 2], times `sx` and `sz`, rounded once."""
    rx, rz, rn = draw.stream("x"), draw.stream("z"), draw.stream("norm")

    def one() -> dict:
        u = _direction(rx)
        e = _orthogonal(u, rz)
        nx = mpf(1) / 2 + mpf(3) / 2 * mpf(rn.uniform())
        nz = mpf(1) / 2 + mpf(3) / 2 * mpf(rn.uniform())
        z = [mp.cos(psi) * a + mp.sin(psi) * b for a, b in zip(u, e)]
        return {
            "x": [draw.round(sx * nx * c) for c in u],
            "z": [draw.round(sz * nz * c) for c in z],
        }

    return one


def _psi_stratum(p: str):
    def make(draw: Draw, n: int) -> list[dict]:
        one = _pair(draw, _psi(p))
        return [one() for _ in range(n)]

    return make


def _scale_stratum(which: str, s: str):
    def make(draw: Draw, n: int) -> list[dict]:
        k = mpf(s)
        sx = k if which in ("x", "both") else mpf(1)
        sz = k if which in ("z", "both") else mpf(1)
        one = _pair(draw, SCALE_PSI, sx, sz)
        return [one() for _ in range(n)]

    return make


def _parallel(draw: Draw, n: int) -> list[dict]:
    """z = r x exactly: x of integers below 2^10 times 2^e, r = +-2^k or +-(odd below 2^10)/2^k."""
    rng = draw.stream("parallel")
    out = []
    for i in range(n):
        e = int(21 * rng.uniform()) - 10
        x = [(int(2**11 * rng.uniform()) - 2**10) * 2.0**e for _ in range(3)]
        if all(c == 0 for c in x):
            x[0] = 2.0**e
        k = int(13 * rng.uniform()) - 6
        num = 1 if i % 2 == 0 else 2 * int(2**9 * rng.uniform()) + 1
        r = (-1 if rng.uniform() < 0.5 else 1) * num * 2.0**k
        z = [r * c for c in x]
        for a, c in zip(z, x):
            if Fraction(a) != Fraction(r) * Fraction(c):
                raise ArithmeticError(f"exact:parallel: {r} * {c} is not exact")
        out.append({"x": x, "z": z})
    return out


def _zero(which: str):
    def make(draw: Draw, n: int) -> list[dict]:
        rng, rd, rn = draw.stream("signs"), draw.stream("dir"), draw.stream("norm")
        out = []
        for _ in range(n):
            zero = [-0.0 if rng.uniform() < 0.5 else 0.0 for _ in range(3)]
            nv = mpf(1) / 2 + mpf(3) / 2 * mpf(rn.uniform())
            v = [draw.round(nv * c) for c in _direction(rd)]
            out.append({"x": zero, "z": v} if which == "x" else {"x": v, "z": zero})
        return out

    return make


def _nonfinite(draw: Draw, n: int) -> list[dict]:
    rd, rn = draw.stream("dir"), draw.stream("norm")
    out = []
    for i in range(n):
        vs = []
        for _ in range(2):
            nv = mpf(1) / 2 + mpf(3) / 2 * mpf(rn.uniform())
            vs.append([draw.round(nv * c) for c in _direction(rd)])
        slot = i % 6
        vs[slot // 3][slot % 3] = NONFINITE[(i // 6 + i) % 3]
        out.append({"x": vs[0], "z": vs[1]})
    return out


def _exact() -> list[tuple[str, object, int, bool]]:
    return [
        ("exact:parallel", _parallel, N_RECORDS, True),
        ("exact:zero-x", _zero("x"), N_RECORDS, True),
        ("exact:zero-z", _zero("z"), N_RECORDS, True),
        ("nonfinite", _nonfinite, N_RECORDS, True),
    ]


def _strata():
    binary64 = [
        *((f"psi:{p}", _psi_stratum(p), N_RECORDS) for p in PSI_F64),
        *((f"scale:{w}:{s}", _scale_stratum(w, s), N_RECORDS) for w, s in SCALES),
        *((name, make, n) for name, make, n, _ in _exact()),
    ]
    binary32 = [
        *((f"psi:{p}", _psi_stratum(p), N_RECORDS, p in PSI_F64) for p in PSI_F32),
        *((f"scale:{w}:{s}", _scale_stratum(w, s), N_RECORDS, False) for w, s in SCALES_F32),
        *_exact(),
    ]
    return drawn_strata(binary64, binary32)


STRATA = _strata()


# --- the reference ---------------------------------------------------------------------------


def finite(inputs: dict) -> bool:
    return all(math.isfinite(c) for c in inputs["x"] + inputs["z"])


def _cross(a, b) -> list:
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def valid(inputs: dict) -> bool:
    """Every input finite, x != 0 and z x x != 0, in rationals."""
    if not finite(inputs):
        return False
    x = [Fraction(c) for c in inputs["x"]]
    z = [Fraction(c) for c in inputs["z"]]
    return any(c != 0 for c in x) and any(c != 0 for c in _cross(z, x))


def frame(x: list, z: list) -> tuple:
    """(x^, y^, z^, sin psi, |x|, |z|) of mpf inputs at the current precision, by the definition."""
    nx, nz = so3.norm(x), so3.norm(z)
    xh = [c / nx for c in x]
    d = sum(a * b for a, b in zip(z, xh))
    v = [a - d * b for a, b in zip(z, xh)]
    zh = [c / so3.norm(v) for c in v]
    yh = _cross(zh, xh)
    return xh, yh, zh, so3.norm(_cross(z, x)) / (nz * nx), nx, nz


def _rows(rows: list) -> Mat:
    """A 3x3 from its rows, column-major."""
    return Mat((3, 3), [rows[i][j] for j in range(3) for i in range(3)])


def _left(R: list, J: list) -> list:
    """R J, by rows."""
    return [[sum(R[i][k] * J[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def _signed_cot(x, z):
    """cot psi with its sign: (z.x)/|z x x|."""
    return sum(a * b for a, b in zip(z, x)) / so3.norm(_cross(z, x))


def _mp(inputs: dict) -> tuple:
    return [mpf(c) for c in inputs["x"]], [mpf(c) for c in inputs["z"]]


def from_x_z(inputs: dict) -> dict:
    if not valid(inputs):
        return {"q": [mpf(0)] * 4, "sin": mpf(0), "valid": mpf(0)}
    x, z = _mp(inputs)
    xh, yh, zh, s, _, _ = frame(x, z)
    q = so3.quaternion_of([[xh[i], yh[i], zh[i]] for i in range(3)])
    return {"q": q, "sin": s, "valid": mpf(1)}


FIELDS = ("Jx_r", "Jz_r", "Jx_l", "Jz_l")


def from_x_z_jac(inputs: dict) -> dict:
    zero = Mat((3, 3), [mpf(0)] * 9)
    if not valid(inputs):
        return {**{k: zero for k in FIELDS}, "sin": mpf(0), "valid": mpf(0)}
    x, z = _mp(inputs)
    xh, yh, zh, s, nx, nz = frame(x, z)
    cot = _signed_cot(x, z)
    jx = [[cot * c / nx for c in yh], [-c / nx for c in zh], [c / nx for c in yh]]
    jz = [[-c / (nz * s) for c in yh], [mpf(0)] * 3, [mpf(0)] * 3]
    R = [[xh[i], yh[i], zh[i]] for i in range(3)]
    blocks = (jx, jz, _left(R, jx), _left(R, jz))
    return {**{k: _rows(b) for k, b in zip(FIELDS, blocks)}, "sin": s, "valid": mpf(1)}
