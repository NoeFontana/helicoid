"""Generation-time cross-checks of `so3_from_x_z` and `so3_from_x_z_jac` (docs/decisions/0123), at
twice the working precision, to 100 digits, by properties that fix the outputs without the route
that computed them:

- `so3_from_x_z`: `valid` is the rational test's; where it is 1, `q` is unit, R(q) e_x is x's
  direction, R(q) e_z is orthogonal to x, in the plane of x and z and on z's side
  ((R e_z).z > 0), and sin psi squared is |z x x|^2/(|z|^2|x|^2) in rationals; where it is 0, every
  output is 0.
- `so3_from_x_z_jac`: where `valid` is 1, each block against `mp.diff` of the definition's
  rotation in each of the six input coordinates, delta = vee(R^T dR) on the right and
  vee(dR R^T) on the left, to 1e-60 of the block's size 1/(|v| sin psi); the sine and mask as
  `so3_from_x_z`'s; where `valid` is 0, every block is 0.
"""

from fractions import Fraction

from mpmath import mp, mpf

from . import so3
from .check_linalg import CrossCheckError, _within
from .frame import _cross, frame, valid
from .precision import DPS


def _zero(out: dict) -> None:
    for key, value in out.items():
        values = value.data if hasattr(value, "data") else value
        values = values if isinstance(values, list) else [values]
        if any(c != 0 for c in values):
            raise CrossCheckError(f"so3_from_x_z: no frame, yet `{key}` = {values}")


def _common(inputs: dict, out: dict) -> bool:
    """The mask against the rational test and the sine against the rational |z x x|^2; whether
    the record has a frame."""
    ok = valid(inputs)
    if out["valid"] != int(ok):
        raise CrossCheckError(f"so3_from_x_z: valid {out['valid']}, the rational test {ok}")
    if not ok:
        _zero(out)
        return False
    x = [Fraction(c) for c in inputs["x"]]
    z = [Fraction(c) for c in inputs["z"]]
    n2 = lambda v: sum(c * c for c in v)
    s2 = n2(_cross(z, x)) / (n2(z) * n2(x))
    with mp.workdps(2 * DPS):
        exact = mpf(s2.numerator) / s2.denominator
        _within("so3_from_x_z: sin^2", abs(out["sin"] ** 2 - exact), 1)
    return True


def so3_from_x_z(inputs: dict, out: dict) -> None:
    if not _common(inputs, out):
        return
    with mp.workdps(2 * DPS):
        q = out["q"]
        _within("so3_from_x_z: |q| - 1", abs(so3.norm(q) - 1), 1)
        R = so3.rot(so3.normalize(q))
        ex, ez = [R[i][0] for i in range(3)], [R[i][2] for i in range(3)]
        x, z = [mpf(c) for c in inputs["x"]], [mpf(c) for c in inputs["z"]]
        xh = so3.normalize(x)
        _within("so3_from_x_z: R e_x along x", so3.norm(_cross(ex, xh)), 1)
        if sum(a * b for a, b in zip(ex, xh)) <= 0:
            raise CrossCheckError("so3_from_x_z: R e_x against x")
        _within("so3_from_x_z: R e_z orthogonal to x", abs(sum(a * b for a, b in zip(ez, xh))), 1)
        zh = so3.normalize(z)
        normal = so3.normalize(_cross(xh, zh))
        _within("so3_from_x_z: R e_z in the plane of x, z", abs(sum(a * b for a, b in zip(ez, normal))), 1)
        if sum(a * b for a, b in zip(ez, z)) <= 0:
            raise CrossCheckError("so3_from_x_z: R e_z is not on z's side")


def _rotation(x: list, z: list) -> list:
    xh, yh, zh, *_ = frame(x, z)
    return [[xh[i], yh[i], zh[i]] for i in range(3)]


def _vee_skew(A: list) -> list:
    return [(A[2][1] - A[1][2]) / 2, (A[0][2] - A[2][0]) / 2, (A[1][0] - A[0][1]) / 2]


def so3_from_x_z_jac(inputs: dict, out: dict) -> None:
    if not _common(inputs, out):
        return
    with mp.workdps(2 * DPS):
        x, z = [mpf(c) for c in inputs["x"]], [mpf(c) for c in inputs["z"]]
        R0 = _rotation(x, z)
        *_, s, nx, nz = frame(x, z)
        cols = {k: [[], []] for k in ("x", "z")}  # right, left: one column per coordinate
        for which, v in (("x", x), ("z", z)):
            for j in range(3):

                def entry(i: int, k: int, j=j, which=which):
                    def f(t):
                        moved = [c + (t if m == j else 0) for m, c in enumerate(v)]
                        a, b = (moved, z) if which == "x" else (x, moved)
                        return _rotation(a, b)[i][k]

                    return f

                dR = [[mp.diff(entry(i, k), 0) for k in range(3)] for i in range(3)]
                rt = [[sum(R0[m][i] * dR[m][k] for m in range(3)) for k in range(3)] for i in range(3)]
                lt = [[sum(dR[i][m] * R0[k][m] for m in range(3)) for k in range(3)] for i in range(3)]
                cols[which][0].append(_vee_skew(rt))
                cols[which][1].append(_vee_skew(lt))
        for key, which, side in (("Jx_r", "x", 0), ("Jz_r", "z", 0), ("Jx_l", "x", 1), ("Jz_l", "z", 1)):
            size = 1 / ((nx if which == "x" else nz) * s)
            want = [c for col in cols[which][side] for c in col]  # column-major
            got = out[key].data
            err = max(abs(g - w) for g, w in zip(got, want, strict=True))
            if not err <= mpf(10) ** -60 * size:
                raise CrossCheckError(f"so3_from_x_z_jac: {key} against mp.diff: {mp.nstr(err / size, 5)}")
