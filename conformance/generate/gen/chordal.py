"""`so3_chordal_mean` (docs/decisions/0122 decision 6): the weighted chordal L2 mean of n stored
rotations and the eigenvalues of the symmetric polar factor of M/W.

A record is `q`, the n quaternions `[w, x, y, z]` one after another (4n values), and `w`, the n
weights. The sum is of the stored samples, exactly: R(q/|q|) = R_h(q)/|q|^2, R_h the homogeneous
quadratic form of docs/NUMERICS.md section 1, so M = sum_i w_i R(q_i/|q_i|) and W = sum_i w_i are
rationals. The reference is `mp.svd_r` of that M at the working precision (maths/svd3.md PO.4):
the mean is U diag(1, 1, d) V^T, d = sign det M in rationals (det U det V where det M = 0, as
`polar.nearest_rotation`), `q` its quaternion (`so3.quaternion_of`, w > 0), and `lambda` =
(d sigma3, sigma2, sigma1) / W, ascending. A singular value that is zero by M's rank in rationals is
0. Where the mean is not unique (sigma2 + d sigma3 = 0, `polar.unique` in rationals) no rotation is
the reference: `q` is stored 0, which the metric weighs 0 (docs/NUMERICS.md section 11), and
lambda1 = -lambda2 exactly, so svd_r's point on the circle of minimizers, which is not the same at
every precision, is never stored.

Strata, 12 records each (64 in the deep tier), every weight 1 but `w:graded`'s, then the `@f32`
twin of each, the same draws rounded once to binary32:

- `spread:<t>`, t in {0, 1e-8, 1e-4, 1e-1, 1} radians: n = 16 rotations C Exp(a_i e_i) about a Haar
  centre C, e_i uniform on S2 and a_i uniform in [0, t]; `spread:0` is n copies of C. At binary32
  a spread below its rounding (1e-8) is that rounding.
- `n:<n>`, n in {1, 2, 8, 64}: the same cluster at t = 1e-2.
- `gap:1e-6`: n = 4 rotations Q Rz(t_i) Q', Q and Q' Haar, t_i = t0 + 2 pi i / 4 with t_0 moved by
  delta = 2 asin(g), g = 1e-6: sigma = (4, 2g, 2g) and d = +1, so lambda1 + lambda2 = g before the
  rounding, which moves it by about 1e-16 (binary64) and 1e-7 (binary32).
- `gap:0`: exactly non-unique sums of Hurwitz units (components 0, +-1/2, +-1, exact at both
  precisions): {1, k} and {1, w, w^2}, w = (1/2)(1, 1, 1, 1), sum to rank 1; {1, i, j} to
  diag(1, 1, -1), sigma2 = sigma3 with d = -1; {1, i, j, k} to 0. Each left and right multiplied by
  a Hurwitz unit and each sample's sign drawn.
- `det:neg`: the first four records three half turns about orthogonal axes, {i, j, k} so
  multiplied (M = -Q Q', sigma = (1, 1, 1), d = -1: not unique); then n = 3 Haar rotations drawn
  until det M < 0 in rationals.
- `w:graded`: the `spread:1e-1` cluster, weight 1 for the first sample and log-uniform in
  [1e-12, 1] for the others.
- `qsign`: the `n:16` cluster at t = 1e-2 with every odd sample's quaternion negated.
"""

from fractions import Fraction

from mpmath import mp, mpf

from . import so3
from .dense import det3, rank
from .polar import unique
from .rng import unit_quaternion_s3
from .strata import Draw, deep, drawn_strata

N_RECORDS = deep(12)
N_CLUSTER = 16
SPREADS = ("0", "1e-8", "1e-4", "1e-1", "1")
NS = (1, 2, 8, 64)
N_SPREAD = mpf("1e-2")  # the `n:*` and `qsign` clusters' spread
GAP = "1e-6"
GRADED = 12  # `w:graded`: weights down to 10^-GRADED
N_HALF_TURNS = 4  # `det:neg`'s first records


def _direction(rng) -> list:
    """Uniform on S2, unrounded."""
    z = 2 * mpf(rng.uniform()) - 1
    a = 2 * mp.pi * mpf(rng.uniform())
    r = mp.sqrt(1 - z * z)
    return [r * mp.cos(a), r * mp.sin(a), z]


def _turn(angle, axis) -> list:
    h = angle / 2
    return [mp.cos(h)] + [mp.sin(h) * c for c in axis]


def _record(draw: Draw, quats, weights) -> dict:
    """The quaternions and weights rounded once, componentwise, to the stratum's precision."""
    return {
        "q": [draw.round(c) for q in quats for c in q],
        "w": [draw.round(x) for x in weights],
    }


def _cluster(spread, n: int, negate_odd: bool = False, graded: bool = False):
    """n rotations C Exp(a_i e_i), a_i uniform in [0, spread], about a Haar centre C."""

    def make(draw: Draw, count: int) -> list[dict]:
        rc, ra, re, rw = (draw.stream(s) for s in ("centre", "angle", "axis", "weight"))
        out = []
        for _ in range(count):
            c = list(unit_quaternion_s3(rc))
            quats = []
            for _ in range(n):
                a = mpf(spread) * mpf(ra.uniform())
                quats.append(so3.qmul(c, _turn(a, _direction(re))))
            weights = [mpf(1)] * n
            if graded:
                weights[1:] = [mpf(10) ** (-GRADED * mpf(rw.uniform())) for _ in range(n - 1)]
            record = _record(draw, quats, weights)
            if negate_odd:
                q = record["q"]
                record["q"] = [-x if (k // 4) % 2 else x for k, x in enumerate(q)]
            out.append(record)
        return out

    return make


def _gap(draw: Draw, count: int) -> list[dict]:
    """Q Rz(t_i) Q', t_i = t0 + 2 pi i / 4, t_0 moved by 2 asin(g): sigma = (4, 2g, 2g), d = +1."""
    rq, rr, rt = draw.stream("Q"), draw.stream("Q'"), draw.stream("t0")
    g = mpf(GAP)
    out = []
    for _ in range(count):
        q, r = list(unit_quaternion_s3(rq)), list(unit_quaternion_s3(rr))
        t0 = 2 * mp.pi * mpf(rt.uniform())
        angles = [t0 + 2 * mp.asin(g)] + [t0 + mp.pi * i / 2 for i in range(1, 4)]
        quats = [so3.qmul(so3.qmul(q, _turn(t, [0, 0, 1])), r) for t in angles]
        out.append(_record(draw, quats, [mpf(1)] * 4))
    return out


HALF = mpf(1) / 2  # an mpf, not a Fraction: the memo describes a task's closure
ONE, I, J, K = ([int(i == k) for i in range(4)] for k in range(4))
OMEGA = [HALF] * 4


def hurwitz(index: int) -> list:
    """The 24 Hurwitz units: the eight +-1, +-i, +-j, +-k, then the sixteen (+-1/2)(1, 1, 1, 1)."""
    if index < 8:
        sign = 1 - 2 * (index % 2)
        return [sign * int(c == index // 2) for c in range(4)]
    bits = index - 8
    return [HALF * (1 - 2 * ((bits >> c) & 1)) for c in range(4)]


def _hurwitz_draw(rng) -> list:
    return hurwitz(int(24 * rng.uniform()))


def _exact_sums(bases, first: int | None = None):
    """Each record one of `bases` in turn (or `first` records of them, then nothing), left and right
    multiplied by a Hurwitz unit and each sample's sign drawn: exact at both precisions."""

    def make(draw: Draw, count: int) -> list[dict]:
        rq, rs = draw.stream("hurwitz"), draw.stream("sign")
        out = []
        for i in range(count if first is None else min(count, first)):
            q, r = _hurwitz_draw(rq), _hurwitz_draw(rq)
            quats = []
            for base in bases[i % len(bases)]:
                p = so3.qmul(so3.qmul(q, base), r)
                sign = 1 - 2 * int(2 * rs.uniform())
                quats.append([sign * c for c in p])
            out.append(_record(draw, [[mpf(c) for c in p] for p in quats], [mpf(1)] * len(quats)))
        return out

    return make


GAP0_BASES = (
    [ONE, K],
    [ONE, OMEGA, so3.qmul(OMEGA, OMEGA)],
    [ONE, I, J],
    [ONE, I, J, K],
)


def _det_neg(draw: Draw, count: int) -> list[dict]:
    """The three half turns first, then three Haar rotations drawn until det M < 0."""
    out = _exact_sums(([I, J, K],), first=N_HALF_TURNS)(draw, count)
    rq = draw.stream("haar")
    while len(out) < count:
        record = _record(draw, [unit_quaternion_s3(rq) for _ in range(3)], [mpf(1)] * 3)
        M, _ = exact_sum(record)
        if det3(M) < 0:
            out.append(record)
    return out


def _named() -> list[tuple[str, object, int]]:
    return [
        *((f"spread:{t}", _cluster(t, N_CLUSTER), N_RECORDS) for t in SPREADS),
        *((f"n:{n}", _cluster(N_SPREAD, n), N_RECORDS) for n in NS),
        (f"gap:{GAP}", _gap, N_RECORDS),
        ("gap:0", _exact_sums(GAP0_BASES), N_RECORDS),
        ("det:neg", _det_neg, N_RECORDS),
        ("w:graded", _cluster("1e-1", N_CLUSTER, graded=True), N_RECORDS),
        ("qsign", _cluster(N_SPREAD, N_CLUSTER, negate_odd=True), N_RECORDS),
    ]


STRATA = drawn_strata(_named(), [(n, m, c, True) for n, m, c in _named()])


# --- the reference ---------------------------------------------------------------------------


def rot_h(q: list) -> list[list]:
    """R_h(q) = |q|^2 R(q/|q|), the homogeneous form: exact on rationals."""
    w, x, y, z = q
    return [
        [w * w + x * x - y * y - z * z, 2 * (x * y - w * z), 2 * (x * z + w * y)],
        [2 * (x * y + w * z), w * w - x * x + y * y - z * z, 2 * (y * z - w * x)],
        [2 * (x * z - w * y), 2 * (y * z + w * x), w * w - x * x - y * y + z * z],
    ]


def samples(inputs: dict) -> list[tuple[list[Fraction], Fraction]]:
    """The stored (quaternion, weight) pairs, exactly."""
    q, w = inputs["q"], inputs["w"]
    if len(q) != 4 * len(w):
        raise ValueError(f"so3_chordal_mean: {len(q)} quaternion values for {len(w)} weights")
    return [([Fraction(c) for c in q[4 * i : 4 * i + 4]], Fraction(w[i])) for i in range(len(w))]


def exact_sum(inputs: dict) -> tuple[list[list[Fraction]], Fraction]:
    """(M, W) = (sum_i w_i R(q_i/|q_i|), sum_i w_i) of the stored samples, in rationals."""
    M = [[Fraction(0)] * 3 for _ in range(3)]
    W = Fraction(0)
    for q, w in samples(inputs):
        n2 = sum(c * c for c in q)
        R = rot_h(q)
        W += w
        for i in range(3):
            for j in range(3):
                M[i][j] += w * R[i][j] / n2
    return M, W


def to_mp(x: Fraction):
    return mpf(x.numerator) / x.denominator


def _sign(x) -> int:
    return (x > 0) - (x < 0)


def chordal_mean(inputs: dict) -> dict:
    M, W = exact_sum(inputs)
    if W <= 0:
        raise ValueError("so3_chordal_mean: no positive weight")
    A = mp.matrix([[to_mp(x) for x in row] for row in M])
    Ul, S, Vt = mp.svd_r(A)
    order = sorted(range(3), key=lambda i: -S[i])
    U = mp.matrix([[Ul[k, i] for i in order] for k in range(3)])
    V = mp.matrix([[Vt[i, k] for i in order] for k in range(3)])
    s1, s2, s3 = (S[i] for i in order)
    det, r = det3(M), rank(M)
    if r <= 2:
        s3 = mpf(0)
    if r <= 1:
        s2 = mpf(0)
    if r == 0:
        s1 = mpf(0)
    d = _sign(det)
    if unique(M):
        dd = d or _sign(mp.det(U) * mp.det(V))
        R = U * mp.diag([1, 1, dd]) * V.T
        q = so3.quaternion_of([[R[i, j] for j in range(3)] for i in range(3)])
        lam1 = d * s3
    else:
        q = [mpf(0)] * 4
        lam1 = -s2  # sigma2 + d sigma3 = 0: d = -1 and sigma3 = sigma2, or rank <= 1
    w = to_mp(W)
    return {"q": q, "lambda": [lam1 / w, s2 / w, s1 / w]}
