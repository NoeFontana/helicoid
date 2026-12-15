"""Generation-time cross-checks of `so3_chordal_mean` (docs/decisions/0122), at twice the working
precision, to 100 digits, by properties independent of the singular value decomposition that
computed the record (maths/svd3.md PO.4):

- `lambda` ascending, lambda1 + lambda2 in [0, 2] and lambda3 <= 1; the sign of lambda1 is the sign
  of det M in rationals, 0 exactly where det M is 0;
- the squares of `lambda` are the eigenvalues of M^T M / W^2 (`mp.eigsy`);
- `q` is 0 exactly where the mean is not unique (`polar.unique`, in rationals), and there
  lambda1 + lambda2 is 0 exactly; elsewhere `q` is unit, R(q)^T M is symmetric (the polar
  factor's condition), the eigenvalues of R(q)^T M / W are `lambda` (so R(q) is the maximizer of
  tr(R^T M), PO.4(a)), and `q` is +-the top eigenvector of sum_i w_i q_i q_i^T / |q_i|^2 (`mp.eigsy`
  of the 4x4, PO.4(c), a route through the quaternions alone).
"""

from mpmath import mp, mpf

from . import so3
from .chordal import exact_sum, samples, to_mp
from .check_linalg import CrossCheckError, _within
from .dense import det3, frobenius
from .polar import unique
from .precision import DPS


def _sign(x) -> int:
    return (x > 0) - (x < 0)


def so3_chordal_mean(inputs: dict, out: dict) -> None:
    lam, q = out["lambda"], out["q"]
    if lam != sorted(lam):
        raise CrossCheckError(f"so3_chordal_mean: lambda not ascending: {lam}")
    M, W = exact_sum(inputs)
    det = det3(M)
    if _sign(lam[0]) != _sign(det):
        raise CrossCheckError(f"so3_chordal_mean: lambda1 {lam[0]} against det M {float(det)}")
    with mp.workdps(2 * DPS):
        A, w = mp.matrix([[to_mp(x) for x in row] for row in M]), to_mp(W)
        _within("so3_chordal_mean: lambda1 + lambda2 >= 0", max(-(lam[0] + lam[1]), 0), 1)
        _within("so3_chordal_mean: lambda1 + lambda2 <= 2", max(lam[0] + lam[1] - 2, 0), 1)
        _within("so3_chordal_mean: lambda3 <= 1", max(lam[2] - 1, 0), 1)
        squares = sorted(mp.eigsy(A.T * A / (w * w), eigvals_only=True))
        for got, want in zip(sorted(x * x for x in lam), squares, strict=True):
            _within("so3_chordal_mean: lambda^2 against eig(M^T M) / W^2", abs(got - want), 1)
        if not unique(M):
            if any(c != 0 for c in q) or lam[0] + lam[1] != 0:
                raise CrossCheckError(f"so3_chordal_mean: not unique, yet q = {q}, lambda = {lam}")
            return
        _within("so3_chordal_mean: |q| - 1", abs(so3.norm(q) - 1), 1)
        H = mp.matrix(so3.rot(q)).T * A
        _within("so3_chordal_mean: R^T M symmetric", frobenius(H - H.T), frobenius(A))
        values = sorted(mp.eigsy((H + H.T) / (2 * w), eigvals_only=True))
        for got, want in zip(values, lam, strict=True):
            _within("so3_chordal_mean: eig(R^T M) / W against lambda", abs(got - want), 1)
        K = mp.zeros(4, 4)
        for qi, wi in samples(inputs):
            v = [to_mp(c) for c in qi]
            n2 = sum(c * c for c in v)
            for i in range(4):
                for j in range(4):
                    K[i, j] += to_mp(wi) * v[i] * v[j] / n2
        E, V = mp.eigsy(K)
        top = max(range(4), key=lambda k: E[k])
        v = [V[i, top] for i in range(4)]
        s = 1 if sum(a * b for a, b in zip(v, q, strict=True)) >= 0 else -1
        err = so3.norm([a - s * b for a, b in zip(v, q, strict=True)])
        _within("so3_chordal_mean: q against the top eigenvector of sum w q q^T", err, 1)
