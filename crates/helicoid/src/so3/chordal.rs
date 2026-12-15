//! The weighted chordal L2 mean of rotations (`0122`, `NUMERICS.md` §19, `docs/maths/svd3.md`
//! PO.4): the nearest rotation to the weighted sum of the samples' matrices, and the eigenvalues
//! of that sum's symmetric polar factor, which say whether the mean is well posed.

use helicoid_linalg::{eig3_values, nearest_rotation, Mask, Mat3, Matrix, Real, Vec3, Vector};

use super::SO3;

/// `(R̄, λ)`: the weighted chordal L2 mean of the samples and the eigenvalues, ascending, of the
/// symmetric polar factor of `M/W`, `M = Σ wᵢ Rᵢ`, `W = Σ wᵢ` (`0122`).
///
/// `R̄` minimizes `Σ wᵢ ‖Rᵢ − R‖²_F` over SO(3): it is the nearest rotation to `M`
/// (`docs/maths/svd3.md` PO.4(a)). A sample is a rotation and its weight, by value, read from
/// wherever the caller keeps them; nothing is allocated or reordered (`NUMERICS.md` §19):
///
/// - `M` and `W` are summed in the iterator's order, each entry `Mⱼₖ ← Mⱼₖ + wᵢ Rⱼₖ`, a multiply
///   then an add, from [`SO3::to_matrix`];
/// - `R̄` is [`SO3::from_matrix`] of [`nearest_rotation`]`(M)`;
/// - `λ` is [`eig3_values`] of `H = ½(P + Pᵀ)`, `P = R̄ᵀM` with `R̄` the matrix `nearest_rotation`
///   returned, `H` formed on one triangle so that it is symmetric exactly, each eigenvalue divided
///   by `W` (by `1` where `W ≤ 0`).
///
/// # What `λ` says
///
/// In exact arithmetic `λ = (dσ₃, σ₂, σ₁)/W`, `σ` the singular values of `M` and
/// `d = sign det M` (PO.4(a)): `λ₁ + λ₂ = (σ₂ + dσ₃)/W` is the conditioning of the projection,
/// `‖dR̄‖_F ≤ 2‖dM‖_F / (σ₂ + dσ₃)` (PO.3), without its units. `0 ≤ λ₁ + λ₂ ≤ 2`: `2` when every
/// sample of positive weight is the same rotation, `0` when the mean is not unique. Read `d` in:
/// three half turns about orthogonal axes sum to `M = −I`, `λ = (−1, 1, 1)/3`, a mean that is not
/// unique, where `σ₂ + σ₃` without `d` would read the best-posed mean there is. `λ` is stationary
/// in `R̄` (PO.4(b)), so it is accurate to `O(u)` even where `R̄` is not. The caller compares
/// `λ₁ + λ₂` with its own bound: nothing here is a threshold.
///
/// `λ` is **not a dispersion**. The weighted residual `Σ wᵢ ‖Rᵢ − R̄‖²_F` equals
/// `6W − 2 tr H = W(6 − 2(λ₁ + λ₂ + λ₃))`, and that form cancels `θ²` relative for a cluster of
/// spread `θ` (PO.4(d)): every digit is gone at `θ = 1e-8`. Take the residual in a second pass
/// over the samples, with [`LieGroup::rminus`](crate::LieGroup::rminus) or the Frobenius
/// distance against `R̄`.
///
/// # What it is not
///
/// Not the geodesic (Karcher) mean, which minimizes squared angles and iterates: for a
/// concentrated cluster the two agree closely, and this one seeds such a solve. Not robust: an L1
/// or M-estimated mean is a reweighting loop around this call, its weights from the second-pass
/// residuals.
///
/// # Domain
///
/// Every `wᵢ` finite and non-negative, checked per sample by `debug_assert!`: a negative weight is
/// not a mean (`NUMERICS.md` §12). Release builds check nothing. No input panics: an empty input,
/// or one whose weights are all zero, gives `M = 0`, for which `nearest_rotation` returns the
/// identity, and `λ = 0`, which says the mean means nothing; a non-finite sample gives a `NaN`
/// rotation and `NaN` `λ`.
///
/// # Example
///
/// ```
/// use helicoid::{so3, LieGroup, SO3, SO3Tangent};
/// use helicoid_linalg::Vector;
///
/// let r = |x: f64, y: f64, z: f64| SO3::exp(&SO3Tangent { phi: Vector([x, y, z]) });
/// let samples = [r(0.30, 0.0, 0.0), r(0.31, 0.01, 0.0), r(0.29, -0.01, 0.0)];
/// let (mean, lambda) = so3::chordal_mean(samples.map(|s| (s, 1.0)));
/// assert!((mean.log().phi.0[0] - 0.30).abs() < 1e-3);
/// // Well posed: λ₁ + λ₂ is near its maximum of 2.
/// assert!(lambda.0[0] + lambda.0[1] > 1.99);
///
/// // Three half turns about orthogonal axes: not unique, and λ₁ + λ₂ says so.
/// let pi = core::f64::consts::PI;
/// let turns = [r(pi, 0.0, 0.0), r(0.0, pi, 0.0), r(0.0, 0.0, pi)];
/// let (_, lambda) = so3::chordal_mean(turns.map(|s| (s, 1.0)));
/// assert!((lambda.0[0] + lambda.0[1]).abs() < 1e-12);
/// ```
pub fn chordal_mean<S: Real>(samples: impl IntoIterator<Item = (SO3<S>, S)>) -> (SO3<S>, Vec3<S>) {
    let mut m = [[S::zero(); 3]; 3];
    let mut w = S::zero();
    for (r, wi) in samples {
        debug_assert!(
            S::zero().le(wi).and((wi * S::zero()).le(S::zero())).all(),
            "so3::chordal_mean: a weight is negative, infinite or NaN"
        );
        let rm = r.to_matrix();
        for (c, col) in m.iter_mut().enumerate() {
            for (k, e) in col.iter_mut().enumerate() {
                *e = *e + wi * rm.get(k, c);
            }
        }
        w = w + wi;
    }
    let m: Mat3<S> = Matrix::from_cols(m.map(Vector));
    let rbar = nearest_rotation(&m);
    let p = rbar.transpose() * m;
    let half = S::lit(0.5);
    let mut h = [[S::zero(); 3]; 3];
    for c in 0..3 {
        for k in c..3 {
            let x = (p.get(k, c) + p.get(c, k)) * half;
            h[c][k] = x;
            h[k][c] = x;
        }
    }
    let scale = S::select(w.le(S::zero()), S::one(), w);
    let lambda = eig3_values(&Matrix::from_cols(h.map(Vector)));
    (SO3::from_matrix(&rbar), Vector(lambda.0.map(|l| l / scale)))
}
