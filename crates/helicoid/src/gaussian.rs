//! A concentrated Gaussian on a Lie group, its side in the type (`docs/PHASE5.md` §5, `0065`,
//! `0128`).
//!
//! `Gaussian<G, Right, D>` is the law of `μ Exp(ξ)` and `Gaussian<G, Left, D>` that of
//! `Exp(ξ) μ`, `ξ ~ N(0, Σ)` in rotation-first coordinates (`docs/maths/gamma-gaussian.md` GG.7).
//! The side is a type parameter because a covariance read on the wrong side is the most expensive
//! of GG.14's seven misreadings (V1, `NEES = 3.2·10³` at a 197 m pose) and nothing in a raw matrix
//! shows it.

use crate::{Jac, Left, LieGroup, Manifold, Product, Right, Side, Tangent};
use core::array;
use core::marker::PhantomData;
use helicoid_linalg::{chol, solve_lower, Blend, Matrix, Real, Vector};

/// The law of `mean ⊕_Sd ξ`, `ξ ~ N(0, cov)` (GG.7): `mean` is a reference point with `E ξ = 0`,
/// not a Fréchet mean, and the definition is meant for a concentrated law (`3σ_φ ≪ π`).
///
/// **`cov` is exactly symmetric**: [`new`](Self::new), the only way in, keeps the lower triangle
/// and copies it over the upper one, and `cov` is read through [`cov`](Self::cov) (`0066`). A
/// `J Σ Jᵀ` formed in floating point is not symmetric (up to `1.2u` of its largest entry, GG.11),
/// and a consumer that factors or eigen-decomposes it would otherwise see two matrices. The copy
/// is `D(D−1)/2` moves and no arithmetic, paid once per value rather than on every read.
///
/// `D` is `G::DOF`, a parameter only because stable Rust cannot size an array from an associated
/// const; [`new`](Self::new) asserts it at monomorphization:
///
/// ```compile_fail
/// use helicoid::{Gaussian, Right, SE3};
/// use helicoid_linalg::Matrix;
/// let _ = Gaussian::<SE3<f64>, Right, 5>::new(SE3::identity(), Matrix::identity());
/// ```
///
/// Positive control:
///
/// ```
/// use helicoid::{Gaussian, LieGroup, Right, SE3};
/// use helicoid_linalg::Matrix;
/// let g = Gaussian::<SE3<f64>, Right, 6>::new(SE3::identity(), Matrix::identity());
/// let (d2, ok) = g.mahalanobis_sq(&SE3::identity());
/// assert!(ok && d2 == 0.0);
/// ```
#[derive(Clone, Copy, Debug)]
pub struct Gaussian<G: Manifold, Sd, const D: usize> {
    /// The reference point `μ`.
    pub mean: G,
    /// `Σ`, rotation-first, in `Sd`'s convention, exactly symmetric; private so that holds.
    cov: Matrix<G::Scalar, D, D>,
    _side: PhantomData<Sd>,
}

impl<G: Manifold, Sd, const D: usize> Blend<G::Scalar> for Gaussian<G, Sd, D> {
    #[inline]
    fn blend(m: <G::Scalar as Real>::Mask, t: Self, f: Self) -> Self {
        Self {
            mean: G::blend(m, t.mean, f.mean),
            cov: Matrix::blend(m, t.cov, f.cov),
            _side: PhantomData,
        }
    }
}

/// `D == G::DOF == G::Tangent::DOF`: the first sizes `cov`, the second the dense residual.
const fn tie<G: LieGroup, const D: usize>() {
    assert!(D == G::DOF && D == G::Tangent::DOF);
}

/// `m` with its upper triangle replaced by its lower one.
fn lower_mirrored<S: Real, const D: usize>(m: &Matrix<S, D, D>) -> Matrix<S, D, D> {
    Matrix::from_cols(array::from_fn(|c| {
        Vector(array::from_fn(|r| {
            if r >= c {
                m.get(r, c)
            } else {
                m.get(c, r)
            }
        }))
    }))
}

impl<G: LieGroup, Sd: Side, const D: usize> Gaussian<G, Sd, D> {
    /// The law of `mean ⊕_Sd ξ`, `ξ ~ N(0, cov)`: **only `cov`'s lower triangle is read**, as
    /// [`chol`] reads it, and it is copied over the upper one.
    ///
    /// Nothing is asserted about `cov`: positive definiteness is what
    /// [`mahalanobis_sq`](Self::mahalanobis_sq)'s mask reports, and a value function owes no other
    /// check (`API.md` R4).
    #[inline]
    pub fn new(mean: G, cov: Matrix<G::Scalar, D, D>) -> Self {
        const { tie::<G, D>() };
        Self {
            mean,
            cov: lower_mirrored(&cov),
            _side: PhantomData,
        }
    }

    /// `Σ`, rotation-first, in `Sd`'s convention: exactly symmetric.
    #[inline]
    pub fn cov(&self) -> &Matrix<G::Scalar, D, D> {
        &self.cov
    }

    /// `(w, mask)`: `Σ = L Lᵀ` factored once by [`chol`], for testing many points against this
    /// law (`0066`). [`Whitener::mahalanobis_sq`] is then `⊖` and a forward substitution per point,
    /// `D²/2` multiply-adds and `D` divisions where `mahalanobis_sq` adds `chol`'s `D³/6` and `D`
    /// square roots, and is [`mahalanobis_sq`](Self::mahalanobis_sq)'s value to the bit.
    ///
    /// The mask is `chol`'s, and what it says is `mahalanobis_sq`'s: **a clear mask means no `d²`
    /// from `w` means anything** (GG.11(c)).
    #[inline]
    pub fn whitener(&self) -> (Whitener<G, Sd, D>, <G::Scalar as Real>::Mask) {
        const { tie::<G, D>() };
        let (l, mask) = chol(&self.cov);
        (
            Whitener {
                mean: self.mean,
                l,
                _side: PhantomData,
            },
            mask,
        )
    }

    /// `J Σ Jᵀ` about `mean` (GG.9(a)): the first-order law of `F(X)` for `X` this law and
    /// `j = D^{Sd} F(μ)`, `mean = F(μ)`.
    ///
    /// **`j` must be the Jacobian on side `Sd`** — `D^R F` for `Right`, `D^L F` for `Left`. The
    /// type cannot check it: `G::Jac` is one type for `J_r`, `J_l` and `Ad`. A Jacobian of the
    /// other side converts the output covariance by `Ad_{F(μ)}` and the input one by `Ad_μ⁻¹`,
    /// silently (GG.9; V7 of GG.14 is `J_l` for `J_r`, `NEES = 2.5·10³`). The mean is right to
    /// `O(Σ)`, the covariance to relative `O(Σ)` (GG.9(b)).
    #[inline]
    pub fn propagate(&self, j: &G::Jac, mean: G) -> Self {
        Self::new(mean, j.sandwich(&self.cov))
    }

    /// `(d², mask)`, `d² = ‖L⁻¹ (x ⊖_Sd mean)‖²` with `Σ = L Lᵀ` from [`chol`] (GG.10): a
    /// forward substitution, `Σ⁻¹` never formed, the squares summed in index order.
    ///
    /// The mask is `chol`'s, returned unaltered. **A clear mask means `d²` means nothing** — not
    /// that it is large, and not even that it is finite (GG.11(c)); a gate rejects on a clear mask
    /// rather than testing `d²` for finiteness. A set mask certifies the correlation matrix
    /// positive definite to about `n²u`, and `d²` is then accurate to `c_n u/λ_min(H)` relative,
    /// `c_6 ≈ 120` (GG.11–GG.12), whatever the units.
    ///
    /// `d²` is side-invariant in exact arithmetic (GG.10(a)), not in floating point: the left form
    /// of an SE(3) covariance at a large translation is the ill-conditioned one
    /// (`λ_min(H_L) ≈ σ_ρ²/(2σ_φ²‖t‖²)`, GG.13(b)), so a `χ²` gate is best computed on the
    /// right side.
    ///
    /// # Domain
    ///
    /// `θ(mean⁻¹ x) < π` (`Left`: `θ(x mean⁻¹) < π`), where `⊖` has its cut and `d²` jumps
    /// (GG.10(d)). Nothing is asserted.
    #[inline]
    pub fn mahalanobis_sq(&self, x: &G) -> (G::Scalar, <G::Scalar as Real>::Mask) {
        const { tie::<G, D>() };
        // Not `whitener()` then its method: building the `Whitener` copies `L`, which measured
        // 1.3x to 1.4x this call's time, and `⊖` before `chol`, as `0065` shipped it: after, it
        // measured 1.05x to 1.16x (`0066`). `Whitener::mahalanobis_sq` is the same two lines.
        let delta = residual::<G, Sd, D>(&self.mean, x);
        let (l, mask) = chol(&self.cov);
        (solve_lower(&l, delta).norm_sq(), mask)
    }
}

impl<G: LieGroup, const D: usize> Gaussian<G, Right, D> {
    /// The same law as a left Gaussian: `Σ_L = Ad_μ Σ_R Ad_μᵀ`, **exactly**, not to first order
    /// (GG.8(a)), so the only error is rounding — which at a large translation is not small on
    /// the translation block (GG.13(c)).
    #[inline]
    pub fn to_left(&self) -> Gaussian<G, Left, D> {
        Gaussian::new(self.mean, self.mean.adjoint().sandwich(&self.cov))
    }

    /// The law of `X⁻¹`: a **left** law on `mean⁻¹` with the same covariance, exactly
    /// (GG.15(a), `0124`): `(μ Exp ξ)⁻¹ = Exp(−ξ) μ⁻¹`, and `−ξ` has the covariance of `ξ`.
    ///
    /// No truncation and no rounding: the covariance is copied bit for bit and the mean is
    /// `mean.inverse()`. A caller that wants the law on the right calls
    /// [`to_right`](Gaussian::to_right) after, GG.8's exact change of side.
    #[inline]
    pub fn inverse(&self) -> Gaussian<G, Left, D> {
        Gaussian {
            mean: self.mean.inverse(),
            cov: self.cov,
            _side: PhantomData,
        }
    }
}

impl<G: LieGroup, const D: usize> Gaussian<G, Left, D> {
    /// The same law as a right Gaussian: `Σ_R = Ad_{μ⁻¹} Σ_L Ad_{μ⁻¹}ᵀ` (GG.8(a)), with the adjoint
    /// of the computed inverse rather than an inverted `Jac`: `Ad` of a group element is formed
    /// from its entries, where `Jac::inverse` would round a second time.
    #[inline]
    pub fn to_right(&self) -> Gaussian<G, Right, D> {
        Gaussian::new(self.mean, self.mean.inverse().adjoint().sandwich(&self.cov))
    }

    /// The law of `X⁻¹`: a **right** law on `mean⁻¹` with the same covariance, exactly
    /// (GG.15(a), `0124`): `(Exp(ξ) μ)⁻¹ = μ⁻¹ Exp(−ξ)`. The covariance is copied bit for bit;
    /// [`to_left`](Gaussian::to_left) after keeps the left side.
    #[inline]
    pub fn inverse(&self) -> Gaussian<G, Right, D> {
        Gaussian {
            mean: self.mean.inverse(),
            cov: self.cov,
            _side: PhantomData,
        }
    }
}

/// A joint law of two elements of one group: `Σ` is `E[ξ ξᵀ]`, `ξ = (ξ_a, ξ_b)` in
/// `Product<G, G>`'s dense order, so `Σ_ab = E[ξ_a ξ_bᵀ]` is the block above the diagonal
/// (GG.15, `0124`).
///
/// The joint is built with [`Gaussian::new`] and [`Product::from_parts`]; there is no other
/// constructor and no `marginals`. Two poses under one parent with their `12 x 12` covariance:
///
/// ```
/// use helicoid::{Gaussian, LieGroup, Product, Right, Twist, SE3};
/// use helicoid_linalg::{Matrix, Vector};
///
/// let a = SE3::<f64>::exp(&Twist { phi: Vector([0.1, 0.2, 0.3]), rho: [Vector([1.0, 2.0, 3.0])] });
/// let b = a * SE3::exp(&Twist { phi: Vector([0.01, 0.0, 0.0]), rho: [Vector([0.12, 0.0, 0.0])] });
/// // Rows and columns 0..6 are `ξ_a`, 6..12 `ξ_b`; the upper-right block is `Σ_ab = E[ξ_a ξ_bᵀ]`.
/// let mut cov = Matrix::<f64, 12, 12>::identity().scale(1e-4);
/// for i in 0..6 {
///     cov.set(i, 6 + i, 0.9e-4);
///     cov.set(6 + i, i, 0.9e-4);
/// }
/// let joint = Gaussian::<Product<SE3<f64>, SE3<f64>>, Right, 12>::new(
///     Product::from_parts(a, b),
///     cov,
/// );
/// // `a⁻¹ b` on the right; `D` is named by the binding.
/// let rel: Gaussian<SE3<f64>, Right, 6> = joint.between();
/// let (_, positive_definite) = rel.whitener();
/// assert!(positive_definite);
/// let _chain = joint.compose::<6>();
/// ```
///
/// Both operations are first order (GG.15(b), GG.9(b)): the covariance is right to relative
/// `O(Σ)` and the mean to `O(Σ)`. With correlated factors the second-order term of the mean —
/// `½ E[u, v]`, `u = −Ad_{F⁻¹} ξ_a`, `v = ξ_b` for the right `between` — is linear in `Σ_ab` and
/// does not vanish: about `σ` of one standard deviation. It is **not applied** (GG.15(c)).
///
/// Rounding: componentwise within `γ_k |J||Σ||J|ᵀ` of the inputs, `J = [J_a J_b]` the row of
/// `NUMERICS.md` §2.3, `k = 24`: twice the worst measured against the dense twin over `10⁵`
/// cases per group, both sides, both precisions (11.6 on Sim(3)).
/// Where the factors are strongly correlated the four terms of `J Σ Jᵀ` cancel, and the loss is
/// **in the stored `Σ`**: perturbing its entries by `u` already moves the answer by `u |Σ|`, so no
/// algorithm on a stored joint recovers it. On GG.15(d)'s rigid pair (a camera known to
/// `(0.3, 0.3, 1)°` and `(2, 2, 10)` cm, a second one attached to it to `0.005°` and `0.1` mm) the
/// result keeps about ten digits at `f64` (`9.5·10⁻¹¹` relative on the diagonal) and **one at
/// `f32`** (`6.8·10⁻²`): hold such a joint at `f64`.
/// Nothing is factored, so a semidefinite joint is legal; an indefinite result is what
/// [`mahalanobis_sq`](Gaussian::mahalanobis_sq)'s mask reports.
///
/// `D2 == 2 D` is asserted at monomorphization and `D == G::DOF` by [`Gaussian::new`]; stable Rust
/// cannot compute `D` from `D2`, so a binding or a turbofish names it:
///
/// ```compile_fail,E0080
/// use helicoid::{Gaussian, LieGroup, Product, Right, SO3};
/// use helicoid_linalg::Matrix;
/// let joint = Gaussian::<Product<SO3<f64>, SO3<f64>>, Right, 6>::new(
///     Product::from_parts(SO3::identity(), SO3::identity()),
///     Matrix::identity(),
/// );
/// let _ = joint.between::<4>();
/// ```
///
/// Positive control:
///
/// ```
/// use helicoid::{Gaussian, LieGroup, Product, Right, SO3};
/// use helicoid_linalg::Matrix;
/// let joint = Gaussian::<Product<SO3<f64>, SO3<f64>>, Right, 6>::new(
///     Product::from_parts(SO3::identity(), SO3::identity()),
///     Matrix::identity(),
/// );
/// let _ = joint.between::<3>();
/// ```
impl<G: LieGroup, Sd: Side, const D2: usize> Gaussian<Product<G, G>, Sd, D2> {
    /// The law of `first⁻¹ · second`, first order (GG.15), on the joint's side; the mean is
    /// `second.inv_mul(&first)` ([`LieGroup::inv_mul`]).
    ///
    /// Right: `[J_a J_b] = [−Ad_{F⁻¹}, I]`, `F = a⁻¹ b`; left: `Ad_{a⁻¹} [−I, I]` (`NUMERICS.md`
    /// §2.3). No Jacobian is taken from the caller: the side is the law's, so the left pair cannot
    /// meet a right law. Accuracy as stated on this `impl`.
    #[inline]
    pub fn between<const D: usize>(&self) -> Gaussian<G, Sd, D> {
        const { assert!(D2 == 2 * D, "a joint law has twice its factor's dimension") };
        let (a, b) = self.mean.parts();
        let cov = match Sd::IS_RIGHT {
            true => k1::<G, D, D2, true>(&a.inv_mul(b).adjoint(), &self.cov, 0),
            false => k2::<G, D, D2>(&a.inverse().adjoint(), &self.cov),
        };
        Gaussian::new(b.inv_mul(a), cov)
    }

    /// The law of `first · second`, first order (GG.15, GG.9(c) with the cross terms), on the
    /// joint's side; the mean is `first * second`.
    ///
    /// Right: `[J_a J_b] = [Ad_{b⁻¹}, I]`; left: `[I, Ad_a]` (`NUMERICS.md` §2.3). Accuracy as
    /// stated on this `impl`.
    #[inline]
    pub fn compose<const D: usize>(&self) -> Gaussian<G, Sd, D> {
        const { assert!(D2 == 2 * D, "a joint law has twice its factor's dimension") };
        let (a, b) = self.mean.parts();
        let cov = match Sd::IS_RIGHT {
            true => k1::<G, D, D2, false>(&b.inverse().adjoint(), &self.cov, 0),
            false => k1::<G, D, D2, false>(&a.adjoint(), &self.cov, D),
        };
        Gaussian::new(*a * *b, cov)
    }
}

/// The `D x D` block of `m` whose top-left entry is `(r0, c0)`.
#[inline]
fn block<S: Real, const D: usize, const D2: usize>(
    m: &Matrix<S, D2, D2>,
    r0: usize,
    c0: usize,
) -> Matrix<S, D, D> {
    Matrix::from_cols(array::from_fn(|c| {
        Vector(array::from_fn(|r| m.get(r0 + r, c0 + c)))
    }))
}

/// K1 of `NUMERICS.md` §2.3 (`0124`): `A Σ_pp Aᵀ + s (X + Xᵀ) + Σ_qq`, `X = A Σ_pq`, the factor `p`
/// at `p0` (`0` or `D`) and `q` the other, `s = −1` where `MINUS`. `A Σ_pp Aᵀ` by `sandwich`, `X` by
/// `apply` on `Σ_pq`'s columns, and the lower triangle as `((S_rc ± X_rc) ± X_cr) + (Σ_qq)_rc`; the
/// upper one is left for [`Gaussian::new`] to overwrite.
#[inline]
fn k1<G: LieGroup, const D: usize, const D2: usize, const MINUS: bool>(
    a: &G::Jac,
    cov: &Matrix<G::Scalar, D2, D2>,
    p0: usize,
) -> Matrix<G::Scalar, D, D> {
    let q0 = D - p0;
    let s = a.sandwich::<D>(&block::<G::Scalar, D, D2>(cov, p0, p0));
    let pq = block::<G::Scalar, D, D2>(cov, p0, q0);
    let x: Matrix<G::Scalar, D, D> = Matrix::from_cols(array::from_fn(|c| {
        let mut col = [G::Scalar::zero(); D];
        a.apply(&G::Tangent::read_dense(&pq.col(c).0))
            .write_dense(&mut col);
        Vector(col)
    }));
    Matrix::from_cols(array::from_fn(|c| {
        Vector(array::from_fn(|r| {
            if r < c {
                return G::Scalar::zero();
            }
            let (xrc, xcr, qq) = (x.get(r, c), x.get(c, r), cov.get(q0 + r, q0 + c));
            let t = if MINUS {
                (s.get(r, c) - xrc) - xcr
            } else {
                (s.get(r, c) + xrc) + xcr
            };
            t + qq
        }))
    }))
}

/// K2 of `NUMERICS.md` §2.3 (`0124`): `A T Aᵀ`, `T_rc = (((Σ_aa)_rc − (Σ_ba)_rc) − (Σ_ba)_cr) +
/// (Σ_bb)_rc` on the lower triangle of the joint, mirrored, then one `sandwich`.
#[inline]
fn k2<G: LieGroup, const D: usize, const D2: usize>(
    a: &G::Jac,
    cov: &Matrix<G::Scalar, D2, D2>,
) -> Matrix<G::Scalar, D, D> {
    let t = Matrix::from_cols(array::from_fn(|c| {
        Vector(array::from_fn(|r| {
            let (i, j) = if r >= c { (r, c) } else { (c, r) };
            ((cov.get(i, j) - cov.get(D + i, j)) - cov.get(D + j, i)) + cov.get(D + i, D + j)
        }))
    }));
    a.sandwich::<D>(&t)
}

/// A [`Gaussian`] with `Σ = L Lᵀ` factored, from [`Gaussian::whitener`]: a `χ²` gate's many
/// points against one law pay for `chol` once (`0066`).
#[derive(Clone, Copy, Debug)]
pub struct Whitener<G: Manifold, Sd, const D: usize> {
    mean: G,
    l: Matrix<G::Scalar, D, D>,
    _side: PhantomData<Sd>,
}

impl<G: Manifold, Sd, const D: usize> Blend<G::Scalar> for Whitener<G, Sd, D> {
    #[inline]
    fn blend(m: <G::Scalar as Real>::Mask, t: Self, f: Self) -> Self {
        Self {
            mean: G::blend(m, t.mean, f.mean),
            l: Matrix::blend(m, t.l, f.l),
            _side: PhantomData,
        }
    }
}

impl<G: LieGroup, Sd: Side, const D: usize> Whitener<G, Sd, D> {
    /// `d² = ‖L⁻¹ (x ⊖_Sd mean)‖²` (GG.10): [`Gaussian::mahalanobis_sq`]'s value to the bit,
    /// without its mask, which [`Gaussian::whitener`] returned once, and with its accuracy.
    ///
    /// # Domain
    ///
    /// [`Gaussian::mahalanobis_sq`]'s. Nothing is asserted.
    #[inline]
    pub fn mahalanobis_sq(&self, x: &G) -> G::Scalar {
        solve_lower(&self.l, residual::<G, Sd, D>(&self.mean, x)).norm_sq()
    }
}

/// `x ⊖_Sd mean`, dense and rotation-first.
#[inline]
fn residual<G: LieGroup, Sd: Side, const D: usize>(mean: &G, x: &G) -> Vector<G::Scalar, D> {
    let mut delta = [G::Scalar::zero(); D];
    Sd::minus(x, mean).write_dense(&mut delta);
    Vector(delta)
}
