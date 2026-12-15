//! `Gaussian` (`docs/PHASE5.md` §5, `0065`): the round trip `to_right ∘ to_left` within the
//! sandwich bound, the `to_left`/`to_right` twins of `NUMERICS.md` §14, `mahalanobis_sq` against
//! a dense shadow and across sides (GG.10), the mask, and the stored symmetry; and a joint law's
//! `between`, `compose` and `inverse` (`0124`, GG.15), from the section that says how its cases are
//! built.
//!
//! A case is a pose `Exp(τ)` with its translation scaled by a lever up to `10³` (GG.13's regime),
//! and `Σ = D₀ C D₀`, `D₀ = diag(σ_φ I, σ_ρ I)` over three decades each,
//! `C = (1 − ρ) I + ρ v vᵀ` with `‖v‖ = 1`, `ρ < 0.9`: `λ_min(C) = 1 − ρ` and
//! `λ_min(H) ≥ λ_min(C)` for the correlation matrix `H` (`diag C ≤ 1`), which is what GG.12's
//! bound for `d²` needs. The measured figures are `measure_gaussian`'s.

use crate::laws::{self, Sample};
use crate::{reference, Gaussian, Jac, Left, LieGroup, Product, Right, Rn, SEn3, Side, Sim3, SO3};
use core::array;
use helicoid_linalg::{Mask, Matrix, Real, StridedMut, Vector};
use proptest::prelude::*;
use std::format;

type Se3<S> = SEn3<S, 1>;
type Se23<S> = SEn3<S, 2>;
type So3R3<S> = Product<SO3<S>, Rn<S, 3>>;
type Rn3<S> = Rn<S, 3>;

/// What one case is built from (module docs).
#[derive(Clone, Copy, Debug)]
struct Case<const D: usize> {
    pose: [f64; D],
    lever: f64,
    sphi: f64,
    srho: f64,
    v: [f64; D],
    rho: f64,
}

fn case<const D: usize>() -> impl Strategy<Value = Case<D>> {
    (
        laws::sample::<D>(),
        0_i32..=3,
        -3_i32..=0,
        -3_i32..=0,
        laws::sample::<D>(),
        0.0_f64..0.9,
    )
        .prop_map(|(pose, l, p, r, v, rho)| Case {
            pose,
            lever: 10_f64.powi(l),
            sphi: 10_f64.powi(p),
            srho: 10_f64.powi(r),
            v,
            rho,
        })
}

impl<const D: usize> Case<D> {
    fn from_rng(rng: &mut laws::Rng) -> Self {
        let pose = rng.shaped::<D>();
        let v = rng.shaped::<D>();
        let mut e = || (rng.next() % 4) as i32;
        let (l, p, r) = (e(), -e(), -e());
        Case {
            pose,
            lever: 10_f64.powi(l),
            sphi: 10_f64.powi(p),
            srho: 10_f64.powi(r),
            v,
            rho: 0.45 * (rng.unif() + 1.0),
        }
    }

    fn mean<S: Sample, G: LieGroup<S>>(&self) -> G {
        let tau: [f64; D] = array::from_fn(|i| {
            let s = if i < 3 { 1.0 } else { self.lever };
            self.pose[i] * s
        });
        G::exp(&laws::tangent::<S, G, D>(&tau))
    }

    /// `D₀ C D₀` in `f64`, then rounded to `S`.
    fn cov<S: Sample>(&self) -> Matrix<S, D, D> {
        let n = laws::norm(&self.v).max(f64::MIN_POSITIVE);
        let v: [f64; D] = array::from_fn(|i| self.v[i] / n);
        let d0 = |i: usize| if i < 3 { self.sphi } else { self.srho };
        Matrix::from_cols(array::from_fn(|c| {
            Vector(array::from_fn(|r| {
                let (i, j) = if r >= c { (r, c) } else { (c, r) };
                let cij = if i == j { 1.0 - self.rho } else { 0.0 } + self.rho * v[i] * v[j];
                S::constant(d0(i) * cij * d0(j))
            }))
        }))
    }

    fn gaussian<S: Sample, G: LieGroup<S>>(&self) -> Gaussian<S, G, Right, D> {
        Gaussian::new(self.mean::<S, G>(), self.cov::<S>())
    }
}

fn f64_of<S: Real, const D: usize>(m: &Matrix<S, D, D>) -> [[f64; D]; D] {
    array::from_fn(|r| array::from_fn(|c| m.get(r, c).value_f64()))
}

/// The dense `Ad_x` of `x`, row-major, in `f64`.
fn ad<S: Real, G: LieGroup<S>, const D: usize>(x: &G) -> [[f64; D]; D] {
    reference::dense::<S, G::Tangent, G::Jac, D>(&x.adjoint()).map(|r| r.map(S::value_f64))
}

fn abs_mul<const D: usize>(a: &[[f64; D]; D], b: &[[f64; D]; D]) -> [[f64; D]; D] {
    array::from_fn(|i| array::from_fn(|j| (0..D).map(|k| a[i][k].abs() * b[k][j].abs()).sum()))
}

/// `|m| |s| |m|ᵀ`.
fn abs_sandwich<const D: usize>(m: &[[f64; D]; D], s: &[[f64; D]; D]) -> [[f64; D]; D] {
    let ms = abs_mul(m, s);
    array::from_fn(|i| array::from_fn(|j| (0..D).map(|k| ms[i][k] * m[j][k].abs()).sum()))
}

/// `γ_k = k u/(1 − k u)` of `S`.
fn gamma<S: Real>(k: usize) -> f64 {
    let ku = k as f64 * laws::unit::<S>();
    ku / (1.0 - ku)
}

/// `max |got − want| / bound` over the lower triangle; `0/0` is `0`, NaN wins.
fn ratio<const D: usize>(got: &[[f64; D]; D], want: &[[f64; D]; D], bound: &[[f64; D]; D]) -> f64 {
    let mut worst = 0.0_f64;
    for i in 0..D {
        for j in 0..=i {
            let diff = (got[i][j] - want[i][j]).abs();
            let r = if diff == 0.0 { 0.0 } else { diff / bound[i][j] };
            worst = laws::worst(worst, r);
        }
    }
    worst
}

/// The `k` of the round-trip bound, `4D + ROUND_TRIP_AD`.
///
/// Componentwise (Higham Thm 3.5 for each product): `fl(fl(AΣ)Aᵀ) = AΣAᵀ + E`,
/// `|E| ≤ γ_{2D} |A||Σ||A|ᵀ`, for every order of the sums and with structural zeros only making it
/// smaller, so `SEn3Jac::sandwich` and `ProductJac::sandwich` are inside it. Two of those, with
/// `B = Ad(μ̂⁻¹)` after `A = Ad(μ̂)`, give `γ_{4D} M|Σ|Mᵀ`, `M = |B||A|`, about `BA Σ (BA)ᵀ`.
/// `BA = I + F` is not `I`: both are formed from rounded entries — `R` from the quaternion, the
/// translation's `[t]× R`, and the inverse's `−Rᵀ t` — and `|F| ≤ c u M` with `c` the roundings
/// of one entry of `A` (`R`: 3, `[t]× R`: 5), of `B` (`R`: 3, `−Rᵀ t`: 3, then `[·]× Rᵀ`: 5) and
/// the unit-norm defect of `q` (2): `c = 8 + 11 + 2 = 21`. `F` enters as `FΣ + ΣFᵀ` and
/// `M|Σ| ≤ M|Σ|Mᵀ` (`diag M ≥ 1`), so `k = 4D + 2c`.
const ROUND_TRIP_AD: usize = 42;

/// The round trip `to_right(to_left(Σ))` against `Σ`, as a fraction of its bound.
fn round_trip<S: Sample, G: LieGroup<S>, const D: usize>(c: &Case<D>) -> f64 {
    let g = c.gaussian::<S, G>();
    let back = g.to_left().to_right();
    let m = abs_mul(&ad::<S, G, D>(&g.mean.inverse()), &ad::<S, G, D>(&g.mean));
    let s = f64_of(g.cov());
    let k = gamma::<S>(4 * D + ROUND_TRIP_AD);
    let bound = abs_sandwich(&m, &s).map(|r| r.map(|x| k * x));
    ratio(&f64_of(back.cov()), &s, &bound)
}

/// `to_left` and `to_right` against `reference::sen3jac_sandwich` with `J = Ad`, as a fraction of
/// `2γ_{2D} |A||Σ||A|ᵀ`: both are within `γ_{2D}` of the exact product (see [`ROUND_TRIP_AD`]),
/// so their difference is within twice that; one bound for every block, and the per-block loss
/// of GG.13(c) is what it reduces to at a large translation.
fn twins<S: Sample, const N: usize, const D: usize>(c: &Case<D>) -> f64 {
    let g = c.gaussian::<S, SEn3<S, N>>();
    let twin = |x: &SEn3<S, N>, cov: &Matrix<S, D, D>| {
        let mut out = [[S::zero(); D]; D];
        reference::sen3jac_sandwich(
            &x.adjoint(),
            cov,
            &mut StridedMut::with_strides(out.as_flattened_mut(), D, D, D, 1),
        );
        let want = out.map(|r| r.map(S::value_f64));
        let bound = abs_sandwich(&ad::<S, SEn3<S, N>, D>(x), &f64_of(cov))
            .map(|r| r.map(|v| 2.0 * gamma::<S>(2 * D) * v));
        (want, bound)
    };
    let left = g.to_left();
    let (want, bound) = twin(&g.mean, g.cov());
    let l = ratio(&f64_of(left.cov()), &want, &bound);
    let (want, bound) = twin(&left.mean.inverse(), left.cov());
    let r = ratio(&f64_of(left.to_right().cov()), &want, &bound);
    laws::worst(l, r)
}

/// `δᵀ Σ⁻¹ δ` in `f64` by Cholesky, from `Σ`'s lower triangle.
fn shadow_d2<const D: usize>(s: &[[f64; D]; D], delta: &[f64; D]) -> f64 {
    let mut l = [[0.0_f64; D]; D];
    for j in 0..D {
        let d = s[j][j] - (0..j).map(|k| l[j][k] * l[j][k]).sum::<f64>();
        l[j][j] = d.sqrt();
        for i in j + 1..D {
            l[i][j] = (s[i][j] - (0..j).map(|k| l[i][k] * l[j][k]).sum::<f64>()) / l[j][j];
        }
    }
    let mut y = [0.0_f64; D];
    for i in 0..D {
        y[i] = (delta[i] - (0..i).map(|k| l[i][k] * y[k]).sum::<f64>()) / l[i][i];
    }
    y.iter().map(|x| x * x).sum()
}

/// GG.12's `c_D`: `|d̂² − d²|/d² ≤ c_D u/λ_min(H)`, `c_D u = Dγ_{D+1} + 2Dγ_D + γ_D`.
fn c_d(d: usize) -> f64 {
    (3 * d * d + 2 * d) as f64
}

/// The point at the residual `ξ`, `‖ξ‖ = 1/2` along the case's `v` turned by one index. Not
/// smaller: `⊖` carries an absolute `O(u)` from the composition it takes the `Log` of, so a short
/// `ξ` measures that and not `mahalanobis_sq`.
fn point<S: Sample, G: LieGroup<S>, const D: usize>(c: &Case<D>, mean: &G) -> G {
    let n = 2.0 * laws::norm(&c.v).max(f64::MIN_POSITIVE);
    let xi: [f64; D] = array::from_fn(|i| c.v[(i + 1) % D] / n);
    mean.rplus(&laws::tangent::<S, G, D>(&xi))
}

/// `mahalanobis_sq` against [`shadow_d2`] of the same `δ` and the same stored `Σ`, as a fraction
/// of GG.12's bound (doubled at `f64`, where the shadow's own rounding is the subject's).
fn shadow<S: Sample, G: LieGroup<S>, Sd: Side, const D: usize>(
    g: &Gaussian<S, G, Sd, D>,
    x: &G,
    lambda: f64,
) -> f64 {
    let (d2, ok) = g.mahalanobis_sq(x);
    assert!(ok.all(), "mask clear on a positive definite Σ");
    let mut delta = [S::zero(); D];
    crate::Tangent::write_dense(&Sd::minus(x, &g.mean), &mut delta);
    let want = shadow_d2(&f64_of(g.cov()), &delta.map(S::value_f64));
    let twice = if laws::unit::<S>() < 1e-10 { 2.0 } else { 1.0 };
    let bound = twice * c_d(D) * laws::unit::<S>() / lambda;
    (d2.value_f64() - want).abs() / want / bound
}

/// `d²` of a point on the right and on the left (GG.10(a)), in `u`, relative. Well conditioned on
/// both sides: lever `1` and `σ_φ = σ_ρ`, so `λ_min(H_L)` is not GG.13(b)'s `σ_ρ²/(2σ_φ²‖t‖²)`.
fn sides<S: Sample, G: LieGroup<S>, const D: usize>(c: &Case<D>) -> f64 {
    let c = Case {
        lever: 1.0,
        sphi: c.srho,
        ..*c
    };
    let g = c.gaussian::<S, G>();
    let x = point::<S, G, D>(&c, &g.mean);
    let (r, l) = (g.mahalanobis_sq(&x).0, g.to_left().mahalanobis_sq(&x).0);
    (r.value_f64() - l.value_f64()).abs() / r.value_f64() / laws::unit::<S>()
}

fn symmetric<S: Real, const D: usize>(m: &Matrix<S, D, D>) -> bool {
    (0..D).all(|i| {
        (0..i).all(|j| m.get(i, j).value_f64().to_bits() == m.get(j, i).value_f64().to_bits())
    })
}

// Worst of `measure_gaussian` (10⁵ cases each), as a fraction of each bound — round trip `f64` /
// `f32`: SE3 0.212 / 0.207, SE23 0.175 / 0.195, SO3 0.269 / 0.245, SO3×R3 0.212 / 0.207 (without
// `ROUND_TRIP_AD` SO3 would read 1.21); twins SE3 0.345, SE23 0.277; shadow `f32` at most 0.151
// (`f64` 0: the shadow is the same recurrence in the same order). Sides, in `u`: SE3 32.8, SE23
// 25.1, SO3 16.9, SO3×R3 12.5.
const SIDES: f64 = 64.0;

macro_rules! gaussian_for {
    ($p:ident, $G:ident, $D:literal) => {
        mod $p {
            use super::*;
            proptest! {
                #[test]
                fn round_trip_within_sandwich_bound(c in case::<$D>()) {
                    laws::within(round_trip::<f64, $G<f64>, $D>(&c), 1.0)?;
                    laws::within(round_trip::<f32, $G<f32>, $D>(&c), 1.0)?;
                }
                #[test]
                fn mahalanobis_matches_dense_shadow(c in case::<$D>()) {
                    let lambda = 1.0 - c.rho;
                    let g = c.gaussian::<f64, $G<f64>>();
                    let x = point::<f64, $G<f64>, $D>(&c, &g.mean);
                    laws::within(shadow(&g, &x, lambda), 1.0)?;
                    let g = c.gaussian::<f32, $G<f32>>();
                    let x = point::<f32, $G<f32>, $D>(&c, &g.mean);
                    laws::within(shadow(&g, &x, lambda), 1.0)?;
                }
                #[test]
                fn mahalanobis_is_side_invariant(c in case::<$D>()) {
                    laws::within(sides::<f64, $G<f64>, $D>(&c), SIDES)?;
                }
                #[test]
                fn every_method_stores_a_symmetric_cov(c in case::<$D>()) {
                    let mut raw = c.cov::<f64>();
                    raw.set(0, $D - 1, 7.0); // an upper triangle that disagrees is not read
                    let g = Gaussian::<f64, $G<f64>, Right, $D>::new(c.mean::<f64, $G<f64>>(), raw);
                    prop_assert!(symmetric(g.cov()));
                    prop_assert!(g.cov().get(0, $D - 1).to_bits() == c.cov::<f64>().get($D - 1, 0).to_bits());
                    prop_assert!(symmetric(g.to_left().cov()));
                    prop_assert!(symmetric(g.to_left().to_right().cov()));
                    let j = g.mean.adjoint();
                    prop_assert!(symmetric(g.propagate(&j, g.mean).cov()));
                }
                /// `Whitener::mahalanobis_sq` is `mahalanobis_sq`'s value to the bit, and the
                /// mask is `chol`'s, on both sides and at both precisions (`0066`).
                #[test]
                fn the_whitener_is_mahalanobis_sq_to_the_bit(c in case::<$D>()) {
                    let g = c.gaussian::<f64, $G<f64>>();
                    let x = point::<f64, $G<f64>, $D>(&c, &g.mean);
                    let (w, ok) = g.whitener();
                    let (d2, mask) = g.mahalanobis_sq(&x);
                    prop_assert!(w.mahalanobis_sq(&x).to_bits() == d2.to_bits() && ok == mask);
                    let l = g.to_left();
                    let (w, _) = l.whitener();
                    prop_assert!(w.mahalanobis_sq(&x).to_bits() == l.mahalanobis_sq(&x).0.to_bits());
                    let g = c.gaussian::<f32, $G<f32>>();
                    let x = point::<f32, $G<f32>, $D>(&c, &g.mean);
                    prop_assert!(g.whitener().0.mahalanobis_sq(&x).to_bits() == g.mahalanobis_sq(&x).0.to_bits());
                }
                #[test]
                fn propagate_by_the_identity_keeps_cov(c in case::<$D>()) {
                    let g = c.gaussian::<f64, $G<f64>>();
                    let p = g.propagate(&<$G<f64> as LieGroup<f64>>::Jac::identity(), g.mean);
                    for i in 0..$D {
                        for k in 0..$D {
                            // `(a − b)` is `+0` exactly when `a == b`, signed zeros included.
                            prop_assert!((p.cov().get(i, k) - g.cov().get(i, k)).abs().to_bits() == 0);
                        }
                    }
                }
            }

            #[test]
            fn an_indefinite_cov_clears_the_mask() {
                let mut cov = Matrix::<f64, $D, $D>::identity();
                cov.set($D - 1, $D - 1, -1.0);
                let g = Gaussian::<f64, $G<f64>, Left, $D>::new(<$G<f64>>::identity(), cov);
                assert!(!g.mahalanobis_sq(&<$G<f64>>::identity()).1);
            }
        }
    };
}

gaussian_for!(se3, Se3, 6);
gaussian_for!(se23, Se23, 9);
gaussian_for!(so3, SO3, 3);
gaussian_for!(so3_r3, So3R3, 6);

proptest! {
    #[test]
    fn to_left_and_to_right_match_reference_se3(c in case::<6>()) {
        laws::within(twins::<f64, 1, 6>(&c), 1.0)?;
        laws::within(twins::<f32, 1, 6>(&c), 1.0)?;
    }
    #[test]
    fn to_left_and_to_right_match_reference_se23(c in case::<9>()) {
        laws::within(twins::<f64, 2, 9>(&c), 1.0)?;
        laws::within(twins::<f32, 2, 9>(&c), 1.0)?;
    }
}

/// The worst fraction of each bound over `10⁵` seeded cases; the figures the header records.
#[test]
#[ignore = "measurement: prints the figures the bounds are recorded from"]
#[allow(clippy::print_stdout)]
fn measure_gaussian() {
    fn group<G64: LieGroup<f64>, G32: LieGroup<f32>, const D: usize>(
        name: &str,
    ) -> std::string::String {
        let mut rng = laws::Rng(0x6761_7573_7300_0001);
        let mut w = [0.0_f64; 5];
        for _ in 0..100_000 {
            let c = Case::<D>::from_rng(&mut rng);
            w[0] = laws::worst(w[0], round_trip::<f64, G64, D>(&c));
            w[1] = laws::worst(w[1], round_trip::<f32, G32, D>(&c));
            let lambda = 1.0 - c.rho;
            let g = c.gaussian::<f64, G64>();
            w[2] = laws::worst(w[2], shadow(&g, &point::<f64, G64, D>(&c, &g.mean), lambda));
            let g = c.gaussian::<f32, G32>();
            w[3] = laws::worst(w[3], shadow(&g, &point::<f32, G32, D>(&c, &g.mean), lambda));
            w[4] = laws::worst(w[4], sides::<f64, G64, D>(&c));
        }
        format!(
            "{name}: round trip f64 {:.4} f32 {:.4}; shadow f64 {:.4} f32 {:.4}; sides {:.3} u",
            w[0], w[1], w[2], w[3], w[4]
        )
    }
    std::println!("{}", group::<Se3<f64>, Se3<f32>, 6>("se3"));
    std::println!("{}", group::<Se23<f64>, Se23<f32>, 9>("se23"));
    std::println!("{}", group::<SO3<f64>, SO3<f32>, 3>("so3"));
    std::println!("{}", group::<So3R3<f64>, So3R3<f32>, 6>("so3_r3"));
    let mut rng = laws::Rng(0x6761_7573_7300_0002);
    let mut t = [0.0_f64; 2];
    for _ in 0..100_000 {
        let c6 = Case::<6>::from_rng(&mut rng);
        let c9 = Case::<9>::from_rng(&mut rng);
        t[0] = laws::worst(
            t[0],
            laws::worst(twins::<f64, 1, 6>(&c6), twins::<f32, 1, 6>(&c6)),
        );
        t[1] = laws::worst(
            t[1],
            laws::worst(twins::<f64, 2, 9>(&c9), twins::<f32, 2, 9>(&c9)),
        );
    }
    std::println!("twins: se3 {:.4}, se23 {:.4}", t[0], t[1]);
}

// Joint laws (`0124`, GG.15): `between`, `compose` and `inverse`.
//
// A joint case is a pair of means and a `2D x 2D` covariance built in `f64` and rounded once. The
// first mean is `Exp(τ_a)`, its translation scaled by a lever up to `10³` as above; the second is
// `Exp(τ_b)` the same way, or (`rigid`) `a Δ` with `Δ = Exp(τ_b / 10)`, a second sensor attached
// to the first. The covariance is `D₀ C D₀` over both factors, `C = (1 − ρ) I + ρ v vᵀ`, or, rigid,
// GG.15(d)'s: `Σ_aa` that over the first factor, `ξ_b = Ad_{Δ⁻¹} ξ_a + η`, `Σ_η = 10⁻⁶ D₀²`, so the
// four terms of the right `between` cancel to `Σ_η`.

#[derive(Clone, Copy, Debug)]
struct Joint<const D: usize, const D2: usize> {
    a: [f64; D],
    b: [f64; D],
    lever: f64,
    sphi: f64,
    srho: f64,
    v: [f64; D2],
    rho: f64,
    rigid: bool,
}

fn joint_case<const D: usize, const D2: usize>() -> impl Strategy<Value = Joint<D, D2>> {
    (
        laws::sample::<D>(),
        laws::sample::<D>(),
        0_i32..=3,
        -3_i32..=0,
        -3_i32..=0,
        laws::sample::<D2>(),
        0.0_f64..0.9,
        proptest::bool::ANY,
    )
        .prop_map(|(a, b, l, p, r, v, rho, rigid)| Joint {
            a,
            b,
            lever: 10_f64.powi(l),
            sphi: 10_f64.powi(p),
            srho: 10_f64.powi(r),
            v,
            rho,
            rigid,
        })
}

impl<const D: usize, const D2: usize> Joint<D, D2> {
    fn from_rng(rng: &mut laws::Rng) -> Self {
        let (a, b, v) = (rng.shaped::<D>(), rng.shaped::<D>(), rng.shaped::<D2>());
        let mut e = || (rng.next() % 4) as i32;
        let (l, p, r) = (e(), -e(), -e());
        let rigid = rng.next() % 2 == 0;
        Joint {
            a,
            b,
            lever: 10_f64.powi(l),
            sphi: 10_f64.powi(p),
            srho: 10_f64.powi(r),
            v,
            rho: 0.45 * (rng.unif() + 1.0),
            rigid,
        }
    }

    /// The lever scales the translation components: not `φ` (`i < 3`), and not Sim(3)'s `σ`.
    fn pose<S: Sample, G: LieGroup<S>>(&self, t: &[f64; D]) -> G {
        let tau: [f64; D] = array::from_fn(|i| {
            let scaled = i >= 3 && !(D == 7 && i == 6);
            t[i] * if scaled { self.lever } else { 1.0 }
        });
        G::exp(&laws::tangent::<S, G, D>(&tau))
    }

    fn delta<S: Sample, G: LieGroup<S>>(&self) -> G {
        G::exp(&laws::tangent::<S, G, D>(&self.b.map(|x| x / 10.0)))
    }

    fn means<S: Sample, G: LieGroup<S>>(&self) -> (G, G) {
        let a = self.pose::<S, G>(&self.a);
        let b = if self.rigid {
            a * self.delta::<S, G>()
        } else {
            self.pose::<S, G>(&self.b)
        };
        (a, b)
    }

    fn d0(&self, i: usize) -> f64 {
        if i % D < 3 {
            self.sphi
        } else {
            self.srho
        }
    }

    /// The joint covariance in `f64`; `t` is `Ad_{Δ⁻¹}` from the `f64` group, read when rigid.
    fn cov64(&self, t: &[[f64; D]; D]) -> [[f64; D2]; D2] {
        let n = laws::norm(&self.v).max(f64::MIN_POSITIVE);
        let v: [f64; D2] = array::from_fn(|i| self.v[i] / n);
        let c = |i: usize, j: usize| {
            let cij = if i == j { 1.0 - self.rho } else { 0.0 } + self.rho * v[i] * v[j];
            self.d0(i) * cij * self.d0(j)
        };
        if !self.rigid {
            return array::from_fn(|i| array::from_fn(|j| c(i, j)));
        }
        let aa: [[f64; D]; D] = array::from_fn(|i| array::from_fn(|j| c(i, j)));
        let ab: [[f64; D]; D] =
            array::from_fn(|i| array::from_fn(|j| (0..D).map(|k| aa[i][k] * t[j][k]).sum()));
        let bb: [[f64; D]; D] = array::from_fn(|i| {
            array::from_fn(|j| {
                let tat: f64 = (0..D).map(|k| t[i][k] * ab[k][j]).sum();
                tat + if i == j {
                    1e-6 * self.d0(i) * self.d0(i)
                } else {
                    0.0
                }
            })
        });
        array::from_fn(|i| {
            array::from_fn(|j| match (i < D, j < D) {
                (true, true) => aa[i][j],
                (true, false) => ab[i][j - D],
                (false, true) => ab[j][i - D],
                (false, false) => bb[i - D][j - D],
            })
        })
    }

    fn joint<S: Sample, G: LieGroup<S>, Sd: Side>(
        &self,
        t: &[[f64; D]; D],
    ) -> Gaussian<S, Product<G, G>, Sd, D2> {
        let (a, b) = self.means::<S, G>();
        let c = self.cov64(t);
        let cov = Matrix::from_cols(array::from_fn(|j| {
            Vector(array::from_fn(|i| S::constant(c[i][j])))
        }));
        Gaussian::new(Product::from_parts(a, b), cov)
    }
}

/// `Ad_{Δ⁻¹}` of the case's `Δ`, dense in `f64`.
fn ad_dinv<G: LieGroup<f64>, const D: usize, const D2: usize>(c: &Joint<D, D2>) -> [[f64; D]; D] {
    ad::<f64, G, D>(&c.delta::<f64, G>().inverse())
}

fn f64_rect<S: Real, const R: usize, const C: usize>(m: &Matrix<S, R, C>) -> [[f64; C]; R] {
    array::from_fn(|r| array::from_fn(|c| m.get(r, c).value_f64()))
}

/// The dense `[J_a J_b]` in `f64`, row-major.
fn jdense<S: Real, G: LieGroup<S>, const D: usize, const D2: usize>(
    ja: &G::Jac,
    jb: &G::Jac,
) -> [[f64; D2]; D] {
    let (a, b) = (
        reference::dense::<S, G::Tangent, G::Jac, D>(ja),
        reference::dense::<S, G::Tangent, G::Jac, D>(jb),
    );
    array::from_fn(|r| {
        array::from_fn(|c| {
            if c < D {
                a[r][c].value_f64()
            } else {
                b[r][c - D].value_f64()
            }
        })
    })
}

/// `m s mᵀ` in `f64` for a `D x D2` `m`, each sum left to right; `abs` takes `|m| |s| |m|ᵀ`.
fn rect_sandwich<const D: usize, const D2: usize>(
    m: &[[f64; D2]; D],
    s: &[[f64; D2]; D2],
    abs: bool,
) -> [[f64; D]; D] {
    let f = |x: f64| if abs { x.abs() } else { x };
    array::from_fn(|i| {
        array::from_fn(|k| {
            (0..D2)
                .map(|p| {
                    (0..D2)
                        .map(|q| f(m[i][p]) * f(s[p][q]) * f(m[k][q]))
                        .sum::<f64>()
                })
                .sum()
        })
    })
}

fn add<const D: usize>(a: &[[f64; D]; D], b: &[[f64; D]; D]) -> [[f64; D]; D] {
    array::from_fn(|i| array::from_fn(|j| a[i][j] + b[i][j]))
}

fn scaled<const D: usize>(a: &[[f64; D]; D], k: f64) -> [[f64; D]; D] {
    a.map(|r| r.map(|x| k * x))
}

/// `[J_a J_b]` of `between` (`first`) or `compose`, from the same rows the twins read.
fn rows<S: Real, G: LieGroup<S>, Sd: Side, const D: usize, const D2: usize>(
    a: &G,
    b: &G,
    compose: bool,
) -> [[f64; D2]; D] {
    let (ja, jb) = if compose {
        a.compose_jacobians::<Sd>(b)
    } else {
        let (jb, ja) = b.inv_mul_jacobians::<Sd>(a);
        (ja, jb)
    };
    jdense::<S, G, D, D2>(&ja, &jb)
}

/// The kernel against its dense twin, in units of `u |J||Σ||J|ᵀ` componentwise: the `k` of
/// `γ_k`, measured.
fn twin_k<S: Real, G: LieGroup<S>, Sd: Side, const D: usize, const D2: usize>(
    joint: &Gaussian<S, Product<G, G>, Sd, D2>,
    compose: bool,
) -> f64 {
    let got = if compose {
        joint.compose::<D>()
    } else {
        joint.between::<D>()
    };
    let mut out = [[S::zero(); D]; D];
    let mut view = StridedMut::with_strides(out.as_flattened_mut(), D, D, D, 1);
    if compose {
        reference::gaussian_compose::<S, G, Sd, D, D2>(joint, &mut view);
    } else {
        reference::gaussian_between::<S, G, Sd, D, D2>(joint, &mut view);
    }
    let (a, b) = joint.mean.parts();
    let j = rows::<S, G, Sd, D, D2>(a, b, compose);
    let bound = scaled(
        &rect_sandwich(&j, &f64_rect(joint.cov()), true),
        laws::unit::<S>(),
    );
    ratio(
        &f64_of(got.cov()),
        &out.map(|r| r.map(S::value_f64)),
        &bound,
    )
}

/// The right `between` taken to the left equals the joint taken to the left and then `between`,
/// in units of `u (M_R|Σ|M_Rᵀ + M_L|Σ|M_Lᵀ)`: `M_R = |Ad_F||J_R|` and
/// `M_L = |Ad_{a⁻¹}| |[−I, I]| |diag(Ad_a, Ad_b)|`, the two paths' products of absolute values.
fn diagram_k<S: Sample, G: LieGroup<S>, const D: usize, const D2: usize>(
    c: &Joint<D, D2>,
    t: &[[f64; D]; D],
) -> f64 {
    let r = c.joint::<S, G, Right>(t);
    let (a, b) = r.mean.parts();
    let p = r.between::<D>().to_left();
    let q = r.to_left().between::<D>();
    let jr = rows::<S, G, Right, D, D2>(a, b, false);
    let adf = ad::<S, G, D>(&b.inv_mul(a)).map(|r| r.map(f64::abs));
    let mr: [[f64; D2]; D] =
        array::from_fn(|i| array::from_fn(|j| (0..D).map(|k| adf[i][k] * jr[k][j].abs()).sum()));
    let (aai, aa, ab) = (
        ad::<S, G, D>(&a.inverse()),
        ad::<S, G, D>(a),
        ad::<S, G, D>(b),
    );
    let (la, lb) = (abs_mul(&aai, &aa), abs_mul(&aai, &ab));
    let ml: [[f64; D2]; D] =
        array::from_fn(|i| array::from_fn(|j| if j < D { la[i][j] } else { lb[i][j - D] }));
    let s = f64_rect(r.cov());
    let bound = scaled(
        &add(&rect_sandwich(&mr, &s, true), &rect_sandwich(&ml, &s, true)),
        laws::unit::<S>(),
    );
    ratio(&f64_of(p.cov()), &f64_of(q.cov()), &bound)
}

/// `joint` with its first factor inverted: mean `(a⁻¹, b)`, `Σ'_aa = aa`, `Σ'_ab = −T Σ_ab`.
fn first_inverted<S: Real, G: LieGroup<S>, Sd: Side, const D: usize, const D2: usize>(
    joint: &Gaussian<S, Product<G, G>, Sd, D2>,
    aa: &Matrix<S, D, D>,
    t: &G::Jac,
) -> Gaussian<S, Product<G, G>, Sd, D2> {
    let (a, b) = joint.mean.parts();
    let s = joint.cov();
    let nt = t.neg();
    let y: [[S; D]; D] = array::from_fn(|c| {
        let col: [S; D] = array::from_fn(|r| s.get(r, D + c));
        let mut out = [S::zero(); D];
        crate::Tangent::write_dense(
            &nt.apply(&<G::Tangent as crate::Tangent<S>>::read_dense(&col)),
            &mut out,
        );
        out
    });
    let cov = Matrix::from_cols(array::from_fn(|j| {
        Vector(array::from_fn(|i| match (i < D, j < D) {
            (true, true) => aa.get(i, j),
            (true, false) => y[j - D][i],
            (false, true) => y[i - D][j],
            (false, false) => s.get(i, j),
        }))
    }));
    Gaussian::new(Product::from_parts(a.inverse(), *b), cov)
}

/// `between` against `compose` of the joint with its first factor's law inverted (GG.15(a)) and
/// taken back to its side, its cross block mapped by `−T`: `T = Ad_a` on the right, `Ad_{a⁻¹}` on
/// the left. In units of `u (|J_β||Σ||J_β|ᵀ + M|Σ|Mᵀ)`, `M = |J_κ| diag(|T|, I)`.
fn via_inverse_k<S: Sample, G: LieGroup<S>, const D: usize, const D2: usize>(
    c: &Joint<D, D2>,
    t: &[[f64; D]; D],
) -> f64 {
    fn score<S: Real, G: LieGroup<S>, Sd: Side, const D: usize, const D2: usize>(
        joint: &Gaussian<S, Product<G, G>, Sd, D2>,
        inverted: &Gaussian<S, Product<G, G>, Sd, D2>,
        t: &G::Jac,
    ) -> f64 {
        let (a, b) = joint.mean.parts();
        let (ai, _) = inverted.mean.parts();
        let jb = rows::<S, G, Sd, D, D2>(a, b, false);
        let jk = rows::<S, G, Sd, D, D2>(ai, b, true);
        let td = reference::dense::<S, G::Tangent, G::Jac, D>(t).map(|r| r.map(S::value_f64));
        let m: [[f64; D2]; D] = array::from_fn(|i| {
            array::from_fn(|j| {
                if j < D {
                    (0..D).map(|k| jk[i][k].abs() * td[k][j].abs()).sum()
                } else {
                    jk[i][j].abs()
                }
            })
        });
        let s = f64_rect(joint.cov());
        let bound = scaled(
            &add(&rect_sandwich(&jb, &s, true), &rect_sandwich(&m, &s, true)),
            laws::unit::<S>(),
        );
        let (p, q) = (joint.between::<D>(), inverted.compose::<D>());
        ratio(&f64_of(p.cov()), &f64_of(q.cov()), &bound)
    }
    let r = c.joint::<S, G, Right>(t);
    let a = *r.mean.parts().0;
    let aa = Gaussian::<S, G, Right, D>::new(a, block::<S, D, D2>(r.cov(), 0, 0));
    let ta = a.adjoint();
    let right = score::<S, G, Right, D, D2>(
        &r,
        &first_inverted(&r, aa.inverse().to_right().cov(), &ta),
        &ta,
    );
    let l = c.joint::<S, G, Left>(t);
    let al = Gaussian::<S, G, Left, D>::new(a, block::<S, D, D2>(l.cov(), 0, 0));
    let tl = a.inverse().adjoint();
    let left = score::<S, G, Left, D, D2>(
        &l,
        &first_inverted(&l, al.inverse().to_left().cov(), &tl),
        &tl,
    );
    laws::worst(right, left)
}

fn block<S: Real, const D: usize, const D2: usize>(
    m: &Matrix<S, D2, D2>,
    r0: usize,
    c0: usize,
) -> Matrix<S, D, D> {
    Matrix::from_cols(array::from_fn(|c| {
        Vector(array::from_fn(|r| m.get(r0 + r, c0 + c)))
    }))
}

/// With `Σ_ab = 0`, `compose` is GG.9(c): `propagate` of the first factor's law by `Ad_{b⁻¹}` plus
/// `Σ_bb` on the right, `Σ_aa` plus `propagate` of the second's by `Ad_a` on the left, **as
/// values**, every entry (`x − y` is `±0` exactly when the two are equal).
fn independent_is_gg9c<S: Sample, G: LieGroup<S>, const D: usize, const D2: usize>(
    c: &Joint<D, D2>,
    t: &[[f64; D]; D],
) -> bool {
    fn one<S: Real, G: LieGroup<S>, Sd: Side, const D: usize, const D2: usize>(
        joint: &Gaussian<S, Product<G, G>, Sd, D2>,
    ) -> bool {
        let s = joint.cov();
        let cov = Matrix::from_cols(array::from_fn(|j| {
            Vector(array::from_fn(|i| {
                if (i < D) == (j < D) {
                    s.get(i, j)
                } else {
                    S::zero()
                }
            }))
        }));
        let (a, b) = (*joint.mean.parts().0, *joint.mean.parts().1);
        let got = Gaussian::<S, Product<G, G>, Sd, D2>::new(Product::from_parts(a, b), cov)
            .compose::<D>();
        let (aa, bb) = (block::<S, D, D2>(&cov, 0, 0), block::<S, D, D2>(&cov, D, D));
        let want = |r: usize, c: usize| match Sd::IS_RIGHT {
            true => {
                let p =
                    Gaussian::<S, G, Sd, D>::new(a, aa).propagate(&b.inverse().adjoint(), a * b);
                p.cov().get(r, c) + bb.get(r, c)
            }
            false => {
                let p = Gaussian::<S, G, Sd, D>::new(b, bb).propagate(&a.adjoint(), a * b);
                aa.get(r, c) + p.cov().get(r, c)
            }
        };
        (0..D).all(|r| (0..D).all(|c| (got.cov().get(r, c) - want(r, c)).value_f64() == 0.0))
    }
    one::<S, G, Right, D, D2>(&c.joint::<S, G, Right>(t))
        && one::<S, G, Left, D, D2>(&c.joint::<S, G, Left>(t))
}

/// `inverse` copies the covariance bit for bit and takes `mean.inverse()`, and twice returns the
/// covariance bit for bit, on both sides.
fn inverse_is_exact<S: Sample, G: LieGroup<S>, const D: usize, const D2: usize>(
    c: &Joint<D, D2>,
) -> bool {
    let (a, _) = c.means::<S, G>();
    let s = block::<S, D, D2>(c.joint::<S, G, Right>(&[[0.0; D]; D]).cov(), 0, 0);
    let bits = |m: &Matrix<S, D, D>| -> [[u64; D]; D] {
        array::from_fn(|r| array::from_fn(|c| m.get(r, c).value_f64().to_bits()))
    };
    let tbits = |g: &G| -> [u64; D] {
        let mut out = [S::zero(); D];
        crate::Tangent::write_dense(&g.log(), &mut out);
        out.map(|x| x.value_f64().to_bits())
    };
    let r = Gaussian::<S, G, Right, D>::new(a, s);
    let l = Gaussian::<S, G, Left, D>::new(a, s);
    let (ri, li) = (r.inverse(), l.inverse());
    bits(ri.cov()) == bits(r.cov())
        && bits(li.cov()) == bits(l.cov())
        && tbits(&ri.mean) == tbits(&a.inverse())
        && tbits(&li.mean) == tbits(&a.inverse())
        && bits(ri.inverse().cov()) == bits(r.cov())
        && bits(li.inverse().cov()) == bits(l.cov())
}

/// The three misreadings of GG.15(d), each a dense `f64` law, against the right `between`'s twin
/// in the twin's units (`twin_k`'s): the left pair on the right law, `Ad_F` for `Ad_F⁻¹`, and the
/// cross block transposed. Each must exceed the bound by far, so the twin is seen to fail.
fn misreadings_k<G: LieGroup<f64>, const D: usize, const D2: usize>(
    c: &Joint<D, D2>,
    t: &[[f64; D]; D],
) -> [f64; 3] {
    let joint = c.joint::<f64, G, Right>(t);
    let (a, b) = joint.mean.parts();
    let mut out = [[0.0; D]; D];
    let mut view = StridedMut::with_strides(out.as_flattened_mut(), D, D, D, 1);
    reference::gaussian_between::<f64, G, Right, D, D2>(&joint, &mut view);
    let s = f64_rect(joint.cov());
    let jr = rows::<f64, G, Right, D, D2>(a, b, false);
    let bound = scaled(&rect_sandwich(&jr, &s, true), laws::unit::<f64>());
    let left = rows::<f64, G, Left, D, D2>(a, b, false);
    let adf = jdense::<f64, G, D, D2>(
        &b.inv_mul(a).adjoint().neg(),
        &<G::Jac as Jac<f64, G::Tangent>>::identity(),
    );
    let transposed: [[f64; D2]; D2] = array::from_fn(|i| {
        array::from_fn(|j| match (i < D, j < D) {
            (true, false) => s[j - D][i + D],
            (false, true) => s[i - D][j + D],
            _ => s[i][j],
        })
    });
    [
        rect_sandwich(&left, &s, false),
        rect_sandwich(&adf, &s, false),
        rect_sandwich(&jr, &transposed, false),
    ]
    .map(|bad| ratio(&bad, &out, &bound))
}

/// The fewest `u` by which each misreading of [`misreadings_k`] misses, over `n` seeded cases.
fn misreadings_min<G: LieGroup<f64>, const D: usize, const D2: usize>(n: usize) -> [f64; 3] {
    let mut rng = laws::Rng(0x0124_6D69_7372_6561);
    let mut w = [f64::INFINITY; 3];
    for _ in 0..n {
        let c = Joint::<D, D2>::from_rng(&mut rng);
        let got = misreadings_k::<G, D, D2>(&c, &ad_dinv::<G, D, D2>(&c));
        for (acc, v) in w.iter_mut().zip(got) {
            // NaN is no evidence of a miss.
            *acc = if v.is_nan() { f64::NAN } else { acc.min(v) };
        }
    }
    w
}

macro_rules! joint_for {
    ($m:ident, $G:ident, $D:literal, $D2:literal) => {
        mod $m {
            use super::*;
            const D: usize = $D;
            const D2: usize = $D2;

            fn t(c: &Joint<D, D2>) -> [[f64; D]; D] {
                ad_dinv::<$G<f64>, D, D2>(c)
            }
            fn twins(c: &Joint<D, D2>, compose: bool) -> f64 {
                let t = t(c);
                [
                    twin_k::<f64, $G<f64>, Right, D, D2>(&c.joint(&t), compose),
                    twin_k::<f64, $G<f64>, Left, D, D2>(&c.joint(&t), compose),
                    twin_k::<f32, $G<f32>, Right, D, D2>(&c.joint(&t), compose),
                    twin_k::<f32, $G<f32>, Left, D, D2>(&c.joint(&t), compose),
                ]
                .into_iter()
                .fold(0.0, laws::worst)
            }
            fn diagram(c: &Joint<D, D2>) -> f64 {
                let t = t(c);
                laws::worst(
                    diagram_k::<f64, $G<f64>, D, D2>(c, &t),
                    diagram_k::<f32, $G<f32>, D, D2>(c, &t),
                )
            }
            fn via_inverse(c: &Joint<D, D2>) -> f64 {
                let t = t(c);
                laws::worst(
                    via_inverse_k::<f64, $G<f64>, D, D2>(c, &t),
                    via_inverse_k::<f32, $G<f32>, D, D2>(c, &t),
                )
            }

            proptest! {
                #[test]
                fn gaussian_between_matches_reference(c in joint_case::<D, D2>()) {
                    laws::within(twins(&c, false), JOINT_TWIN)?;
                }
                #[test]
                fn gaussian_compose_matches_reference(c in joint_case::<D, D2>()) {
                    laws::within(twins(&c, true), JOINT_TWIN)?;
                }
                #[test]
                fn the_side_diagram_commutes(c in joint_case::<D, D2>()) {
                    laws::within(diagram(&c), JOINT_DIAGRAM)?;
                }
                #[test]
                fn between_is_compose_after_inverse(c in joint_case::<D, D2>()) {
                    laws::within(via_inverse(&c), JOINT_VIA_INVERSE)?;
                }
                #[test]
                fn independence_recovers_gg9c(c in joint_case::<D, D2>()) {
                    let t = t(&c);
                    prop_assert!(independent_is_gg9c::<f64, $G<f64>, D, D2>(&c, &t));
                    prop_assert!(independent_is_gg9c::<f32, $G<f32>, D, D2>(&c, &t));
                }
                #[test]
                fn gaussian_inverse_is_exact(c in joint_case::<D, D2>()) {
                    prop_assert!(inverse_is_exact::<f64, $G<f64>, D, D2>(&c));
                    prop_assert!(inverse_is_exact::<f32, $G<f32>, D, D2>(&c));
                }
            }

            /// The worst of each law over `10⁵` seeded cases, in its own units, and the fewest
            /// `u` each misreading misses by over `10⁴`: the figures the bounds are recorded from.
            #[test]
            #[ignore = "measurement: prints the figures the bounds are recorded from"]
            #[allow(clippy::print_stdout)]
            fn measure_joint() {
                let mut rng = laws::Rng(0x0124_6A6F_696E_7400);
                let mut w = [0.0_f64; 4];
                for _ in 0..100_000 {
                    let c = Joint::<D, D2>::from_rng(&mut rng);
                    let got = [
                        twins(&c, false),
                        twins(&c, true),
                        diagram(&c),
                        via_inverse(&c),
                    ];
                    for (acc, v) in w.iter_mut().zip(got) {
                        *acc = laws::worst(*acc, v);
                    }
                }
                let m = misreadings_min::<$G<f64>, D, D2>(10_000);
                std::println!(
                    "{}: between {:.3} compose {:.3} diagram {:.3} via inverse {:.3}; \
                     misreadings left pair {:.3e} Ad_F {:.3e} transposed {:.3e}",
                    stringify!($m),
                    w[0],
                    w[1],
                    w[2],
                    w[3],
                    m[0],
                    m[1],
                    m[2]
                );
            }
        }
    };
}

/// [`misreadings_k`]'s three, each over `10³` seeded cases: the fewest `u` by which it misses must
/// be far above the twin's bound. Not on `R³`, whose adjoint is `I`: there the left pair and
/// `Ad_F` are the right law.
macro_rules! rejects_for {
    ($m:ident, $G:ident, $D:literal, $D2:literal) => {
        mod $m {
            use super::*;
            fn misses(i: usize) -> f64 {
                misreadings_min::<$G<f64>, $D, $D2>(1_000)[i]
            }
            #[test]
            fn between_rejects_the_left_pair_on_a_right_law() {
                assert!(misses(0) > MISREADING, "{}", misses(0));
            }
            #[test]
            fn between_rejects_ad_f_for_its_inverse() {
                assert!(misses(1) > MISREADING, "{}", misses(1));
            }
            #[test]
            fn between_rejects_the_cross_block_transposed() {
                assert!(misses(2) > MISREADING, "{}", misses(2));
            }
        }
    };
}

// Worst of `measure_joint` (10⁵ cases each, both sides, `f64` and `f32` folded), in `u` of each
// law's componentwise bound — between / compose / diagram / via inverse: SO3 7.787 / 6.371 /
// 4.582 / 3.894, SE3 11.035 / 10.540 / 4.787 / 12.509, SE23 10.961 / 11.475 / 5.745 / 11.732,
// Sim3 11.614 / 10.967 / 6.081 / 36.741, R3 3.834 / 3.513 / 1.930 / 1.926. Each bound is twice the
// worst over the groups, rounded up: the twins' `k` of `γ_k |J||Σ||J|ᵀ` is `24` (`0124` decision
// 6). The misreadings miss the twin by at least 1.428e9 `u` (SO3's left pair; SE3 5.6e10, SE23
// 4.0e10, Sim3 1.3e12) over 10⁴ cases, so `1e6` is far from both.
const JOINT_TWIN: f64 = 24.0;
const JOINT_DIAGRAM: f64 = 13.0;
const JOINT_VIA_INVERSE: f64 = 74.0;
const MISREADING: f64 = 1e6;

mod joint {
    use super::*;
    joint_for!(so3, SO3, 3, 6);
    joint_for!(se3, Se3, 6, 12);
    joint_for!(se23, Se23, 9, 18);
    joint_for!(sim3, Sim3, 7, 14);
    joint_for!(rn3, Rn3, 3, 6);
    mod rejects {
        use super::*;
        rejects_for!(so3, SO3, 3, 6);
        rejects_for!(se3, Se3, 6, 12);
        rejects_for!(se23, Se23, 9, 18);
        rejects_for!(sim3, Sim3, 7, 14);
    }
}
