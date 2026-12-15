//! The groups' latency, by stratum (`docs/PHASE1.md` §9, `docs/PHASE3.md` §11).
//!
//! §11's list — `exp`, `log`, `compose`, `act`, `act_many`, `jr`, `jr_inv`, `adjoint`, `Jac::mul`
//! for SO(3), SE(3) and SE₂(3), per stratum, at `f64` and `f32` — plus `rminus_jacobians`, which
//! §11 does not list and which `SO3::rminus_jacobians`'s own rustdoc calls the crate's hottest
//! Jacobian path: one per residual per solver iteration. Two deferred optimisations are decided by
//! these rows (the grouped-coefficient fusion of `jr`/`jr_inv`, and fusing the two inversions of
//! `rminus_jacobians`), so the rows they would move are benched before either is attempted.
//!
//! **A second binary, not more rows in `coeffs`.** `bench-gate --against <binary>` takes one bench
//! binary, so a target of its own is what keeps a change to the groups from paying for the
//! coefficient kernel's 60 benchmarks and the other way round.
//!
//! Fixtures are the three strata of §9 — near-identity, generic, near-π — with `|φ| = θ` along
//! `(1, 2, 2)/3` and the translation columns fixed, so a row differs from its neighbour in `θ`
//! alone. A `⊖` row is the one that takes care: `x.rminus_jacobians(&base)` evaluates at
//! `τ = Log(base⁻¹ x)`, so two elements of the labelled `θ` about *different* axes would put it on
//! another stratum entirely — at `θ = π − 1e-6` about axes 63.6° apart, `τ` comes out near
//! 2.22 rad and the near-π arm is never reached. Those rows take `base = x · Exp(−τ)`, which makes
//! `Log(base⁻¹ x)` the labelled tangent itself. The `f32` fixture is the `f64` one rounded, which
//! is what a caller at `f32` holds;
//! `Real::lit` is not used, because `7.5e-8` and `π − 1e-6` are no binary32 and `lit` states its
//! argument is exactly representable.
//!
//! A baseline binary for `--against` is built **in this tree**, with only the bodies under test
//! reverted. Built in a separate git worktree instead, identical `se3/jr` code read 0.97 — a build
//! directory alone moves a row 2–3%, which is the layout effect `xtask::bench`'s docs warn about.
//!
//! Timing is a function of the host, not of the output bits, so nothing here is a D16 claim. The
//! gate is `cargo xtask bench-gate --against`, whose bracketed A/A control says how much of a ratio
//! is this machine rather than the code (`0033`, draft).

// `criterion_main!` generates an undocumented `main`; the workspace warns on `missing_docs` and
// `just lint` denies warnings. The attribute is the macro's, not this file's code.
#![allow(
    missing_docs,
    reason = "criterion_main! generates an undocumented `main`"
)]

use core::hint::black_box;
use core::time::Duration;

use criterion::measurement::WallTime;
use criterion::{criterion_group, criterion_main, BatchSize, BenchmarkGroup, Criterion};
use helicoid::{
    reference, so3, Chart, Gaussian, Jac, Left, LieGroup, Product, Right, RnTangent, S2Chart, SEn3,
    SEn3Tangent, SO3Tangent, Side, Sim3, Sim3Jac, Sim3Tangent, Tangent, S2, SE3, SO3,
};
use helicoid_linalg::{Mat2, Mat3, Matrix, Point, Point3, Real, Vec3, Vector};

/// `(name, θ)`: §9's three strata.
const THETA: &[(&str, f64)] = &[
    ("near-identity-7.5e-8", 7.5e-8),
    ("generic-1", 1.0),
    ("near-pi", core::f64::consts::PI - 1e-6),
];

/// `G::geodesic` behind a call LLVM may not inline, which is how every geodesic row times it.
///
/// Inlined into criterion's closure, a routine of a few hundred instructions is timed with
/// whatever LLVM made of it *there*: an unchanged `screw_pow` read 44.4 and 64.6 ns in two builds
/// differing only in other bench functions, and the provided body 79.5 and 59.5 (`0054`). A call
/// pins one compilation of the routine for baseline and candidate alike, so a ratio compares
/// routines and not two inlining decisions.
#[inline(never)]
fn geodesic_of<S: Real, G: LieGroup<S>>(x0: &G, x1: &G, t: S) -> G {
    G::geodesic(x0, x1, t)
}

/// `so3::gamma2` behind a call, for `geodesic_of`'s reason.
#[inline(never)]
fn gamma2_of<S: Real>(phi: &SO3Tangent<S>) -> Mat3<S> {
    so3::gamma2(phi)
}

/// `so3::gamma_apply_jacobians::<M>` behind a call, for `geodesic_of`'s reason.
#[inline(never)]
fn gamma_apply_jacobians_of<const M: usize, S: Real>(
    phi: &SO3Tangent<S>,
    v: Vec3<S>,
) -> (Vec3<S>, Mat3<S>, Mat3<S>) {
    so3::gamma_apply_jacobians::<M, S>(phi, v)
}

/// `so3::exp_gamma_apply` behind a call, for `geodesic_of`'s reason.
#[inline(never)]
fn exp_gamma_apply_of<S: Real>(phi: &SO3Tangent<S>, v: Vec3<S>) -> (SO3<S>, Vec3<S>, Vec3<S>) {
    so3::exp_gamma_apply(phi, v)
}

/// What `so3::exp_gamma_apply` fuses, as a caller writes it without it, behind one call (`0119`).
#[inline(never)]
fn exp_gamma_apply_separate<S: Real>(
    phi: &SO3Tangent<S>,
    v: Vec3<S>,
) -> (SO3<S>, Vec3<S>, Vec3<S>) {
    (SO3::exp(phi), so3::gamma1(phi) * v, so3::gamma2(phi) * v)
}

/// `so3::exp_gamma_apply_jacobians` behind a call, for `geodesic_of`'s reason.
#[inline(never)]
fn exp_gamma_apply_jacobians_of<S: Real>(
    phi: &SO3Tangent<S>,
    v: Vec3<S>,
) -> (SO3<S>, so3::GammaJacobians<S>, so3::GammaJacobians<S>) {
    so3::exp_gamma_apply_jacobians(phi, v)
}

/// What `so3::exp_gamma_apply_jacobians` fuses, as a caller writes it without it (`0119`).
#[inline(never)]
fn exp_gamma_apply_jacobians_separate<S: Real>(
    phi: &SO3Tangent<S>,
    v: Vec3<S>,
) -> (SO3<S>, so3::GammaJacobians<S>, so3::GammaJacobians<S>) {
    (
        SO3::exp(phi),
        so3::gamma_apply_jacobians::<1, S>(phi, v),
        so3::gamma_apply_jacobians::<2, S>(phi, v),
    )
}

/// `SE3::inv_act` with its right Jacobians behind one call, for `geodesic_of`'s reason: the
/// shape a reprojection residual asks for, where `0103` claims the value's sandwich is evaluated
/// once for both.
#[inline(never)]
fn inv_act_pair<S: Real>(x: &SE3<S>, p: Point3<S>) -> (Point3<S>, Matrix<S, 3, 6>, Mat3<S>) {
    let (j, dp) = x.inv_act_jacobians::<Right>(p);
    (x.inv_act(p), j, dp)
}

/// [`inv_act_pair`]'s twin, the composition `0103` replaces: `X⁻¹ p`, and
/// `reference::se3_inv_act_jacobian`, `act_jacobians(X⁻¹, p) · inverse_jacobian(X)` dense.
#[inline(never)]
fn inv_act_composed<S: Real>(x: &SE3<S>, p: Point3<S>) -> (Point3<S>, [S; 18], Mat3<S>) {
    let xi = x.inverse();
    let mut j = [S::zero(); 18];
    reference::se3_inv_act_jacobian::<S, Right>(
        x,
        p,
        &mut helicoid_linalg::StridedMut::col_major(&mut j, 3, 6),
    );
    (xi * p, j, xi.act_jacobians::<Right>(p).1)
}

/// `S2Chart`'s methods behind calls, for `geodesic_of`'s reason.
#[inline(never)]
fn s2_at<S: Real>(n: &S2<S>) -> S2Chart<S> {
    S2Chart::at(n)
}

#[inline(never)]
fn s2_retract<S: Real>(c: &S2Chart<S>, d: &RnTangent<S, 2>) -> S2<S> {
    c.retract(d)
}

#[inline(never)]
fn s2_retract_jacobian<S: Real>(c: &S2Chart<S>, d: &RnTangent<S, 2>) -> Mat2<S> {
    c.retract_jacobian(d)
}

#[inline(never)]
fn s2_local<S: Real>(c: &S2Chart<S>, m: &S2<S>) -> RnTangent<S, 2> {
    c.local(m)
}

#[inline(never)]
fn s2_local_with_jacobian<S: Real>(c: &S2Chart<S>, m: &S2<S>) -> (RnTangent<S, 2>, Mat2<S>) {
    c.local_with_jacobian(m)
}

#[inline(never)]
fn s2_local_twin<S: Real>(c: &S2Chart<S>, m: &S2<S>) -> RnTangent<S, 2> {
    reference::s2_local(c, m)
}

/// How many candidates a gate tests against one law: a frame's association hypotheses for one
/// track.
const CANDIDATES: usize = 16;

/// `χ²` gating of [`CANDIDATES`] points against one right Gaussian, the factor taken once.
#[inline(never)]
fn gate_of<S: Real, const N: usize, const D: usize>(
    g: &Gaussian<S, SEn3<S, N>, Right, D>,
    xs: &[SEn3<S, N>; CANDIDATES],
) -> ([S; CANDIDATES], S::Mask) {
    let (w, ok) = g.whitener();
    (xs.map(|x| w.mahalanobis_sq(&x)), ok)
}

/// How many points `act_many` moves per call: one patch of a frame's worth of landmarks.
const POINTS: usize = 64;

/// A bench fixture at the precision: the `f64` value, rounded. Not [`Real::lit`], whose argument is
/// stated to be exactly representable and whose `f32` impl checks it.
trait Fixture: Real {
    fn of(x: f64) -> Self;
}

impl Fixture for f64 {
    fn of(x: f64) -> Self {
        x
    }
}

impl Fixture for f32 {
    fn of(x: f64) -> Self {
        x as f32
    }
}

/// `φ` with `‖φ‖ = θ` along `(1, 2, 2)/3`, and a second direction for the two-element rows.
fn phi<S: Fixture>(theta: f64, other: bool) -> Vec3<S> {
    let t = theta / 3.0;
    let v = match other {
        false => [t, 2.0 * t, 2.0 * t],
        true => [-2.0 * t, t, 2.0 * t],
    };
    Vector(v.map(S::of))
}

/// `[ρ₁; …; ρ_N]`, fixed: a row differs from its neighbour in `θ` alone.
fn rho<S: Fixture, const N: usize>(other: bool) -> [Vec3<S>; N] {
    let base: [[f64; 3]; 3] = match other {
        false => [[0.5, -2.0, 0.25], [-1.0, 4.0, 0.125], [3.0, 0.75, -0.5]],
        true => [[-1.5, 0.25, 2.0], [0.5, -3.0, 1.25], [-0.25, 1.0, 4.0]],
    };
    core::array::from_fn(|i| Vector(base[i].map(S::of)))
}

/// The points `act_many` moves, spread over three decades so no row is a special case.
fn points<S: Fixture>() -> [Point3<S>; POINTS] {
    core::array::from_fn(|i| {
        let k = i as f64;
        Point([1.0 + k, 0.5 - 0.25 * k, -2.0 + 0.125 * k].map(S::of))
    })
}

/// SO(3)'s rows at one stratum.
fn so3<S: Fixture>(g: &mut BenchmarkGroup<'_, WallTime>, name: &str, theta: f64) {
    let (ta, tb) = (
        SO3Tangent {
            phi: phi::<S>(theta, false),
        },
        SO3Tangent {
            phi: phi::<S>(theta, true),
        },
    );
    let (x, y) = (SO3::<S>::exp(&ta), SO3::<S>::exp(&tb));
    // `x ⊖ base = Log(base⁻¹ x)`, so this `base` makes the `⊖` row's tangent `ta` and its stratum
    // the label's; `y` is a second element about another axis, which is what the other rows want.
    let base = x * SO3::<S>::exp(&SO3Tangent { phi: -ta.phi });
    let (ja, jb) = (SO3::<S>::jr(&ta), y.adjoint());
    let v = phi::<S>(1.0, true);
    let t = S::of(1.0 / 3.0);
    let pts = points::<S>();
    g.bench_function(format!("so3/exp/{name}"), |b| {
        b.iter(|| SO3::<S>::exp(black_box(&ta)));
    });
    g.bench_function(format!("so3/log/{name}"), |b| {
        b.iter(|| black_box(&x).log());
    });
    // `Log` of a rotation just composed, as a consumer takes it: the row the one above cannot see
    // when `log` stops inlining and reads its argument back across two fresh stores. `e` is the
    // identity, so the product is `x` to the bit and the stratum the label's.
    let e = SO3::<S>::exp(&SO3Tangent {
        phi: phi::<S>(0.0, false),
    });
    g.bench_function(format!("so3/compose_log/{name}"), |b| {
        b.iter(|| (*black_box(&x) * *black_box(&e)).log());
    });
    // The stratum picks the pivot: the trace below `π/2`, an axis near `π`.
    let m = x.to_matrix();
    g.bench_function(format!("so3/from_matrix/{name}"), |b| {
        b.iter(|| SO3::<S>::from_matrix(black_box(&m)));
    });
    g.bench_function(format!("so3/compose/{name}"), |b| {
        b.iter(|| *black_box(&x) * *black_box(&y));
    });
    g.bench_function(format!("so3/act/{name}"), |b| {
        b.iter(|| black_box(&x).act(black_box(v)));
    });
    g.bench_function(format!("so3/act_many/{name}"), |b| {
        b.iter_batched_ref(
            || pts.map(|p| Vector(p.0)),
            |p| black_box(&x).act_many(p),
            BatchSize::SmallInput,
        );
    });
    g.bench_function(format!("so3/jr/{name}"), |b| {
        b.iter(|| SO3::<S>::jr(black_box(&ta)));
    });
    g.bench_function(format!("so3/jr_inv/{name}"), |b| {
        b.iter(|| SO3::<S>::jr_inv(black_box(&ta)));
    });
    g.bench_function(format!("so3/adjoint/{name}"), |b| {
        b.iter(|| black_box(&x).adjoint());
    });
    g.bench_function(format!("so3/jac_mul/{name}"), |b| {
        b.iter(|| Jac::<S, SO3Tangent<S>>::mul(black_box(&ja), black_box(&jb)));
    });
    g.bench_function(format!("so3/rminus_jacobians/{name}"), |b| {
        b.iter(|| black_box(&x).rminus_jacobians(black_box(&base)));
    });
    // `generic` is on `b`'s and `d`'s series arms, `near-pi` on their exact arm (`θ² > 9.65`).
    g.bench_function(format!("so3/gamma2/{name}"), |b| {
        b.iter(|| gamma2_of(black_box(&ta)));
    });
    g.bench_function(format!("so3/gamma_apply_jacobians_1/{name}"), |b| {
        b.iter(|| gamma_apply_jacobians_of::<1, S>(black_box(&ta), black_box(v)));
    });
    g.bench_function(format!("so3/gamma_apply_jacobians_2/{name}"), |b| {
        b.iter(|| gamma_apply_jacobians_of::<2, S>(black_box(&ta), black_box(v)));
    });
    // The fused rows and, beside each, the separate calls it replaces (`0119`).
    g.bench_function(format!("so3/exp_gamma_apply/{name}"), |b| {
        b.iter(|| exp_gamma_apply_of(black_box(&ta), black_box(v)));
    });
    g.bench_function(format!("so3/exp_gamma_apply_separate/{name}"), |b| {
        b.iter(|| exp_gamma_apply_separate(black_box(&ta), black_box(v)));
    });
    g.bench_function(format!("so3/exp_gamma_apply_jacobians/{name}"), |b| {
        b.iter(|| exp_gamma_apply_jacobians_of(black_box(&ta), black_box(v)));
    });
    g.bench_function(
        format!("so3/exp_gamma_apply_jacobians_separate/{name}"),
        |b| {
            b.iter(|| exp_gamma_apply_jacobians_separate(black_box(&ta), black_box(v)));
        },
    );
    // `base` to `x`, so the relative motion is `ta` and `θ(d)` is the label's, not the angle
    // between two same-`θ` elements about different axes. `t` is non-dyadic for `laws`'s reason:
    // `0.25` would remove a rounding the shipped path has.
    g.bench_function(format!("so3/geodesic/{name}"), |b| {
        b.iter(|| geodesic_of::<S, SO3<S>>(black_box(&base), black_box(&x), black_box(t)));
    });
}

/// SE_N(3)'s rows at one stratum; `act` and `act_many` are `N = 1`'s alone (`PHASE3.md` §5).
fn sen3<S: Fixture, const N: usize>(
    g: &mut BenchmarkGroup<'_, WallTime>,
    tag: &str,
    name: &str,
    theta: f64,
) {
    let (ta, tb) = (
        SEn3Tangent {
            phi: phi::<S>(theta, false),
            rho: rho::<S, N>(false),
        },
        SEn3Tangent {
            phi: phi::<S>(theta, true),
            rho: rho::<S, N>(true),
        },
    );
    let (x, y) = (
        <helicoid::SEn3<S, N> as LieGroup<S>>::exp(&ta),
        <helicoid::SEn3<S, N> as LieGroup<S>>::exp(&tb),
    );
    // As in `so3`: the `⊖` row's tangent is `ta` itself, not `Log(y⁻¹ x)` of two same-`θ`
    // elements about different axes, which lands on another stratum.
    let base = x * <helicoid::SEn3<S, N> as LieGroup<S>>::exp(&ta.neg());
    let (ja, jb) = (<helicoid::SEn3<S, N> as LieGroup<S>>::jr(&ta), x.adjoint());
    let t = S::of(1.0 / 3.0);
    g.bench_function(format!("{tag}/exp/{name}"), |b| {
        b.iter(|| <helicoid::SEn3<S, N> as LieGroup<S>>::exp(black_box(&ta)));
    });
    g.bench_function(format!("{tag}/log/{name}"), |b| {
        b.iter(|| black_box(&x).log());
    });
    g.bench_function(format!("{tag}/compose/{name}"), |b| {
        b.iter(|| *black_box(&x) * *black_box(&y));
    });
    g.bench_function(format!("{tag}/jr/{name}"), |b| {
        b.iter(|| <helicoid::SEn3<S, N> as LieGroup<S>>::jr(black_box(&ta)));
    });
    g.bench_function(format!("{tag}/jr_inv/{name}"), |b| {
        b.iter(|| <helicoid::SEn3<S, N> as LieGroup<S>>::jr_inv(black_box(&ta)));
    });
    g.bench_function(format!("{tag}/adjoint/{name}"), |b| {
        b.iter(|| black_box(&x).adjoint());
    });
    g.bench_function(format!("{tag}/jac_mul/{name}"), |b| {
        b.iter(|| Jac::<S, SEn3Tangent<S, N>>::mul(black_box(&ja), black_box(&jb)));
    });
    g.bench_function(format!("{tag}/rminus_jacobians/{name}"), |b| {
        b.iter(|| black_box(&x).rminus_jacobians(black_box(&base)));
    });
    // `base` to `x`, as in `so3`: the relative motion is `ta`, so the row's `θ(d)` is its label's.
    // SE(3)'s row is `0054`'s screw twin; SE₂(3)'s is still the provided body.
    g.bench_function(format!("{tag}/geodesic/{name}"), |b| {
        b.iter(|| {
            geodesic_of::<S, helicoid::SEn3<S, N>>(black_box(&base), black_box(&x), black_box(t))
        });
    });
}

/// SE(3)'s action, which SE₂(3) does not have.
fn se3_action<S: Fixture>(g: &mut BenchmarkGroup<'_, WallTime>, name: &str, theta: f64) {
    let tau = SEn3Tangent {
        phi: phi::<S>(theta, false),
        rho: rho::<S, 1>(false),
    };
    let x = SE3::<S>::exp(&tau);
    let p = Point(phi::<S>(1.0, true).0);
    let pts = points::<S>();
    g.bench_function(format!("se3/act/{name}"), |b| {
        b.iter(|| *black_box(&x) * black_box(p));
    });
    g.bench_function(format!("se3/act_many/{name}"), |b| {
        b.iter_batched_ref(|| pts, |q| black_box(&x).act_many(q), BatchSize::SmallInput);
    });
    g.bench_function(format!("se3/inv_act/{name}"), |b| {
        b.iter(|| black_box(&x).inv_act(black_box(p)));
    });
    g.bench_function(format!("se3/inv_act_jacobians/right/{name}"), |b| {
        b.iter(|| black_box(&x).inv_act_jacobians::<Right>(black_box(p)));
    });
    g.bench_function(format!("se3/inv_act_jacobians/left/{name}"), |b| {
        b.iter(|| black_box(&x).inv_act_jacobians::<Left>(black_box(p)));
    });
    g.bench_function(format!("se3/inv_act_pair/{name}"), |b| {
        b.iter(|| inv_act_pair(black_box(&x), black_box(p)));
    });
    g.bench_function(format!("se3/inv_act_composed/{name}"), |b| {
        b.iter(|| inv_act_composed(black_box(&x), black_box(p)));
    });
}

/// SE(3)'s geodesic at `θ = 1e-3`, the relative motion of `tf_tree`'s `lookup/depth3/sclerp`
/// fixture (`0054`): both of the twin's coefficients on their short arms, which no §9 stratum
/// reaches -- `near-identity` is four decades lower and `generic` on the exact arms.
fn se3_consecutive<S: Fixture>(g: &mut BenchmarkGroup<'_, WallTime>) {
    let ta = SEn3Tangent {
        phi: phi::<S>(1e-3, false),
        rho: rho::<S, 1>(false),
    };
    let x = SE3::<S>::exp(&SEn3Tangent {
        phi: phi::<S>(1.0, true),
        rho: rho::<S, 1>(true),
    });
    let base = x * SE3::<S>::exp(&ta.neg());
    let t = S::of(1.0 / 3.0);
    g.bench_function("se3/geodesic/consecutive-1e-3", |b| {
        b.iter(|| geodesic_of::<S, SE3<S>>(black_box(&base), black_box(&x), black_box(t)));
    });
}

/// S²'s chart (`0063`, `0067`) at a generic base off the equator, the step `θ` of the stratum, and
/// `m` its retract, so `local`'s angle is `θ` too: `near-pi` is the near-antipode case.
fn s2<S: Fixture>(g: &mut BenchmarkGroup<'_, WallTime>, name: &str, theta: f64) {
    let n = S2::from_vec_normalized(Vector([0.48, -0.6, 0.64].map(S::of)));
    let chart = S2Chart::at(&n);
    let (c, s) = (0.6_f64, 0.8_f64);
    let d = RnTangent {
        rho: Vector([theta * c, theta * s].map(S::of)),
    };
    let m = chart.retract(&d);
    g.bench_function(format!("s2/at/{name}"), |b| {
        b.iter(|| s2_at(black_box(&n)));
    });
    g.bench_function(format!("s2/retract/{name}"), |b| {
        b.iter(|| s2_retract(black_box(&chart), black_box(&d)));
    });
    g.bench_function(format!("s2/retract_jacobian/{name}"), |b| {
        b.iter(|| s2_retract_jacobian(black_box(&chart), black_box(&d)));
    });
    g.bench_function(format!("s2/local/{name}"), |b| {
        b.iter(|| s2_local(black_box(&chart), black_box(&m)));
    });
    g.bench_function(format!("s2/local_with_jacobian/{name}"), |b| {
        b.iter(|| s2_local_with_jacobian(black_box(&chart), black_box(&m)));
    });
    g.bench_function(format!("s2/local_twin/{name}"), |b| {
        b.iter(|| s2_local_twin(black_box(&chart), black_box(&m)));
    });
}

/// `Sim3`'s methods behind calls, for `geodesic_of`'s reason.
#[inline(never)]
fn sim3_exp<S: Real>(t: &Sim3Tangent<S>) -> Sim3<S> {
    Sim3::exp(t)
}

#[inline(never)]
fn sim3_log<S: Real>(x: &Sim3<S>) -> Sim3Tangent<S> {
    x.log()
}

#[inline(never)]
fn sim3_jr<S: Real>(t: &Sim3Tangent<S>) -> Sim3Jac<S> {
    Sim3::jr(t)
}

#[inline(never)]
fn sim3_jr_inv<S: Real>(t: &Sim3Tangent<S>) -> Sim3Jac<S> {
    Sim3::jr_inv(t)
}

#[inline(never)]
fn sim3_jac_mul<S: Real>(a: &Sim3Jac<S>, b: &Sim3Jac<S>) -> Sim3Jac<S> {
    Jac::<S, Sim3Tangent<S>>::mul(a, b)
}

/// The dense `7 x 7` product `0005` specified, for the structure's measured cost against it.
#[inline(never)]
fn dense7_mul<S: Real>(a: &Matrix<S, 7, 7>, b: &Matrix<S, 7, 7>) -> Matrix<S, 7, 7> {
    *a * *b
}

#[inline(never)]
fn sim3_rminus_jacobians<S: Real>(x: &Sim3<S>, b: &Sim3<S>) -> (Sim3Jac<S>, Sim3Jac<S>) {
    x.rminus_jacobians(b)
}

#[inline(never)]
fn sim3_rplus_jacobians<S: Real>(x: &Sim3<S>, t: &Sim3Tangent<S>) -> (Sim3Jac<S>, Sim3Jac<S>) {
    x.rplus_jacobians(t)
}

/// Sim(3) at the stratum's `θ`, `σ = 0.5` (the closed arm off the joint limit, the series near it).
fn sim3<S: Fixture>(g: &mut BenchmarkGroup<'_, WallTime>, name: &str, theta: f64) {
    let ta = Sim3Tangent {
        phi: phi::<S>(theta, false),
        rho: rho::<S, 1>(false)[0],
        sigma: S::of(0.5),
    };
    let tb = Sim3Tangent {
        phi: phi::<S>(1.0, true),
        rho: rho::<S, 1>(true)[0],
        sigma: S::of(-0.3),
    };
    let (x, base) = (Sim3::exp(&ta), Sim3::exp(&tb));
    let (ja, jb) = (Sim3::jr(&ta), Sim3::exp(&tb).adjoint());
    let dense = |j: &Sim3Jac<S>| {
        let mut m = [S::zero(); 49];
        Jac::<S, Sim3Tangent<S>>::write_dense(
            j,
            &mut helicoid_linalg::StridedMut::col_major(&mut m, 7, 7),
        );
        Matrix::<S, 7, 7>::from_cols(core::array::from_fn(|c| {
            Vector(core::array::from_fn(|r| m[7 * c + r]))
        }))
    };
    let (da, db) = (dense(&ja), dense(&jb));
    g.bench_function(format!("sim3/exp/{name}"), |b| {
        b.iter(|| sim3_exp(black_box(&ta)))
    });
    g.bench_function(format!("sim3/log/{name}"), |b| {
        b.iter(|| sim3_log(black_box(&x)))
    });
    g.bench_function(format!("sim3/jr/{name}"), |b| {
        b.iter(|| sim3_jr(black_box(&ta)))
    });
    g.bench_function(format!("sim3/jr_inv/{name}"), |b| {
        b.iter(|| sim3_jr_inv(black_box(&ta)))
    });
    g.bench_function(format!("sim3/jac_mul/{name}"), |b| {
        b.iter(|| sim3_jac_mul(black_box(&ja), black_box(&jb)))
    });
    g.bench_function(format!("sim3/dense7_mul/{name}"), |b| {
        b.iter(|| dense7_mul(black_box(&da), black_box(&db)))
    });
    g.bench_function(format!("sim3/rminus_jacobians/{name}"), |b| {
        b.iter(|| sim3_rminus_jacobians(black_box(&x), black_box(&base)))
    });
    g.bench_function(format!("sim3/rplus_jacobians/{name}"), |b| {
        b.iter(|| sim3_rplus_jacobians(black_box(&base), black_box(&ta)))
    });
}

/// `Gaussian`'s rows on SE_N(3) (`0065`, `0066`): a fixed mean at `θ = 1` and a fixed `Σ`, since
/// neither the side change nor the factorization branches on either.
fn gaussian<S: Fixture, const N: usize, const D: usize>(
    g: &mut BenchmarkGroup<'_, WallTime>,
    tag: &str,
) {
    let ta = SEn3Tangent {
        phi: phi::<S>(1.0, false),
        rho: rho::<S, N>(false),
    };
    let mean = <SEn3<S, N> as LieGroup<S>>::exp(&ta);
    // `A Aᵀ + I` with `A`'s entries in `[-0.2, 0.2]`: well-conditioned, no structural zero.
    let a: [[f64; D]; D] = core::array::from_fn(|r| {
        core::array::from_fn(|c| ((r * 7 + c * 3) % 5) as f64 * 0.1 - 0.2)
    });
    let cov = Matrix::from_cols(core::array::from_fn(|c| {
        Vector(core::array::from_fn(|r| {
            let dot: f64 = (0..D).map(|k| a[r][k] * a[c][k]).sum();
            S::of(dot + if r == c { 1.0 } else { 0.0 })
        }))
    }));
    let right = Gaussian::<S, SEn3<S, N>, Right, D>::new(mean, cov);
    let left = right.to_left();
    let j = <SEn3<S, N> as LieGroup<S>>::jr(&ta);
    let xs: [SEn3<S, N>; CANDIDATES] = core::array::from_fn(|i| {
        let s = 0.01 * (i as f64 + 1.0);
        mean.rplus(&SEn3Tangent {
            phi: phi::<S>(s, i % 2 == 0),
            rho: rho::<S, N>(i % 2 == 1).map(|r| r.scale(S::of(s))),
        })
    });
    g.bench_function(format!("{tag}/gaussian_to_left"), |b| {
        b.iter(|| black_box(&right).to_left());
    });
    g.bench_function(format!("{tag}/gaussian_to_right"), |b| {
        b.iter(|| black_box(&left).to_right());
    });
    g.bench_function(format!("{tag}/gaussian_propagate"), |b| {
        b.iter(|| black_box(&right).propagate(black_box(&j), mean));
    });
    g.bench_function(format!("{tag}/gaussian_mahalanobis_sq"), |b| {
        b.iter(|| black_box(&right).mahalanobis_sq(black_box(&xs[3])));
    });
    g.bench_function(format!("{tag}/gaussian_gate_{CANDIDATES}"), |b| {
        b.iter(|| gate_of(black_box(&right), black_box(&xs)));
    });
}

/// A joint law's operations on SE(3) (`0124`): `between` and `compose` of a `12 x 12` joint, a
/// fixed pair of means at `θ = 1` and a fixed `Σ` with a cross block, since neither kernel branches
/// on either. The left rows read the same matrix as a left law.
fn gaussian_joint<S: Fixture>(g: &mut BenchmarkGroup<'_, WallTime>) {
    let ta = SEn3Tangent {
        phi: phi::<S>(1.0, false),
        rho: rho::<S, 1>(false),
    };
    let a = <SE3<S> as LieGroup<S>>::exp(&ta);
    let b = a * <SE3<S> as LieGroup<S>>::exp(&ta.scale(S::of(0.1)));
    // `A Aᵀ + I` with `A`'s entries in `[-0.2, 0.2]`, as `gaussian`'s.
    let m: [[f64; 12]; 12] = core::array::from_fn(|r| {
        core::array::from_fn(|c| ((r * 7 + c * 3) % 5) as f64 * 0.1 - 0.2)
    });
    let cov = Matrix::from_cols(core::array::from_fn(|c| {
        Vector(core::array::from_fn(|r| {
            let dot: f64 = (0..12).map(|k| m[r][k] * m[c][k]).sum();
            S::of(dot + if r == c { 1.0 } else { 0.0 })
        }))
    }));
    let mean = Product::from_parts(a, b);
    let right = Gaussian::<S, Product<SE3<S>, SE3<S>>, Right, 12>::new(mean, cov);
    let left = Gaussian::<S, Product<SE3<S>, SE3<S>>, Left, 12>::new(mean, cov);
    g.bench_function("gaussian/between_se3/right", |b| {
        b.iter(|| black_box(&right).between::<6>());
    });
    g.bench_function("gaussian/between_se3/left", |b| {
        b.iter(|| black_box(&left).between::<6>());
    });
    g.bench_function("gaussian/compose_se3/right", |b| {
        b.iter(|| black_box(&right).compose::<6>());
    });
    g.bench_function("gaussian/compose_se3/left", |b| {
        b.iter(|| black_box(&left).compose::<6>());
    });
}

/// `SO3::from_matrix` over 64 rotations whose angles and axes come from a fixed LCG, so the pivot
/// (`tr R` or one of the three diagonals) changes unpredictably from call to call: the per-stratum
/// rows feed one matrix and never pay a mispredicted pivot (`0079`).
fn so3_from_matrix_mixed<S: Fixture>(g: &mut BenchmarkGroup<'_, WallTime>) {
    let mut state = 0x2545_F491_4F6C_DD1D_u64;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1_u64 << 53) as f64
    };
    let ms: Vec<Mat3<S>> = (0..64)
        .map(|_| {
            let (theta, a, b) = (core::f64::consts::PI * next(), next() - 0.5, next() - 0.5);
            let v = [a, b, next() - 0.5];
            let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            let phi = Vector(v.map(|x| S::of(theta * x / n)));
            SO3::<S>::exp(&SO3Tangent { phi }).to_matrix()
        })
        .collect();
    g.bench_function("so3/from_matrix/mixed-64", |b| {
        b.iter(|| {
            for m in black_box(&ms) {
                black_box(SO3::<S>::from_matrix(m));
            }
        });
    });
}

/// `so3::chordal_mean` behind a call, for `geodesic_of`'s reason.
#[inline(never)]
fn chordal_mean_of<S: Real>(samples: &[(SO3<S>, S)]) -> (SO3<S>, Vec3<S>) {
    so3::chordal_mean(samples.iter().copied())
}

/// `so3::chordal_mean` of 64 unit-weight rotations within 0.1 rad of one (`0122`): a calibration
/// consumer's per-frame estimates of one relative rotation, from the same LCG as
/// `so3_from_matrix_mixed`.
fn so3_chordal_mean_64<S: Fixture>(g: &mut BenchmarkGroup<'_, WallTime>) {
    let mut state = 0x2545_F491_4F6C_DD1D_u64;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1_u64 << 53) as f64 - 0.5
    };
    let centre = SO3::<S>::exp(&SO3Tangent {
        phi: phi::<S>(1.0, false),
    });
    let samples: Vec<(SO3<S>, S)> = (0..64)
        .map(|_| {
            let phi = Vector([next(), next(), next()].map(|x| S::of(0.1 * x)));
            (centre * SO3::<S>::exp(&SO3Tangent { phi }), S::one())
        })
        .collect();
    g.bench_function("so3/chordal_mean_64", |b| {
        b.iter(|| chordal_mean_of(black_box(&samples)));
    });
}

/// `SO3::from_x_axis_z_hint` behind a call, for `geodesic_of`'s reason (`0123`).
#[inline(never)]
fn from_x_axis_z_hint_of<S: Real>(x: Vec3<S>, z: Vec3<S>) -> (SO3<S>, S, S::Mask) {
    SO3::from_x_axis_z_hint(x, z)
}

/// `SO3::from_x_axis_z_hint_jacobians::<Sd>` behind a call, for `geodesic_of`'s reason (`0123`).
#[inline(never)]
fn from_x_axis_z_hint_jacobians_of<S: Real, Sd: Side>(
    x: Vec3<S>,
    z: Vec3<S>,
) -> (SO3<S>, Mat3<S>, Mat3<S>, S, S::Mask) {
    SO3::from_x_axis_z_hint_jacobians::<Sd>(x, z)
}

/// The frame from an axis and a hint (`0123`) at one generic pair, `ψ ≈ 1.3`: the valid arm, which
/// takes no data-dependent branch, so one fixture is the row.
fn so3_frame<S: Fixture>(g: &mut BenchmarkGroup<'_, WallTime>) {
    let (x, z) = (
        Vector([0.3, -1.2, 0.5].map(S::of)),
        Vector([0.1, 0.4, 2.0].map(S::of)),
    );
    g.bench_function("so3/from_x_axis_z_hint", |b| {
        b.iter(|| from_x_axis_z_hint_of(black_box(x), black_box(z)));
    });
    g.bench_function("so3/from_x_axis_z_hint_jacobians/right", |b| {
        b.iter(|| from_x_axis_z_hint_jacobians_of::<S, Right>(black_box(x), black_box(z)));
    });
    g.bench_function("so3/from_x_axis_z_hint_jacobians/left", |b| {
        b.iter(|| from_x_axis_z_hint_jacobians_of::<S, Left>(black_box(x), black_box(z)));
    });
}

fn groups(c: &mut Criterion) {
    let mut g = c.benchmark_group("groups/f64");
    for &(name, theta) in THETA {
        so3::<f64>(&mut g, name, theta);
        sen3::<f64, 1>(&mut g, "se3", name, theta);
        se3_action::<f64>(&mut g, name, theta);
        sen3::<f64, 2>(&mut g, "se23", name, theta);
        s2::<f64>(&mut g, name, theta);
        sim3::<f64>(&mut g, name, theta);
    }
    se3_consecutive::<f64>(&mut g);
    so3_from_matrix_mixed::<f64>(&mut g);
    so3_chordal_mean_64::<f64>(&mut g);
    so3_frame::<f64>(&mut g);
    gaussian::<f64, 1, 6>(&mut g, "se3");
    gaussian::<f64, 2, 9>(&mut g, "se23");
    gaussian_joint::<f64>(&mut g);
    g.finish();

    let mut g = c.benchmark_group("groups/f32");
    for &(name, theta) in THETA {
        so3::<f32>(&mut g, name, theta);
        sen3::<f32, 1>(&mut g, "se3", name, theta);
        se3_action::<f32>(&mut g, name, theta);
        sen3::<f32, 2>(&mut g, "se23", name, theta);
        s2::<f32>(&mut g, name, theta);
        sim3::<f32>(&mut g, name, theta);
    }
    se3_consecutive::<f32>(&mut g);
    so3_from_matrix_mixed::<f32>(&mut g);
    so3_chordal_mean_64::<f32>(&mut g);
    so3_frame::<f32>(&mut g);
    gaussian::<f32, 1, 6>(&mut g, "se3");
    gaussian::<f32, 2, 9>(&mut g, "se23");
    gaussian_joint::<f32>(&mut g);
    g.finish();
}

// The time budget of `benches/coeffs.rs`, for its reasons: 100 samples, about 2 s per benchmark.
criterion_group! {
    name = benches;
    config = Criterion::default()
        .warm_up_time(Duration::from_millis(500))
        .measurement_time(Duration::from_millis(1500))
        .sample_size(100);
    targets = groups
}
criterion_main!(benches);
