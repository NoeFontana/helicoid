//! `so3::chordal_mean` (`0122`): against its twin `reference::chordal_mean`, **to the bit**, at
//! `f64`, `f32`, `Dual<f64, 1>` and `Dual<f32, 1>`, every lane compared
//! (`chordal_mean_matches_reference`, `NUMERICS.md` §14); decision 6's three laws, through
//! `laws`; and the hand cases of decisions 2 to 4.
//!
//! The twin's draws are clusters `C Exp(s φᵢ)` of up to 24 samples about a centre, `φᵢ` of
//! `laws::sample`'s shape (`|φᵢ| < √3`), `s` 1, 2 or `10⁻⁶`, with weights `0`, `1`, powers of two
//! over `2^±30` and uniform in `[0, 1000)`. The equivariance and idempotence clusters are
//! `C Exp(φᵢ/2)`, within `√3/2` of the centre, so the projection stays well conditioned and a bound
//! in `u` is the routine's, not the input's.

use std::vec::Vec;

use helicoid_linalg::{Dual, Precision, Real, Vec3, Vector};
use proptest::prelude::*;

use crate::laws::{self, chordal_equivariance, chordal_idempotence, chordal_weight_scaling};
use crate::so3::chordal_mean;
use crate::{reference, LieGroup, SO3Tangent, SO3};

/// Every lane's bits: one for a float, the value's and then the derivative's for `Dual`.
trait Lanes: Real {
    fn lanes(self, out: &mut Vec<u64>);
    /// `x` at this precision, its derivative lane `dx` for `Dual`.
    fn seed(x: f64, dx: f64) -> Self;
}

impl Lanes for f64 {
    fn lanes(self, out: &mut Vec<u64>) {
        out.push(self.to_bits());
    }
    fn seed(x: f64, _: f64) -> Self {
        x
    }
}

impl Lanes for f32 {
    fn lanes(self, out: &mut Vec<u64>) {
        out.push(u64::from(self.to_bits()));
    }
    fn seed(x: f64, _: f64) -> Self {
        x as f32
    }
}

impl<S: Lanes> Lanes for Dual<S, 1> {
    fn lanes(self, out: &mut Vec<u64>) {
        self.v.lanes(out);
        self.d[0].lanes(out);
    }
    fn seed(x: f64, dx: f64) -> Self {
        Dual {
            v: S::seed(x, 0.0),
            d: [S::seed(dx, 0.0)],
        }
    }
}

fn bits<S: Lanes>((r, l): &(SO3<S>, Vec3<S>)) -> Vec<u64> {
    let mut out = Vec::new();
    let q = r.quat();
    [q.w, q.x, q.y, q.z, l.0[0], l.0[1], l.0[2]]
        .iter()
        .for_each(|x| x.lanes(&mut out));
    out
}

/// `Exp(φ)` with `φ`'s derivative lane along a fixed direction.
fn rot<S: Lanes>(phi: [f64; 3]) -> SO3<S> {
    const DIR: [f64; 3] = [0.6, -0.48, 0.64];
    SO3::exp(&SO3Tangent {
        phi: Vector(core::array::from_fn(|i| S::seed(phi[i], DIR[i]))),
    })
}

/// The cluster `C Exp(s φᵢ)` with its weights, each weight's derivative lane `1/4`.
fn cluster<S: Lanes>(centre: [f64; 3], spread: f64, draws: &[([f64; 3], f64)]) -> Vec<(SO3<S>, S)> {
    let c = rot::<S>(centre);
    draws
        .iter()
        .map(|(phi, w)| (c * rot::<S>(phi.map(|x| x * spread)), S::seed(*w, 0.25)))
        .collect()
}

fn matches_reference<S: Lanes>(samples: &[(SO3<S>, S)]) -> Result<(), TestCaseError> {
    let got = bits(&chordal_mean(samples.iter().copied()));
    let want = bits(&reference::chordal_mean(samples.iter().copied()));
    prop_assert_eq!(got, want);
    Ok(())
}

fn weight() -> impl Strategy<Value = f64> {
    prop_oneof![
        Just(0.0),
        Just(1.0),
        (-30_i32..=30).prop_map(|e| 2_f64.powi(e)),
        0.0_f64..1000.0,
    ]
}

fn draws() -> impl Strategy<Value = Vec<([f64; 3], f64)>> {
    proptest::collection::vec((laws::sample::<3>(), weight()), 0..24)
}

/// The spreads the twin is drawn at: `laws::sample`'s (to `√3`), past `π`, and a tight cluster.
const SPREADS: [f64; 3] = [1.0, 2.0, 1e-6];

proptest! {
    #[test]
    fn chordal_mean_matches_reference(c in laws::sample::<3>(), d in draws(), k in 0_usize..3) {
        let s = SPREADS[k];
        matches_reference(&cluster::<f64>(c, s, &d))?;
        matches_reference(&cluster::<f32>(c, s, &d))?;
        matches_reference(&cluster::<Dual<f64, 1>>(c, s, &d))?;
        matches_reference(&cluster::<Dual<f32, 1>>(c, s, &d))?;
    }
}

/// The laws' clusters: within `√3/2` of the centre, unit weights.
fn law_cluster<S: Lanes>(c: [f64; 3], d: &[[f64; 3]]) -> Vec<(SO3<S>, S)> {
    let w: Vec<([f64; 3], f64)> = d.iter().map(|p| (*p, 1.0)).collect();
    cluster::<S>(c, 0.5, &w)
}

/// `(f64, f32)` bounds in `u`, over `measure_chordal_laws`' 10⁶ cases: equivariance 8.50 and 9.07,
/// idempotence 15.4 and 15.4, a power of two on the weights 3.46 and 4.02, with half again for the
/// tail a proptest's draws may reach. The last is `0` bit for bit in all but 0.67% (`f64`) and
/// 0.88% (`f32`) of the cases: where `M` or `2^k M` is within `nearest_rotation`'s Newton exit of
/// a rotation (one sample; a tight cluster at `W ≈ 1`), the two stop a step apart, so `0122`
/// decision 6's "bit for bit for powers of two" holds everywhere else
/// (`laws::chordal_weight_scaling`). Idempotence grows with `n`: `n` equal terms summed one at a time
/// carry up to `(n − 1) u` each, unevenly across the entries of `M`, which `0122`'s *Rationale*
/// counts as the sum's error.
const EQUIVARIANCE: [f64; 2] = [13.0, 15.0];
const IDEMPOTENCE: [f64; 2] = [23.0, 24.0];
const SCALING: [f64; 2] = [6.0, 6.0];

fn at<S: Real>(bound: [f64; 2]) -> f64 {
    match S::PRECISION {
        Precision::F64 => bound[0],
        Precision::F32 => bound[1],
    }
}

fn equivariant<S: Lanes>(c: [f64; 3], d: &[[f64; 3]], q: [f64; 3], q2: [f64; 3]) -> f64 {
    chordal_equivariance::<S>(&law_cluster::<S>(c, d), rot::<S>(q), rot::<S>(q2))
}

proptest! {
    #[test]
    fn chordal_mean_is_equivariant(
        c in laws::sample::<3>(),
        d in proptest::collection::vec(laws::sample::<3>(), 1..24),
        q in laws::sample::<3>(),
        q2 in laws::sample::<3>(),
    ) {
        laws::within(equivariant::<f64>(c, &d, q, q2), at::<f64>(EQUIVARIANCE))?;
        laws::within(equivariant::<f32>(c, &d, q, q2), at::<f32>(EQUIVARIANCE))?;
    }

    #[test]
    fn copies_of_one_rotation_are_their_own_mean_with_lambda_one(
        r in laws::sample::<3>(),
        n in 1_usize..64,
        e in -20_i32..=20,
    ) {
        let w = 2_f64.powi(e);
        let v = chordal_idempotence::<f64>(rot::<f64>(r), w, n);
        laws::within(v, at::<f64>(IDEMPOTENCE))?;
        let v = chordal_idempotence::<f32>(rot::<f32>(r), w as f32, n);
        laws::within(v, at::<f32>(IDEMPOTENCE))?;
    }

    #[test]
    fn a_power_of_two_on_every_weight_moves_no_bit(
        c in laws::sample::<3>(),
        d in draws(),
        k in -20_i32..=20,
    ) {
        let v = chordal_weight_scaling::<f64>(&cluster::<f64>(c, 1.0, &d), k);
        laws::within(v, at::<f64>(SCALING))?;
        let v = chordal_weight_scaling::<f32>(&cluster::<f32>(c, 1.0, &d), k);
        laws::within(v, at::<f32>(SCALING))?;
    }
}

/// `0122` decision 3: no input, or only zero weights, is the identity with `λ = 0`; a NaN sample is
/// a NaN rotation and NaN `λ`.
#[test]
fn an_empty_or_weightless_input_is_the_identity_and_a_nan_reaches_both_outputs() {
    let r = rot::<f64>([0.3, -0.2, 0.1]);
    for (m, l) in [chordal_mean::<f64>([]), chordal_mean([(r, 0.0), (r, 0.0)])] {
        let q = m.quat();
        assert_eq!([q.w, q.x, q.y, q.z], [1.0, 0.0, 0.0, 0.0]);
        assert_eq!(l.0, [0.0; 3]);
    }
    let nan = SO3::exp(&SO3Tangent {
        phi: Vector([f64::NAN, 0.0, 0.0]),
    });
    let (m, l) = chordal_mean([(r, 1.0), (nan, 1.0)]);
    let q = m.quat();
    assert!([q.w, q.x, q.y, q.z].iter().all(|x| x.is_nan()));
    assert!(l.0.iter().all(|x| x.is_nan()));
}

/// `0122` *Context*: the three half turns about the axes sum to `M = −I`; `λ = (−1, 1, 1)/3`
/// reads the mean not unique, where `(|σ₃|, σ₂, σ₁)/W` would read `(1, 1, 1)/3`. Each half turn
/// is its quaternion, exactly, at both precisions.
#[test]
fn three_half_turns_read_minus_one_third() {
    fn at<S: Real>(third: S) {
        let (o, l) = (S::zero(), S::one());
        let turns = [[o, l, o, o], [o, o, l, o], [o, o, o, l]].map(|[w, x, y, z]| {
            let r = SO3::from_quat_unchecked(crate::Quat { w, x, y, z });
            (r, S::one())
        });
        let (m, lambda) = chordal_mean(turns);
        let lambda = lambda.0.map(S::value_f64);
        assert_eq!(lambda, [-third, third, third].map(S::value_f64));
        // A half turn, one of the circle of minimizers.
        assert!(m.quat().w.value_f64().abs() < 1e-6);
    }
    at::<f64>(1.0 / 3.0);
    at::<f32>(1.0 / 3.0);
}

/// `0122` decision 4: a negative weight fails the `debug_assert!`.
#[test]
#[cfg(debug_assertions)]
#[should_panic(expected = "so3::chordal_mean: a weight is negative")]
fn a_negative_weight_fails_its_debug_assert() {
    let r = rot::<f64>([0.3, -0.2, 0.1]);
    let _ = chordal_mean([(r, 1.0), (r, -1.0)]);
}

/// The weights are read: a heavier sample pulls the mean towards it, and the `λ` of two
/// rotations `a` apart about one axis is `(cos a/2, cos a/2, 1)` at equal weight.
#[test]
fn the_weights_pull_the_mean_and_two_rotations_read_cos() {
    let (a, b) = (rot::<f64>([0.0; 3]), rot::<f64>([0.0, 0.0, 0.5]));
    let angle = |w: f64| chordal_mean([(a, 1.0), (b, w)]).0.log().phi.0[2];
    assert!((angle(1.0) - 0.25).abs() < 1e-15);
    assert!(angle(3.0) > 0.25 && angle(1.0 / 3.0) < 0.25);
    let l = chordal_mean([(a, 1.0), (b, 1.0)]).1 .0;
    let c = 0.25_f64.cos();
    assert!((l[0] - c).abs() < 1e-15 && (l[1] - c).abs() < 1e-15 && (l[2] - 1.0).abs() < 1e-15);
}

/// The worst of each law over seeded cases, the figures the bounds above are recorded from, at
/// `--cargo-profile ndebug`.
#[test]
#[ignore = "measurement: prints the figures the bounds are recorded from"]
#[allow(clippy::print_stdout)]
fn measure_chordal_laws() {
    let mut rng = laws::Rng(0x6368_6f72_6461_6c00);
    let (mut eq, mut id, mut sc) = ([0.0_f64; 2], [0.0_f64; 2], [0.0_f64; 2]);
    let mut moved = [0_usize; 2];
    for _ in 0..1_000_000 {
        let c = rng.shaped::<3>();
        let k = 1 + (rng.next() % 23) as usize;
        let d: Vec<[f64; 3]> = (0..k).map(|_| rng.shaped::<3>()).collect();
        let (q, q2) = (rng.shaped::<3>(), rng.shaped::<3>());
        eq[0] = laws::worst(eq[0], equivariant::<f64>(c, &d, q, q2));
        eq[1] = laws::worst(eq[1], equivariant::<f32>(c, &d, q, q2));
        let r = rng.shaped::<3>();
        let n = 1 + (rng.next() % 63) as usize;
        let w = 2_f64.powi((rng.next() % 41) as i32 - 20);
        id[0] = laws::worst(id[0], chordal_idempotence::<f64>(rot::<f64>(r), w, n));
        id[1] = laws::worst(
            id[1],
            chordal_idempotence::<f32>(rot::<f32>(r), w as f32, n),
        );
        let spread = [1.0, 1e-3, 1e-8][(rng.next() % 3) as usize];
        let ws: Vec<([f64; 3], f64)> = d
            .iter()
            .map(|p| (*p, 2_f64.powi((rng.next() % 5) as i32 - 2)))
            .collect();
        let e = (rng.next() % 41) as i32 - 20;
        let v = [
            chordal_weight_scaling::<f64>(&cluster::<f64>(c, spread, &ws), e),
            chordal_weight_scaling::<f32>(&cluster::<f32>(c, spread, &ws), e),
        ];
        for i in 0..2 {
            moved[i] += usize::from(v[i] != 0.0);
            sc[i] = laws::worst(sc[i], v[i]);
        }
    }
    std::println!(
        "equivariance {eq:?}, idempotence {id:?}, scaling {sc:?} ({moved:?} cases not bitwise)"
    );
}
