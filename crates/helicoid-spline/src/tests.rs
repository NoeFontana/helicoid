//! The crate's laws: exact tables, twins, `Dual`, continuity, products and Rⁿ (`0114` plan).

extern crate std;

use std::vec::Vec;

use helicoid::{LieGroup, Product, Rn, Tangent, SE3, SO3};
use helicoid_linalg::{Dual, Real, Vector};
use proptest::prelude::*;

use crate::order::Tables;
use crate::reference::{spline_kinematics, spline_value};
use crate::{derivative_gram, Kinematics, Order, Segment, ValidOrder, Weights};

// ---- exact rationals ---------------------------------------------------------------------------

/// A reduced fraction in `i128`: enough for every table at `K <= 6` and `u` on a `2^-4` grid.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Q(i128, i128);

fn gcd(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

impl Q {
    fn new(n: i128, d: i128) -> Self {
        let g = gcd(n, d).max(1) * d.signum();
        Q(n / g, d / g)
    }
    fn int(n: i128) -> Self {
        Q(n, 1)
    }
    fn add(self, o: Self) -> Self {
        Q::new(self.0 * o.1 + o.0 * self.1, self.1 * o.1)
    }
    fn mul(self, o: Self) -> Self {
        Q::new(self.0 * o.0, self.1 * o.1)
    }
    fn f64(self) -> f64 {
        self.0 as f64 / self.1 as f64
    }
}

/// The cardinal B-spline of order `k` on `[0, k)` by the Cox–de Boor recursion: a route that
/// shares nothing with Qin's matrix in `order.rs`.
fn cardinal(k: usize, x: Q) -> Q {
    if k == 1 {
        return Q::int(i128::from(x.0 >= 0 && x.0 < x.1));
    }
    let km1 = Q::int(k as i128 - 1);
    let left = x.mul(cardinal(k - 1, x));
    let shifted = x.add(Q::int(-1));
    let right = Q::int(k as i128)
        .add(Q(-x.0, x.1))
        .mul(cardinal(k - 1, shifted));
    left.add(right).mul(Q(km1.1, km1.0))
}

fn table_basis<const K: usize>(s: usize, u: Q) -> Q
where
    Order<K>: ValidOrder,
{
    // `b_s = λ_s − λ_{s+1}` from the cumulative table, `λ_K = 0`.
    let row = |j: usize| -> Q {
        if j >= K {
            return Q::int(0);
        }
        let mut acc = Q::int(0);
        let mut p = Q::int(1);
        for k in 0..K {
            acc = acc.add(p.mul(Q::int(i128::from(Tables::<K>::CUMULATIVE[j][k]))));
            p = p.mul(u);
        }
        acc.mul(Q(1, i128::from(Tables::<K>::FACTORIAL)))
    };
    row(s).add(row(s + 1).mul(Q::int(-1)))
}

fn basis_is_cox_de_boor<const K: usize>()
where
    Order<K>: ValidOrder,
{
    for m in 0..16 {
        let u = Q::new(m, 16);
        for s in 0..K {
            // On segment `[0, 1)`, control `s` carries the cardinal spline at `u + K - 1 - s`.
            let want = cardinal(K, u.add(Q::int((K - 1 - s) as i128)));
            assert_eq!(table_basis::<K>(s, u), want, "K = {K}, s = {s}, u = {m}/16");
        }
    }
}

#[test]
fn the_basis_is_cox_de_boor_at_every_order() {
    basis_is_cox_de_boor::<2>();
    basis_is_cox_de_boor::<3>();
    basis_is_cox_de_boor::<4>();
    basis_is_cox_de_boor::<5>();
    basis_is_cox_de_boor::<6>();
}

/// `|got − want| / max(|want|, 1)` in units of `eps`.
fn ulps(got: f64, want: f64, eps: f64) -> f64 {
    (got - want).abs() / want.abs().max(1.0) / eps
}

fn weights_match<const K: usize>()
where
    Order<K>: ValidOrder,
{
    let f = Q::int(i128::from(Tables::<K>::FACTORIAL));
    let inv_f = Q(f.1, f.0);
    // `u` on a `2^-4` grid over `[-1, 2]`: inside the segment and extrapolated (R6).
    for m in -16..=32 {
        let u = Q::new(m, 16);
        let w64 = Weights::<f64, K, 3>::at(u.f64(), 4.0);
        let w32 = Weights::<f32, K, 3>::at(u.f64() as f32, 4.0);
        for j in 1..K {
            let (mut l, mut ld, mut ldd) = (Q::int(0), Q::int(0), Q::int(0));
            let mut lddd = Q::int(0);
            for k in 0..K {
                let c = Q::int(i128::from(Tables::<K>::CUMULATIVE[j][k]));
                let pow = |e: usize| (0..e).fold(Q::int(1), |p, _| p.mul(u));
                l = l.add(c.mul(pow(k)));
                if k >= 1 {
                    ld = ld.add(c.mul(Q::int(k as i128)).mul(pow(k - 1)));
                }
                if k >= 2 {
                    ldd = ldd.add(c.mul(Q::int((k * (k - 1)) as i128)).mul(pow(k - 2)));
                }
                if k >= 3 {
                    let f3 = Q::int((k * (k - 1) * (k - 2)) as i128);
                    lddd = lddd.add(c.mul(f3).mul(pow(k - 3)));
                }
            }
            let want = [
                l.mul(inv_f),
                ld.mul(inv_f).mul(Q::int(4)),
                ldd.mul(inv_f).mul(Q::int(16)),
                lddd.mul(inv_f).mul(Q::int(64)),
            ];
            let got64 = [w64.lambda[j], w64.dot[j], w64.ddot[j], w64.dddot[j]];
            let got32 = [w32.lambda[j], w32.dot[j], w32.ddot[j], w32.dddot[j]];
            for r in 0..4 {
                // Horner over at most 5 steps on a `|u| <= 2` grid: a few ulps of the row's scale.
                let e64 = ulps(got64[r], want[r].f64(), f64::EPSILON);
                let e32 = ulps(f64::from(got32[r]), want[r].f64(), f64::from(f32::EPSILON));
                assert!(
                    e64 <= 64.0 && e32 <= 64.0,
                    "K={K} j={j} r={r} u={m}/16: {e64} {e32}"
                );
            }
        }
    }
}

#[test]
fn weights_match_exact_rationals() {
    weights_match::<2>();
    weights_match::<3>();
    weights_match::<4>();
    weights_match::<5>();
    weights_match::<6>();
}

#[test]
fn weights_above_d_are_zero() {
    let w = Weights::<f64, 5, 0>::at(0.3, 7.0);
    let above = w.dot.iter().chain(w.ddot.iter()).chain(w.dddot.iter());
    assert!(above.collect::<Vec<_>>().iter().all(|x| x.to_bits() == 0));
    let w = Weights::<f64, 5, 1>::at(0.3, 7.0);
    assert!(w
        .ddot
        .iter()
        .chain(w.dddot.iter())
        .all(|x| x.to_bits() == 0));
    assert_eq!(w.lambda[0].to_bits(), 1.0_f64.to_bits());
    let w = Weights::<f64, 5, 2>::at(0.3, 7.0);
    assert!(w.dddot.iter().all(|x| x.to_bits() == 0));
    // Below K = 4 the third row is not formed: `+0`, even where `inv_h³` overflows (`0120`).
    let w = Weights::<f64, 3, 3>::at(0.3, 1e200);
    assert!(w.dddot.iter().all(|x| x.to_bits() == 0));
    let w = Weights::<f64, 2, 3>::at(0.3, 1e200);
    assert!(w
        .ddot
        .iter()
        .chain(w.dddot.iter())
        .all(|x| x.to_bits() == 0));
}

fn rows_below_d_agree<const K: usize>()
where
    Order<K>: ValidOrder,
{
    let bits = |a: &[f64; K]| a.map(f64::to_bits);
    for m in -16..=32 {
        let u = f64::from(m) / 16.0;
        let (w2, w3) = (
            Weights::<f64, K, 2>::at(u, 3.0),
            Weights::<f64, K, 3>::at(u, 3.0),
        );
        assert_eq!(bits(&w2.lambda), bits(&w3.lambda));
        assert_eq!(bits(&w2.dot), bits(&w3.dot));
        assert_eq!(bits(&w2.ddot), bits(&w3.ddot));
    }
}

#[test]
fn weights_below_d_match_bitwise() {
    rows_below_d_agree::<2>();
    rows_below_d_agree::<3>();
    rows_below_d_agree::<4>();
    rows_below_d_agree::<5>();
    rows_below_d_agree::<6>();
}

/// `inv_h`'s domain is a `debug_assert!` (D11): `+∞` passes a bare `0 < inv_h`.
#[cfg(debug_assertions)]
mod out_of_domain {
    use super::*;

    #[test]
    #[should_panic(expected = "finite and positive")]
    fn weights_at_an_infinite_inv_h() {
        let _ = Weights::<f64, 4, 1>::at(0.5, f64::INFINITY);
    }

    #[test]
    #[should_panic(expected = "finite and positive")]
    fn gram_at_an_infinite_inv_h() {
        let _ = derivative_gram::<f64, 4, 1>(f64::INFINITY);
    }
}

fn gram_laws<const K: usize, const R: usize>()
where
    Order<K>: ValidOrder,
{
    let g = derivative_gram::<f64, K, R>(1.0);
    for s in 0..K {
        let row: f64 = (0..K).map(|t| g.get(s, t)).sum();
        assert!(
            row.abs() <= 64.0 * f64::EPSILON,
            "K={K} R={R} row {s}: {row}"
        );
        for t in 0..K {
            assert_eq!(g.get(s, t).to_bits(), g.get(t, s).to_bits(), "symmetric");
        }
    }
    // A power-of-two spacing scales every entry exactly (`0115` decision 3).
    let scaled = derivative_gram::<f64, K, R>(1024.0);
    let f = 1024.0_f64.powi((2 * R - 1) as i32);
    for s in 0..K {
        for t in 0..K {
            assert_eq!(scaled.get(s, t).to_bits(), (g.get(s, t) * f).to_bits());
        }
    }
}

#[test]
fn gram_rows_sum_to_zero_and_scale_exactly() {
    gram_laws::<2, 1>();
    gram_laws::<3, 1>();
    gram_laws::<3, 2>();
    gram_laws::<4, 1>();
    gram_laws::<4, 2>();
    gram_laws::<5, 1>();
    gram_laws::<5, 2>();
    gram_laws::<6, 1>();
    gram_laws::<6, 2>();
    let g = derivative_gram::<f64, 4, 1>(1.0);
    assert_eq!(g.get(0, 0).to_bits(), (1.0_f64 / 20.0).to_bits());
    let g = derivative_gram::<f32, 6, 2>(1.0);
    assert_eq!(g.get(0, 0).to_bits(), (1.0_f32 / 252.0).to_bits());
}

// ---- groups ------------------------------------------------------------------------------------

type R3<S> = Rn<S, 3>;
type Split<S> = Product<SO3<S>, R3<S>>;

/// Dense `[S]` of a tangent.
fn dense<T: Tangent>(t: &T) -> Vec<T::Scalar> {
    let mut v = std::vec![T::Scalar::zero(); T::DOF];
    t.write_dense(&mut v);
    v
}

fn norm<T: Tangent<Scalar = f64>>(t: &T) -> f64 {
    dense(t).iter().map(|x| x * x).sum::<f64>().sqrt()
}

/// `‖a − b‖ / max(‖b‖, 1)` in `f64::EPSILON`.
fn tangent_err<T: Tangent<Scalar = f64>>(a: &T, b: &T) -> f64 {
    norm(&a.sub(b)) / norm(b).max(1.0) / f64::EPSILON
}

fn group_err<G: LieGroup<Scalar = f64>>(a: &G, b: &G) -> f64 {
    norm(&a.rminus(b)) / f64::EPSILON
}

/// A window from dense tangents: `X_0 = Exp(τ_0)`, `X_j = X_{j-1} Exp(τ_j)`.
fn window<G: LieGroup, const K: usize>(taus: &[Vec<G::Scalar>]) -> [G; K] {
    let mut out = [G::identity(); K];
    let mut x = G::identity();
    for j in 0..K {
        x = x * G::exp(&G::Tangent::read_dense(&taus[j]));
        out[j] = x;
    }
    out
}

fn taus(raw: &[f64], dof: usize, k: usize, step: f64) -> Vec<Vec<f64>> {
    (0..k)
        .map(|j| {
            let s = if j == 0 { 2.0 } else { step };
            (0..dof)
                .map(|i| s * raw[(j * dof + i) % raw.len()])
                .collect()
        })
        .collect()
}

fn twins<G: LieGroup<Scalar = f64>, const K: usize>(raw: &[f64], u: f64, inv_h: f64, step: f64)
where
    Order<K>: ValidOrder,
{
    let w = Weights::<f64, K, 3>::at(u, inv_h);
    let ctrl = window::<G, K>(&taus(raw, G::Tangent::DOF, K, step));
    let seg = Segment::new(&ctrl);
    let fast = seg.kinematics(&w);
    let slow = spline_kinematics(&ctrl, &w);
    // `slow.value` is `spline_value`: one comparison covers both twins.
    let ev = group_err(&fast.value, &spline_value(&ctrl, &w));
    let evel = tangent_err(&fast.vel, &slow.vel) / inv_h.max(1.0);
    let eacc = tangent_err(&fast.acc, &slow.acc) / (inv_h * inv_h).max(1.0);
    let ejerk = tangent_err(&fast.jerk, &slow.jerk) / (inv_h * inv_h * inv_h).max(1.0);
    let bits = |g: &G| {
        dense(&g.log())
            .into_iter()
            .map(f64::to_bits)
            .collect::<Vec<_>>()
    };
    assert_eq!(
        bits(&seg.value(&w)),
        bits(&fast.value),
        "value and kinematics share one product"
    );
    // The twin associates the product and the sums differently, and on Rⁿ forms the value
    // cumulatively where the kernel anchors it (`0125`): bounded, not bitwise. About twice the
    // worst of 20 000 draws of this test's distribution per call below (`0125`): 15.1, 8.0, 6.6
    // and 17.1 `ε`.
    assert!(
        ev <= 32.0 && evel <= 16.0 && eacc <= 14.0 && ejerk <= 36.0,
        "K={K} u={u} inv_h={inv_h}: value {ev} vel {evel} acc {eacc} jerk {ejerk}"
    );
}

proptest! {
    #[test]
    fn spline_kinematics_matches_reference(
        raw in prop::collection::vec(-1.0_f64..1.0, 36),
        u in -0.25_f64..1.25,
        inv_h in prop::sample::select(std::vec![1e-3_f64, 1.0, 1e3]),
        step in prop::sample::select(std::vec![1e-9_f64, 1e-3, 0.5, 1.5]),
    ) {
        twins::<SO3<f64>, 4>(&raw, u, inv_h, step);
        twins::<SO3<f64>, 6>(&raw, u, inv_h, step);
        twins::<SE3<f64>, 5>(&raw, u, inv_h, step);
        twins::<R3<f64>, 2>(&raw, u, inv_h, step);
        twins::<R3<f64>, 5>(&raw, u, inv_h, step);
        twins::<Split<f64>, 6>(&raw, u, inv_h, step);
    }
}

// ---- `Dual`: velocity is d/dt of the value, acceleration d/dt of the velocity -----------------

type D1 = Dual<f64, 1>;

fn dual_window<G: LieGroup<Scalar = D1>, const K: usize>(t: &[Vec<f64>]) -> [G; K] {
    let lifted: Vec<Vec<D1>> = t
        .iter()
        .map(|v| v.iter().map(|&x| D1::constant(x)).collect())
        .collect();
    window::<G, K>(&lifted)
}

fn lanes<T: Tangent<Scalar = D1>>(t: &T) -> Vec<(f64, f64)> {
    dense(t).iter().map(|x| (x.v, x.d[0])).collect()
}

fn derivatives_by_dual<G: LieGroup<Scalar = D1>, const K: usize>(raw: &[f64], u: f64, inv_h: f64)
where
    Order<K>: ValidOrder,
{
    let t = taus(raw, G::Tangent::DOF, K, 0.7);
    let ctrl = dual_window::<G, K>(&t);
    let seg = Segment::<G, K>::new(&ctrl);
    let (uv, ih) = (D1::variable(u, 0), D1::constant(inv_h));
    let k1: Kinematics<G> = seg.kinematics(&Weights::<D1, K, 1>::at(uv, ih));
    let k2: Kinematics<G> = seg.kinematics(&Weights::<D1, K, 2>::at(uv, ih));
    // `ω = h⁻¹ d/du Log(X(u₀)⁻¹ X(u))` at `u₀`, where the logarithm's argument is the identity.
    let x0 = {
        let w = Weights::<D1, K, 0>::at(D1::constant(u), D1::constant(inv_h));
        seg.value(&w)
    };
    let local = (x0.inverse() * k1.value).log();
    for ((_, du), (v, _)) in lanes(&local).into_iter().zip(lanes(&k1.vel)) {
        let want = du * inv_h;
        assert!(
            (want - v).abs() <= 1e-12 * v.abs().max(1.0) * inv_h.max(1.0),
            "vel {want} vs {v}"
        );
    }
    // `ω̇ = h⁻¹ dω/du`.
    for ((_, dvel), (a, _)) in lanes(&k1.vel).into_iter().zip(lanes(&k2.acc)) {
        let want = dvel * inv_h;
        let tol = 1e-12 * a.abs().max(1.0) * (inv_h * inv_h).max(1.0);
        assert!((want - a).abs() <= tol, "acc {want} vs {a}");
    }
}

proptest! {
    #[test]
    fn velocity_and_acceleration_are_time_derivatives(
        raw in prop::collection::vec(-1.0_f64..1.0, 36),
        u in 0.0_f64..1.0,
        inv_h in prop::sample::select(std::vec![0.5_f64, 1.0, 4.0]),
    ) {
        derivatives_by_dual::<SO3<D1>, 4>(&raw, u, inv_h);
        derivatives_by_dual::<SO3<D1>, 6>(&raw, u, inv_h);
        derivatives_by_dual::<SE3<D1>, 5>(&raw, u, inv_h);
        derivatives_by_dual::<Product<SO3<D1>, Rn<D1, 3>>, 4>(&raw, u, inv_h);
        derivatives_by_dual::<Rn<D1, 3>, 4>(&raw, u, inv_h);
    }
}

/// `ω̈ = h⁻¹ dω̇/du`: `Dual` `u` through `kinematics::<2>` against `kinematics::<3>` (`0120`).
fn jerk_by_dual<G: LieGroup<Scalar = D1>, const K: usize>(raw: &[f64], u: f64, inv_h: f64)
where
    Order<K>: ValidOrder,
{
    let t = taus(raw, G::Tangent::DOF, K, 0.7);
    let seg = Segment::<G, K>::new(&dual_window::<G, K>(&t));
    let (uv, ih) = (D1::variable(u, 0), D1::constant(inv_h));
    let k2: Kinematics<G> = seg.kinematics(&Weights::<D1, K, 2>::at(uv, ih));
    let k3: Kinematics<G> = seg.kinematics(&Weights::<D1, K, 3>::at(uv, ih));
    for ((_, dacc), (j, _)) in lanes(&k2.acc).into_iter().zip(lanes(&k3.jerk)) {
        let want = dacc * inv_h;
        let tol = 1e-12 * j.abs().max(1.0) * (inv_h * inv_h * inv_h).max(1.0);
        assert!((want - j).abs() <= tol, "jerk {want} vs {j}");
    }
}

proptest! {
    #[test]
    fn jerk_is_the_time_derivative_of_acceleration(
        raw in prop::collection::vec(-1.0_f64..1.0, 36),
        u in 0.0_f64..1.0,
        inv_h in prop::sample::select(std::vec![0.5_f64, 1.0, 4.0]),
    ) {
        jerk_by_dual::<SO3<D1>, 4>(&raw, u, inv_h);
        jerk_by_dual::<SO3<D1>, 5>(&raw, u, inv_h);
        jerk_by_dual::<SO3<D1>, 6>(&raw, u, inv_h);
        jerk_by_dual::<SE3<D1>, 5>(&raw, u, inv_h);
        jerk_by_dual::<Product<SO3<D1>, Rn<D1, 3>>, 6>(&raw, u, inv_h);
        jerk_by_dual::<SO3<D1>, 3>(&raw, u, inv_h);
        jerk_by_dual::<Rn<D1, 3>, 5>(&raw, u, inv_h);
    }
}

// ---- continuity, products, Rⁿ ------------------------------------------------------------------

fn continuity<G: LieGroup<Scalar = f64>, const K: usize>(raw: &[f64])
where
    Order<K>: ValidOrder,
{
    // `K + 1` controls: segment A is controls 0..K, segment B is controls 1..K+1.
    let t = taus(raw, G::Tangent::DOF, K + 1, 0.6);
    let mut all = Vec::new();
    let mut x = G::identity();
    for tau in &t {
        x = x * G::exp(&G::Tangent::read_dense(tau));
        all.push(x);
    }
    let a: [G; K] = core::array::from_fn(|i| all[i]);
    let b: [G; K] = core::array::from_fn(|i| all[i + 1]);
    let ka = Segment::new(&a).kinematics(&Weights::<f64, K, 3>::at(1.0, 2.0));
    let kb = Segment::new(&b).kinematics(&Weights::<f64, K, 3>::at(0.0, 2.0));
    assert!(group_err(&ka.value, &kb.value) <= 1e3, "C0 at K={K}");
    if K >= 3 {
        assert!(tangent_err(&ka.vel, &kb.vel) <= 1e4, "C1 at K={K}");
    }
    if K >= 4 {
        assert!(tangent_err(&ka.acc, &kb.acc) <= 1e5, "C2 at K={K}");
    }
    if K >= 5 {
        assert!(tangent_err(&ka.jerk, &kb.jerk) <= 1e6, "C3 at K={K}");
    }
}

proptest! {
    #[test]
    fn segments_meet_to_order_k_minus_2(raw in prop::collection::vec(-1.0_f64..1.0, 42)) {
        continuity::<SO3<f64>, 2>(&raw);
        continuity::<SO3<f64>, 3>(&raw);
        continuity::<SO3<f64>, 4>(&raw);
        continuity::<SE3<f64>, 6>(&raw);
        continuity::<R3<f64>, 5>(&raw);
    }

    /// A product with a non-vector factor runs the cumulative recursion on both factors
    /// (`0125`): every derivative is its components' to the bit, as is the rotation; the
    /// translation's value is the cumulative form's, within rounding of `Rⁿ`'s anchored sum.
    #[test]
    fn a_product_equals_its_rotation_bitwise_and_its_translation_closely(
        raw in prop::collection::vec(-1.0_f64..1.0, 36),
        u in -0.25_f64..1.25,
    ) {
        const K: usize = 5;
        let t = taus(&raw, 6, K, 0.8);
        let rot: Vec<Vec<f64>> = t.iter().map(|v| v[..3].to_vec()).collect();
        let pos: Vec<Vec<f64>> = t.iter().map(|v| v[3..].to_vec()).collect();
        let r = window::<SO3<f64>, K>(&rot);
        let p = window::<R3<f64>, K>(&pos);
        let both: [Split<f64>; K] = core::array::from_fn(|i| Product::from_parts(r[i], p[i]));
        let w = Weights::<f64, K, 3>::at(u, 3.0);
        let kp = Segment::new(&both).kinematics(&w);
        let kr = Segment::new(&r).kinematics(&w);
        let kt = Segment::new(&p).kinematics(&w);
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        let scale = p.iter().flat_map(|x| x.0 .0).fold(1.0_f64, |m, x| m.max(x.abs()));
        let tol = 64.0 * f64::EPSILON * scale;
        for (pt, rt, tt) in [(&kp.vel, &kr.vel, &kt.vel), (&kp.acc, &kr.acc, &kt.acc), (&kp.jerk, &kr.jerk, &kt.jerk)] {
            let mut want = dense(rt);
            want.extend(dense(tt));
            prop_assert_eq!(bits(&dense(pt)), bits(&want));
        }
        let (vr, vp) = kp.value.parts();
        prop_assert_eq!(bits(&dense(&vr.log())), bits(&dense(&kr.value.log())));
        for (x, y) in vp.0 .0.iter().zip(kt.value.0 .0) {
            prop_assert!((x - y).abs() <= tol, "value {} {}", x, y);
        }
    }
}

// ---- control Jacobians ---------------------------------------------------------------------------

use crate::reference::spline_jacobians;
use crate::{ControlJacobians, JacSegment, SplineSide};
use helicoid::{Jac, Left, Right};
use helicoid_linalg::StridedMut;

fn dense_jac<J: Jac<Scalar = f64>>(j: &J) -> Vec<f64> {
    let n = J::Tangent::DOF;
    let mut buf = std::vec![0.0; n * n];
    j.write_dense(&mut StridedMut::col_major(&mut buf, n, n));
    buf
}

/// Frobenius `‖a − b‖ / max(‖b‖, floor)` in `f64::EPSILON`.
fn jac_err(a: &[f64], b: &[f64], floor: f64) -> f64 {
    let diff: f64 = a
        .iter()
        .zip(b)
        .map(|(x, y)| (x - y) * (x - y))
        .sum::<f64>()
        .sqrt();
    let scale: f64 = b.iter().map(|y| y * y).sum::<f64>().sqrt();
    diff / scale.max(floor) / f64::EPSILON
}

fn jac_twins<G: LieGroup<Scalar = f64>, Sd: SplineSide, const K: usize>(
    raw: &[f64],
    u: f64,
    inv_h: f64,
    step: f64,
) where
    Order<K>: ValidOrder,
{
    let w = Weights::<f64, K, 2>::at(u, inv_h);
    let ctrl = window::<G, K>(&taus(raw, G::Tangent::DOF, K, step));
    let seg = JacSegment::<G, K, Sd>::new(&ctrl);
    let (kin, fast) = seg.kinematics_jacobians::<2>(&w);
    let slow: ControlJacobians<G, K> = spline_jacobians::<G, Sd, K, 2>(&ctrl, &w);
    let plain = seg.segment().kinematics(&w);
    let bits = |t: &G::Tangent| dense(t).into_iter().map(f64::to_bits).collect::<Vec<_>>();
    assert_eq!(
        bits(&kin.vel),
        bits(&plain.vel),
        "kinematics_jacobians repeats kinematics"
    );
    assert_eq!(bits(&kin.acc), bits(&plain.acc));
    // Relative to each row's natural size, `h⁻ʳ`. On Rⁿ the twin forms each Jacobian as a
    // difference of cumulative weights, the kernel as the basis (`0125`), so they differ by the
    // twin's cancellation. About twice the worst of 20 000 draws of this test's distribution per
    // call below: 18.1, 5.9 and 4.8 `ε`.
    for m in 0..K {
        let ev = jac_err(&dense_jac(&fast.value[m]), &dense_jac(&slow.value[m]), 1.0);
        let ew = jac_err(
            &dense_jac(&fast.vel[m]),
            &dense_jac(&slow.vel[m]),
            inv_h.max(1.0),
        );
        let ea = jac_err(
            &dense_jac(&fast.acc[m]),
            &dense_jac(&slow.acc[m]),
            (inv_h * inv_h).max(1.0),
        );
        assert!(
            ev <= 40.0 && ew <= 12.0 && ea <= 10.0,
            "K={K} m={m} right={}: value {ev} vel {ew} acc {ea}",
            Sd::IS_RIGHT
        );
    }
}

proptest! {
    #[test]
    fn spline_jacobians_matches_reference(
        raw in prop::collection::vec(-1.0_f64..1.0, 36),
        u in -0.25_f64..1.25,
        inv_h in prop::sample::select(std::vec![1e-3_f64, 1.0, 1e3]),
        step in prop::sample::select(std::vec![1e-9_f64, 1e-3, 0.5, 1.5]),
    ) {
        jac_twins::<SO3<f64>, Right, 4>(&raw, u, inv_h, step);
        jac_twins::<SO3<f64>, Left, 6>(&raw, u, inv_h, step);
        jac_twins::<SE3<f64>, Right, 5>(&raw, u, inv_h, step);
        jac_twins::<SE3<f64>, Left, 4>(&raw, u, inv_h, step);
        jac_twins::<R3<f64>, Right, 3>(&raw, u, inv_h, step);
        jac_twins::<R3<f64>, Right, 6>(&raw, u, inv_h, step);
        jac_twins::<Split<f64>, Right, 6>(&raw, u, inv_h, step);
        jac_twins::<SO3<f64>, Left, 2>(&raw, u, inv_h, step);
        jac_twins::<Split<f64>, Left, 3>(&raw, u, inv_h, step);
    }
}

/// Below `D = 2`, the formed rows are the `D = 2` rows to the bit and the rest are zero.
fn jacobian_rows_follow_d<G: LieGroup<Scalar = f64>, Sd: SplineSide, const K: usize>(
    raw: &[f64],
    u: f64,
) where
    Order<K>: ValidOrder,
{
    let ctrl = window::<G, K>(&taus(raw, G::Tangent::DOF, K, 0.7));
    let seg = JacSegment::<G, K, Sd>::new(&ctrl);
    let full = seg.kinematics_jacobians::<2>(&Weights::at(u, 2.0)).1;
    let d1 = seg.kinematics_jacobians::<1>(&Weights::at(u, 2.0)).1;
    let d0 = seg.kinematics_jacobians::<0>(&Weights::at(u, 2.0)).1;
    let bits = |j: &G::Jac| {
        dense_jac(j)
            .into_iter()
            .map(f64::to_bits)
            .collect::<Vec<_>>()
    };
    let is_zero = |j: &G::Jac| dense_jac(j).iter().all(|&x| x == 0.0);
    for m in 0..K {
        assert_eq!(bits(&d1.value[m]), bits(&full.value[m]));
        assert_eq!(bits(&d1.vel[m]), bits(&full.vel[m]));
        assert!(is_zero(&d1.acc[m]));
        assert_eq!(bits(&d0.value[m]), bits(&full.value[m]));
        assert!(is_zero(&d0.vel[m]) && is_zero(&d0.acc[m]));
    }
}

proptest! {
    #[test]
    fn jacobian_rows_above_d_are_zero(
        raw in prop::collection::vec(-1.0_f64..1.0, 36),
        u in 0.0_f64..1.0,
    ) {
        jacobian_rows_follow_d::<SO3<f64>, Right, 4>(&raw, u);
        jacobian_rows_follow_d::<SE3<f64>, Left, 5>(&raw, u);
    }
}

/// At `D = 3` a Jacobian evaluation forms `Segment::kinematics::<3>` to the bit and the `D = 2`
/// Jacobians to the bit (`0120` decision 4); at `D = 2` its kinematics are the segment's too.
fn jacobians_at_d3<G: LieGroup<Scalar = f64>, Sd: SplineSide, const K: usize>(
    raw: &[f64],
    u: f64,
    inv_h: f64,
) where
    Order<K>: ValidOrder,
{
    let ctrl = window::<G, K>(&taus(raw, G::Tangent::DOF, K, 0.7));
    let seg = JacSegment::<G, K, Sd>::new(&ctrl);
    let (w2, w3) = (
        Weights::<f64, K, 2>::at(u, inv_h),
        Weights::<f64, K, 3>::at(u, inv_h),
    );
    let (k3, j3) = seg.kinematics_jacobians::<3>(&w3);
    let (k2, j2) = seg.kinematics_jacobians::<2>(&w2);
    let tb = |t: &G::Tangent| dense(t).into_iter().map(f64::to_bits).collect::<Vec<_>>();
    let gb = |g: &G| tb(&g.log());
    let jb = |j: &G::Jac| {
        dense_jac(j)
            .into_iter()
            .map(f64::to_bits)
            .collect::<Vec<_>>()
    };
    for (k, s) in [
        (k3, seg.segment().kinematics(&w3)),
        (k2, seg.segment().kinematics(&w2)),
    ] {
        assert_eq!(gb(&k.value), gb(&s.value));
        assert_eq!(tb(&k.vel), tb(&s.vel));
        assert_eq!(tb(&k.acc), tb(&s.acc));
        assert_eq!(tb(&k.jerk), tb(&s.jerk));
    }
    assert!(dense(&k2.jerk).iter().all(|x| x.to_bits() == 0));
    for m in 0..K {
        assert_eq!(jb(&j3.value[m]), jb(&j2.value[m]));
        assert_eq!(jb(&j3.vel[m]), jb(&j2.vel[m]));
        assert_eq!(jb(&j3.acc[m]), jb(&j2.acc[m]));
    }
}

proptest! {
    #[test]
    fn jacobian_kinematics_match_segment_bitwise_at_d3(
        raw in prop::collection::vec(-1.0_f64..1.0, 36),
        u in -0.25_f64..1.25,
        inv_h in prop::sample::select(std::vec![1e-3_f64, 1.0, 1e3]),
    ) {
        jacobians_at_d3::<SO3<f64>, Right, 4>(&raw, u, inv_h);
        jacobians_at_d3::<SO3<f64>, Left, 6>(&raw, u, inv_h);
        jacobians_at_d3::<SE3<f64>, Left, 5>(&raw, u, inv_h);
        jacobians_at_d3::<Split<f64>, Right, 6>(&raw, u, inv_h);
        jacobians_at_d3::<R3<f64>, Right, 3>(&raw, u, inv_h);
    }
}

/// `Dual` along `X_m Exp(ε)` (right) or `Exp(ε) X_m` (left), `N` = the group's DOF lanes.
fn jacobians_by_dual<G, GD, Sd: SplineSide, const K: usize, const N: usize>(
    raw: &[f64],
    u: f64,
    inv_h: f64,
) where
    G: LieGroup<Scalar = f64>,
    GD: LieGroup<Scalar = Dual<f64, N>>,
    Order<K>: ValidOrder,
{
    type DN<const N: usize> = Dual<f64, N>;
    let t = taus(raw, N, K, 0.7);
    let ctrl = window::<G, K>(&t);
    let (kin, jac) =
        JacSegment::<G, K, Sd>::new(&ctrl)
            .kinematics_jacobians::<2>(&Weights::<f64, K, 2>::at(u, inv_h));
    let lifted: Vec<Vec<DN<N>>> = t
        .iter()
        .map(|v| v.iter().map(|&x| DN::<N>::constant(x)).collect())
        .collect();
    let base = window::<GD, K>(&lifted);
    let eps = GD::Tangent::read_dense(&core::array::from_fn::<DN<N>, N, _>(|i| {
        DN::<N>::variable(0.0, i)
    }));
    let x0 = {
        let v: Vec<DN<N>> = dense(&kin.value.log())
            .into_iter()
            .map(DN::<N>::constant)
            .collect();
        GD::exp(&GD::Tangent::read_dense(&v))
    };
    let wd = Weights::<DN<N>, K, 2>::at(DN::<N>::constant(u), DN::<N>::constant(inv_h));
    for m in 0..K {
        let mut moved = base;
        moved[m] = if Sd::IS_RIGHT {
            base[m] * GD::exp(&eps)
        } else {
            GD::exp(&eps) * base[m]
        };
        let k = Segment::new(&moved).kinematics(&wd);
        let local = if Sd::IS_RIGHT {
            (x0.inverse() * k.value).log()
        } else {
            (k.value * x0.inverse()).log()
        };
        // Column `c` of a Jacobian is lane `c` of each output component; dense is column-major.
        let cols = |t: &GD::Tangent| {
            let rows = dense(t);
            let mut out = std::vec![0.0; N * N];
            for (r, x) in rows.iter().enumerate() {
                for c in 0..N {
                    out[c * N + r] = x.d[c];
                }
            }
            out
        };
        let ev = jac_err(&dense_jac(&jac.value[m]), &cols(&local), 1.0);
        let ew = jac_err(&dense_jac(&jac.vel[m]), &cols(&k.vel), 1.0);
        let ea = jac_err(&dense_jac(&jac.acc[m]), &cols(&k.acc), 1.0);
        assert!(
            ev <= 1e4 && ew <= 1e4 && ea <= 1e5,
            "m={m} right={}: {ev} {ew} {ea}",
            Sd::IS_RIGHT
        );
    }
}

proptest! {
    #[test]
    fn jacobians_match_dual(
        raw in prop::collection::vec(-1.0_f64..1.0, 36),
        u in 0.0_f64..1.0,
        inv_h in prop::sample::select(std::vec![0.5_f64, 1.0, 4.0]),
    ) {
        jacobians_by_dual::<SO3<f64>, SO3<Dual<f64, 3>>, Right, 4, 3>(&raw, u, inv_h);
        jacobians_by_dual::<SO3<f64>, SO3<Dual<f64, 3>>, Left, 6, 3>(&raw, u, inv_h);
        jacobians_by_dual::<SE3<f64>, SE3<Dual<f64, 6>>, Right, 5, 6>(&raw, u, inv_h);
        jacobians_by_dual::<SE3<f64>, SE3<Dual<f64, 6>>, Left, 4, 6>(&raw, u, inv_h);
        jacobians_by_dual::<R3<f64>, Rn<Dual<f64, 3>, 3>, Right, 5, 3>(&raw, u, inv_h);
    }
}

#[test]
fn right_jac_segment_omits_left_ad_inv_storage() {
    assert!(
        core::mem::size_of::<JacSegment<SE3<f64>, 4, Right>>()
            < core::mem::size_of::<JacSegment<SE3<f64>, 4, Left>>()
    );
}

// ---- vector spaces: the anchored sum and the basis (`0125`) ------------------------------------

/// `(d/du)ʳ b_s(u)` by `0125`'s rule, from `ñ_s − ñ_{s+1}` (`Tables::ROWS`, not `Tables::BASIS`):
/// Horner at `u` below 1/2, else on the mirrored row `K − 1 − s` at `1 − u`, negated for odd `r`,
/// then one division by `(K−1)!`. A row that is not formed (`r ≥ K`) is 0.
fn basis_row<S: Real + PartialOrd, const K: usize>(u: S, r: usize, s: usize) -> S
where
    Order<K>: ValidOrder,
{
    if r >= K {
        return S::zero();
    }
    let mirrored = u >= S::lit(0.5);
    let (x, row) = if mirrored {
        (S::one() - u, K - 1 - s)
    } else {
        (u, s)
    };
    let n = |k: usize| {
        let next = if row + 1 < K {
            Tables::<K>::ROWS[r][row + 1][k]
        } else {
            0
        };
        S::lit((Tables::<K>::ROWS[r][row][k] - next) as f64)
    };
    let mut acc = n(K - 1);
    for k in (r..K - 1).rev() {
        acc = acc * x + n(k);
    }
    let b = acc / S::lit(Tables::<K>::FACTORIAL as f64);
    if mirrored && r % 2 == 1 {
        -b
    } else {
        b
    }
}

/// `h⁻ʳ`, as `Weights::at` forms it.
fn inv_h_pow<S: Real>(inv_h: S, r: usize) -> S {
    match r {
        0 => S::one(),
        1 => inv_h,
        2 => inv_h * inv_h,
        _ => inv_h * inv_h * inv_h,
    }
}

/// Bit for bit, up to the sign of a zero.
fn same<S: Real + Into<f64>>(got: S, want: S) -> bool {
    let (g, w): (f64, f64) = (got.into(), want.into());
    g.to_bits() == w.to_bits() || (g == 0.0 && w == 0.0)
}

/// An Rⁿ window at `S`, bit for bit (`0125`): the value is the anchored sum
/// `c_m + Σ_{s≠m} b_s (c_s − c_m)`, the derivatives the recursion's sums `Σ_j λ⁽ʳ⁾_j d_j` on
/// `d_j = c_j − c_{j−1}`, and control `m`'s Jacobian `h⁻ʳ b⁽ʳ⁾_m I`. Returns
/// `|Σ_m k_m − [r = 0]| / h⁻ʳ` per Jacobian row, in `ε` of `S`.
fn rn_rule<S: Real + Into<f64> + PartialOrd, const K: usize, const D: usize>(
    u: S,
    inv_h: S,
    eps: f64,
) -> [f64; 3]
where
    Order<K>: ValidOrder,
{
    let c: [Rn<S, 3>; K] = core::array::from_fn(|i| {
        let x = S::lit(i as f64) - S::lit(1.5);
        Rn(Vector([
            x,
            S::one() - x * S::lit(0.75),
            x * x - S::lit(0.125),
        ]))
    });
    let w = Weights::<S, K, D>::at(u, inv_h);
    let (kin, jac) = JacSegment::<_, K, Right>::new(&c).kinematics_jacobians::<D>(&w);
    let plain = Segment::new(&c).kinematics(&w);
    let value = Segment::new(&c).value(&w);
    let ctx = |what: &str| {
        std::format!(
            "K={K} D={D} {what} u={:e} inv_h={:e}",
            u.into(),
            inv_h.into()
        )
    };
    for a in 0..3 {
        let ca = |s: usize| c[s].0 .0[a];
        // The value: anchored at the largest weight, `c_m + Σ_{s≠m} b_s (c_s − c_m)`.
        let m = if K % 2 == 1 {
            (K - 1) / 2
        } else if u < S::lit(0.5) {
            K / 2 - 1
        } else {
            K / 2
        };
        let mut acc: Option<S> = None;
        for s in (0..K).filter(|&s| s != m) {
            let t = (ca(s) - ca(m)) * basis_row::<S, K>(u, 0, s);
            acc = Some(acc.map_or(t, |x| x + t));
        }
        let want_value = acc.map_or(ca(m), |x| ca(m) + x);
        // The derivatives: the recursion on `d_j = c_j − c_{j−1}`, where `Ad = I` and `ad = 0`.
        let inc = |j: usize| ca(j) - ca(j - 1);
        let rate = |row: &[S; K]| {
            let mut x = S::zero();
            for (j, w) in row.iter().enumerate().skip(1) {
                x = x + inc(j) * *w;
            }
            x
        };
        let got = [
            kin.value.0 .0[a],
            kin.vel.rho.0[a],
            kin.acc.rho.0[a],
            kin.jerk.rho.0[a],
        ];
        let want = [want_value, rate(&w.dot), rate(&w.ddot), rate(&w.dddot)];
        for r in 0..4 {
            assert!(
                same(got[r], want[r]),
                "{}",
                ctx(&std::format!("r={r} axis={a}"))
            );
        }
        assert!(same(value.0 .0[a], kin.value.0 .0[a]), "{}", ctx("value"));
        let plain = [plain.vel.rho.0[a], plain.acc.rho.0[a], plain.jerk.rho.0[a]];
        for r in 1..4 {
            assert!(same(plain[r - 1], got[r]), "{}", ctx("segment"));
        }
    }
    let k = |j: &<Rn<S, 3> as LieGroup>::Jac| {
        let mut buf = [S::zero(); 9];
        Jac::write_dense(j, &mut StridedMut::col_major(&mut buf, 3, 3));
        assert!(same(buf[4], buf[0]) && buf[1].into() == 0.0, "k I");
        buf[0]
    };
    let mut sums = [0.0; 3];
    for (r, row) in [&jac.value, &jac.vel, &jac.acc].iter().enumerate() {
        let mut total = 0.0;
        for (m, jm) in row.iter().enumerate() {
            let want = if r <= D && r < K {
                let b = basis_row::<S, K>(u, r, m);
                if r == 0 {
                    b
                } else {
                    inv_h_pow(inv_h, r) * b
                }
            } else {
                S::zero()
            };
            assert!(
                same(k(jm), want),
                "{}",
                ctx(&std::format!("jacobian r={r} m={m}"))
            );
            total += k(jm).into();
        }
        let unit = if r == 0 { 1.0 } else { 0.0 };
        sums[r] = (total - unit).abs() / inv_h_pow(inv_h.into(), r) / eps;
    }
    sums
}

/// Every `D`, both precisions, at `u` and `inv_h`: the worst partition defect per row.
fn rn_rule_all<const K: usize>(u: f64, inv_h: f64) -> [f64; 3]
where
    Order<K>: ValidOrder,
{
    let (u32_, h32) = (u as f32, inv_h as f32);
    let e32 = f64::from(f32::EPSILON);
    let all = [
        rn_rule::<f64, K, 0>(u, inv_h, f64::EPSILON),
        rn_rule::<f64, K, 1>(u, inv_h, f64::EPSILON),
        rn_rule::<f64, K, 2>(u, inv_h, f64::EPSILON),
        rn_rule::<f64, K, 3>(u, inv_h, f64::EPSILON),
        rn_rule::<f32, K, 0>(u32_, h32, e32),
        rn_rule::<f32, K, 1>(u32_, h32, e32),
        rn_rule::<f32, K, 2>(u32_, h32, e32),
        rn_rule::<f32, K, 3>(u32_, h32, e32),
    ];
    let mut worst = [0.0f64; 3];
    for w in all {
        for r in 0..3 {
            worst[r] = worst[r].max(w[r]);
        }
    }
    worst
}

fn rn_rule_every_order(u: f64, inv_h: f64) -> [f64; 3] {
    let all = [
        rn_rule_all::<2>(u, inv_h),
        rn_rule_all::<3>(u, inv_h),
        rn_rule_all::<4>(u, inv_h),
        rn_rule_all::<5>(u, inv_h),
        rn_rule_all::<6>(u, inv_h),
    ];
    let mut worst = [0.0f64; 3];
    for w in all {
        for r in 0..3 {
            worst[r] = worst[r].max(w[r]);
        }
    }
    worst
}

/// `Σ_m b_m = 1` and `Σ_m ḃ_m = Σ_m b̈_m = 0` in `ε` of each precision, the derivative rows
/// relative to `h⁻ʳ`: about twice the worst measured over 40 000 `u` uniform on `[−0.25, 1.25]`,
/// every `K` and `D`, both precisions, `h⁻¹ ∈ {10⁻³, 1, 7, 10³}` (1.50, 1.47 and 4.19; `0125`).
const RN_SUM_BOUND: [f64; 3] = [3.0, 3.0, 8.0];

#[test]
fn rn_is_the_anchored_sum_and_the_basis_bitwise_on_a_grid() {
    let mut worst = [0.0f64; 3];
    for inv_h in [1.0, 3.0, 1e3, 1e-3] {
        let special = [
            1.0 - f64::EPSILON / 2.0,
            1.0 - f64::from(f32::EPSILON) / 2.0,
            0.37,
        ];
        let grid = (-256..=1280).map(|m| f64::from(m) / 1024.0);
        for u in grid.chain(special) {
            let w = rn_rule_every_order(u, inv_h);
            for r in 0..3 {
                worst[r] = worst[r].max(w[r]);
            }
        }
    }
    for r in 0..3 {
        assert!(worst[r] <= RN_SUM_BOUND[r], "row {r}: {}", worst[r]);
    }
}

/// A product of vector spaces is one: its kinematics and Jacobians are its factors', bit for bit.
fn vector_product<const K: usize>(raw: &[f64], u: f64)
where
    Order<K>: ValidOrder,
{
    type R2 = Rn<f64, 2>;
    type R1 = Rn<f64, 1>;
    let t = taus(raw, 3, K, 0.8);
    let a = window::<R2, K>(&t.iter().map(|v| v[..2].to_vec()).collect::<Vec<_>>());
    let b = window::<R1, K>(&t.iter().map(|v| v[2..].to_vec()).collect::<Vec<_>>());
    let both: [Product<R2, R1>; K] = core::array::from_fn(|i| Product::from_parts(a[i], b[i]));
    let w = Weights::<f64, K, 3>::at(u, 3.0);
    let (kp, jp) = JacSegment::<_, K, Right>::new(&both).kinematics_jacobians::<3>(&w);
    let (ka, ja) = JacSegment::<_, K, Right>::new(&a).kinematics_jacobians::<3>(&w);
    let (kb, jb) = JacSegment::<_, K, Right>::new(&b).kinematics_jacobians::<3>(&w);
    let bits = |v: Vec<f64>| v.into_iter().map(f64::to_bits).collect::<Vec<_>>();
    for (p, x, y) in [
        (&kp.vel, &ka.vel, &kb.vel),
        (&kp.acc, &ka.acc, &kb.acc),
        (&kp.jerk, &ka.jerk, &kb.jerk),
    ] {
        let mut want = dense(x);
        want.extend(dense(y));
        assert_eq!(bits(dense(p)), bits(want));
    }
    let mut want = dense(&ka.value.log());
    want.extend(dense(&kb.value.log()));
    assert_eq!(bits(dense(&kp.value.log())), bits(want));
    for (p, x, y) in [
        (&jp.value, &ja.value, &jb.value),
        (&jp.vel, &ja.vel, &jb.vel),
        (&jp.acc, &ja.acc, &jb.acc),
    ] {
        for m in 0..K {
            let d = dense_jac(&p[m]);
            assert_eq!(d[0].to_bits(), dense_jac(&x[m])[0].to_bits());
            assert_eq!(d[2 * 3 + 2].to_bits(), dense_jac(&y[m])[0].to_bits());
        }
    }
}

proptest! {
    #[test]
    fn rn_is_the_anchored_sum_and_the_basis_bitwise(
        u in -0.25_f64..1.25,
        inv_h in prop::sample::select(std::vec![1e-3_f64, 1.0, 7.0, 1e3]),
    ) {
        let w = rn_rule_every_order(u, inv_h);
        for r in 0..3 {
            prop_assert!(w[r] <= RN_SUM_BOUND[r], "row {}: {}", r, w[r]);
        }
    }

    #[test]
    fn a_product_of_vector_spaces_is_its_factors_bitwise(
        raw in prop::collection::vec(-1.0_f64..1.0, 36),
        u in -0.25_f64..1.25,
    ) {
        vector_product::<3>(&raw, u);
        vector_product::<6>(&raw, u);
    }
}
