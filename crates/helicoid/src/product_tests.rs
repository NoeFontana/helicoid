//! `Product` under the generic laws of [`crate::laws`], its hand cases and the `sandwich` twin.
//!
//! Four groups, each with `Rn` and the test-only Heisenberg group of `heis_tests.rs` (the one
//! non-abelian factor until SO(3) lands, so the non-abelian block structure is exercised here
//! only on a 2-step nilpotent group): `Product<Rn<3>, Rn<2>>`, `Product<Rn<2>, Heis>` (the
//! non-abelian block at offset 2), `Product<Heis, Rn<2>>` (the non-abelian block first, so the
//! operand order of the first block of `Jac::mul` is seen) and the nested
//! `Product<Product<Heis, Rn<2>>, Heis>` (`D = 8`, blocks at offsets 0, 3 and 5).
//!
//! The bounds are recorded as described at [`Bounds`], one pair for the four groups: the larger of
//! their worst errors. The worst errors, in `u`: `f64` and `Dual<f64, D>` (same samples, same
//! values) 5.07 for `group_axioms`, 3.79 for `adjoint_identity`, 3.93 for `plus_minus`, 4.38 for
//! `jac_dense_order`, 5.60 for `sandwich_matches_dense` and for
//! `productjac_sandwich_matches_reference`, and 0 for the rest; `f32` 4.34, 3.91, 3.93, 4.38, 4.21,
//! 5.28, and 3.38 for `tangent_dense_order` and 0 for the rest.
//!
//! `tangent_dense_order` is `0` for `f64` and `Dual`, as it is for every other group: `dot_acc`
//! threads one flat sum over the concatenated dense order rather than adding the factors' partial
//! sums, which is why `0025` made it the required operation.

use crate::heis_tests::{heis_jac_at, HJac, Heis};
use crate::laws::{cov, dense_bits, e, laws_for, sample, within, worst, Bounds, Sample};
use crate::reference::productjac_sandwich;
use crate::{Jac, Left, LieGroup, Product, ProductJac, Right, Rn, RnJac, Tangent};
use core::array;
use helicoid_linalg::{Blend, Matrix, Real, StridedMut, Vector};
use std::vec::Vec;

type P1<S> = Product<Rn<S, 3>, Rn<S, 2>>;
type P2<S> = Product<Rn<S, 2>, Heis<S>>;
type H2<S> = Product<Heis<S>, Rn<S, 2>>;
type P3<S> = Product<Product<Heis<S>, Rn<S, 2>>, Heis<S>>;
type H2Jac<S> = ProductJac<HJac<S>, RnJac<S, 2>>;
/// An `H2` Jacobian beside the two factors' Jacobians it must be the block diagonal of.
type Blocked = (H2Jac<f64>, (HJac<f64>, RnJac<f64, 2>));
type P3Jac<S> = ProductJac<ProductJac<HJac<S>, RnJac<S, 2>>, HJac<S>>;

/// `k I` with `0.5 <= |k| < 1.5`: invertible, of either sign.
///
/// `lane` is the block's offset in the dense order, which is also the `Dual` variable the sample
/// becomes: two blocks of one fixture then never claim a lane while holding different values.
fn rn_jac<S: Sample, const N: usize>(x: f64, lane: usize) -> RnJac<S, N> {
    RnJac::scalar(S::sample(x + 0.5_f64.copysign(x), lane))
}

/// The Heisenberg block whose dense order starts at `o`: its samples and its `Dual` lanes are `o`,
/// `o + 1` and `o + 2`.
fn heis_at<S: Sample>(v: &[f64], o: usize) -> HJac<S> {
    heis_jac_at::<S>(&[v[o], v[o + 1], v[o + 2]], o)
}

fn p1_jac<S: Sample>(v: &[f64; 5]) -> ProductJac<RnJac<S, 3>, RnJac<S, 2>> {
    ProductJac(rn_jac(v[0], 0), rn_jac(v[3], 3))
}

fn p2_jac<S: Sample>(v: &[f64; 5]) -> ProductJac<RnJac<S, 2>, HJac<S>> {
    ProductJac(rn_jac(v[0], 0), heis_at(v, 2))
}

fn h2_jac<S: Sample>(v: &[f64; 5]) -> H2Jac<S> {
    ProductJac(heis_at(v, 0), rn_jac(v[3], 3))
}

fn p3_jac<S: Sample>(v: &[f64; 8]) -> P3Jac<S> {
    ProductJac(ProductJac(heis_at(v, 0), rn_jac(v[3], 3)), heis_at(v, 5))
}

const F64: Bounds = Bounds {
    axioms: 11.0,
    exp_log: 0.0,
    adjoint: 8.0,
    jl_ad_jr: 0.0,
    plus_minus: 8.0,
    rows: 0.0,
    ad: 0.0,
    sides: 0.0,
    tangent_order: 0.0,
    jac_order: 9.0,
    sandwich: 12.0,
    // `PHASE3.md` §8's second check, measured 0.316 over the four product groups, 10 000 draws each; `Rn x Rn` is exactly `0`.
    dual_rows: 1.0,
    // `PHASE4.md` §1 and §3's seven legs, in `GEODESIC_LEGS`'s order, each twice the worst of 10^6 draws of `laws::Rng::shaped` -- `laws::sample`'s own distribution, which is what the proptest draws -- rounded up: the worst of the four groups: `t=1` 2.021, symmetry 4.040, velocity 5.528, left 6.083, right 5.510. **`twin` is exactly 0 on all four**, which is the load-bearing one: `Product`'s override of `LieGroup::geodesic` reproduces `reference::geodesic` bit for bit, so delegating per factor is the definition and not an approximation of it. `t=0` is 0 too.
    geodesic: [0.0, 5.0, 9.0, 12.0, 13.0, 12.0, 0.0],
};
const F32: Bounds = Bounds {
    axioms: 9.0,
    tangent_order: 7.0,
    sandwich: 9.0,
    dual_rows: 1.0,
    ..F64
};

laws_for!(rn3_rn2, P1, p1_jac, 5, F64, F32);
laws_for!(rn2_heis, P2, p2_jac, 5, F64, F32);
laws_for!(heis_rn2, H2, h2_jac, 5, F64, F32);
laws_for!(nested, P3, p3_jac, 8, F64, F32);

/// The bound of `productjac_sandwich_matches_reference`, in `u`, recorded as [`Bounds`] describes;
/// `TWIN32` is the `f32` figure, `TWIN64` the `f64` and `Dual` one.
const TWIN64: f64 = 12.0;
const TWIN32: f64 = 11.0;

/// `sandwich` against [`productjac_sandwich`], the dense `D⁴` product written into caller memory,
/// as a norm-wise error in units of `u` on the value part.
///
/// The `Dual` derivative lanes of `sandwich` are not compared here: `dual_value_is_plain_value`
/// pins the value path bit for bit, and the lanes are what `jacobians_match_dual_*` owes
/// (`PHASE3.md` §8), which is not started.
fn twin_err<JA, JB, const D: usize>(j: &ProductJac<JA, JB>, c: &Matrix<JA::Scalar, D, D>) -> f64
where
    JA: Jac,
    JB: Jac<Scalar = JA::Scalar>,
{
    type S<JA> = <JA as Jac>::Scalar;
    // NaN-poisoned, as the harness's own readers are: an entry the twin leaves unwritten fails
    // the comparison instead of passing as a structural zero.
    let mut twin = [[JA::Scalar::zero() / JA::Scalar::zero(); D]; D];
    productjac_sandwich::<JA, JB, D>(
        j,
        c,
        &mut StridedMut::row_major(twin.as_flattened_mut(), D, D),
    );
    let got = j.sandwich(c);
    let fast: [[f64; D]; D] = array::from_fn(|r| array::from_fn(|k| got.get(r, k).value_f64()));
    let want = twin.map(|row| row.map(<S<JA>>::value_f64));
    e::<S<JA>>(fast.as_flattened(), want.as_flattened())
}

/// `productjac_sandwich_matches_reference` for the groups of one dimension, over `f64`, `f32` and
/// `Dual<f64, $D>`, on the covariance of [`cov`] and the `Jac` fixtures above.
macro_rules! twins_for {
    ($m:ident, $D:literal, $($jac:ident),+) => {
        mod $m {
            use super::*;
            twins_for!(@case as_f64, f64, TWIN64, $D, $($jac),+);
            twins_for!(@case as_f32, f32, TWIN32, $D, $($jac),+);
            twins_for!(@case as_dual, helicoid_linalg::Dual<f64, $D>, TWIN64, $D, $($jac),+);
        }
    };
    (@case $n:ident, $S:ty, $B:ident, $D:literal, $($jac:ident),+) => {
        mod $n {
            use super::*;
            proptest::proptest! {
                #[test]
                fn productjac_sandwich_matches_reference(
                    a in sample::<$D>(), b in sample::<$D>(), c in sample::<$D>(),
                ) {
                    let sigma = cov::<$S, $D>(&a, &b, &c);
                    let mut w = 0.0;
                    $( w = worst(w, twin_err::<_, _, $D>(&$jac::<$S>(&a), &sigma)); )+
                    within(w, $B)?;
                }
            }
        }
    };
}

twins_for!(twin_d5, 5, p1_jac, p2_jac, h2_jac);
twins_for!(twin_d8, 8, p3_jac);

fn bits(x: &[f64]) -> Vec<u64> {
    x.iter().map(|v| v.to_bits()).collect()
}

/// `diag(a, b)` for column-major blocks, as bits: `+0` off the diagonal blocks.
fn block_diag<const A: usize, const B: usize, const D: usize>(
    a: [[u64; A]; A],
    b: [[u64; B]; B],
) -> [[u64; D]; D] {
    array::from_fn(|c| {
        array::from_fn(|r| match (r < A, c < A) {
            (true, true) => a[c][r],
            (false, false) => b[c - A][r - A],
            _ => 0.0_f64.to_bits(),
        })
    })
}

fn rn2(x: f64, y: f64) -> Rn<f64, 2> {
    Rn(Vector([x, y]))
}

fn heis(x: f64, y: f64, z: f64) -> Heis<f64> {
    Heis(Vector([x, y, z]))
}

/// A `Product` of two `Heis`-shaped tangents, for a hand case that needs one by value.
fn h2(a: Heis<f64>, b: Rn<f64, 2>) -> H2<f64> {
    Product(a, b)
}

#[test]
fn the_group_law_is_componentwise() {
    let a = h2(heis(1.0, 2.0, 3.0), rn2(1.0, -2.0));
    let b = h2(heis(4.0, 5.0, 6.0), rn2(0.5, 2.0));
    let ab = a * b;
    // The Heisenberg cross term stays in the first factor.
    assert_eq!(bits(&ab.0 .0 .0), bits(&[5.0, 7.0, 7.5]));
    assert_eq!(bits(&ab.1 .0 .0), bits(&[1.5, 0.0]));
    let i = H2::<f64>::identity();
    assert_eq!(bits(&i.0 .0 .0), bits(&[0.0; 3]));
    assert_eq!(bits(&i.1 .0 .0), bits(&[0.0; 2]));
    let inv = a.inverse();
    assert_eq!(bits(&inv.0 .0 .0), bits(&[-1.0, -2.0, -3.0]));
    assert_eq!(bits(&inv.1 .0 .0), bits(&[-1.0, 2.0]));
    // `Exp` and `Log` on the pair, and the two sides of `⊕`, factor by factor.
    let tau = a.log();
    assert_eq!(bits(&tau.0.rho.0), bits(&[1.0, 2.0, 3.0]));
    assert_eq!(bits(&tau.1.rho.0), bits(&[1.0, -2.0]));
    assert_eq!(bits(&H2::exp(&tau).1 .0 .0), bits(&[1.0, -2.0]));
    let tb = b.log();
    let (r, l) = (a.rplus(&tb), a.lplus(&tb));
    assert_eq!(bits(&r.0 .0 .0), bits(&[5.0, 7.0, 7.5]));
    assert_eq!(bits(&l.0 .0 .0), bits(&[5.0, 7.0, 10.5]));
    assert_eq!(bits(&r.1 .0 .0), bits(&[1.5, 0.0]));
    let (mr, ml) = (b.rminus(&a), b.lminus(&a));
    assert_eq!(bits(&mr.0.rho.0), bits(&[3.0, 3.0, 4.5]));
    assert_eq!(bits(&ml.0.rho.0), bits(&[3.0, 3.0, 1.5]));
    assert_eq!(bits(&mr.1.rho.0), bits(&[-0.5, 4.0]));
}

#[test]
fn dof_is_the_sum() {
    use crate::Manifold;
    assert_eq!(P1::<f64>::DOF, 5);
    assert_eq!(<<P1<f64> as Manifold>::Tangent as Tangent>::DOF, 5);
    assert_eq!(P2::<f64>::DOF, 5);
    assert_eq!(P3::<f64>::DOF, 8);
    assert_eq!(<<P3<f64> as Manifold>::Tangent as Tangent>::DOF, 8);
}

#[test]
fn the_tangent_is_a_then_b() {
    use crate::Manifold;
    type T = <P3<f64> as Manifold>::Tangent;
    let src: [f64; 8] = array::from_fn(|i| (i + 1) as f64);
    let t = T::read_dense(&src);
    assert_eq!(bits(&t.0 .0.rho.0), bits(&[1.0, 2.0, 3.0]));
    assert_eq!(bits(&t.0 .1.rho.0), bits(&[4.0, 5.0]));
    assert_eq!(bits(&t.1.rho.0), bits(&[6.0, 7.0, 8.0]));
    let mut out = [f64::NAN; 8];
    t.write_dense(&mut out);
    assert_eq!(bits(&out), bits(&src));
}

#[test]
fn dot_is_one_flat_sum() {
    use crate::Manifold;
    type T = <P3<f64> as Manifold>::Tangent;
    // Cancellation makes the grouping visible. Flat, the four `1.0`s before `-1e16` are lost and
    // the three after it survive, for `4`; the factors' partial sums — `((a0 + a1) + a2) +
    // (a3 + a4)`, then `(a5 + a6) + a7` — keep `a4` instead, for `3`. `0025` rejects the second.
    let a = [1e16, 1.0, 1.0, -1e16, 1.0, 1.0, 1.0, 1.0];
    let (t, ones) = (T::read_dense(&a), T::read_dense(&[1.0; 8]));
    let flat = a.iter().fold(0.0_f64, |s, x| s + x);
    assert_eq!(t.dot(&ones).to_bits(), flat.to_bits());
    assert_eq!(flat.to_bits(), 4.0_f64.to_bits());
    assert_ne!(flat.to_bits(), 3.0_f64.to_bits());
    // The accumulator is threaded into `A` first, so a seed joins the same left-to-right sum.
    let seeded = a.iter().fold(-1e16_f64, |s, x| s + x);
    assert_eq!(t.dot_acc(&ones, -1e16).to_bits(), seeded.to_bits());
}

#[test]
fn write_dense_is_block_diagonal() {
    let x = heis(1.0, 2.0, 3.0);
    // `Ad_x = I + ad_x` is not symmetric: rows `[1 0 0]`, `[0 1 0]`, `[-2 1 1]`.
    let ad = dense_bits::<_, 3>(&x.adjoint());
    assert_eq!(
        ad,
        [[1.0, 0.0, -2.0], [0.0, 1.0, 1.0], [0.0, 0.0, 1.0]].map(|c| c.map(f64::to_bits))
    );
    let j = ProductJac(RnJac::<f64, 2>::scalar(2.0), x.adjoint());
    let want: [[f64; 5]; 5] = [
        [2.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, 2.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0, -2.0],
        [0.0, 0.0, 0.0, 1.0, 1.0],
        [0.0, 0.0, 0.0, 0.0, 1.0],
    ];
    assert_eq!(dense_bits::<_, 5>(&j), want.map(|c| c.map(f64::to_bits)));
    // A padded row-major view: the block is written and its padding is not.
    let mut padded = [f64::NAN; 35];
    j.write_dense(&mut StridedMut::with_strides(&mut padded, 5, 5, 7, 1));
    for (i, v) in padded.iter().enumerate() {
        let (r, c) = (i / 7, i % 7);
        if c >= 5 {
            assert!(v.is_nan(), "padding {i} was written");
        } else {
            assert_eq!(v.to_bits(), want[c][r].to_bits(), "entry {i}");
        }
    }
    // Nested: `diag(diag(Ad_x, 3 I_2), Ad_x)`.
    let n = ProductJac(
        ProductJac(x.adjoint(), RnJac::<f64, 2>::scalar(3.0)),
        x.adjoint(),
    );
    let (a, k, e) = (
        dense_bits::<_, 3>(&x.adjoint()),
        dense_bits::<_, 2>(&RnJac::<f64, 2>::scalar(3.0)),
        dense_bits::<_, 8>(&n),
    );
    assert_eq!(e, block_diag::<5, 3, 8>(block_diag::<3, 2, 5>(a, k), a));
}

#[test]
fn every_row_is_the_factors_rows() {
    let (x, y) = (
        h2(heis(1.0, 2.0, 3.0), rn2(1.0, -2.0)),
        h2(heis(4.0, 5.0, 6.0), rn2(0.5, 2.0)),
    );
    let tau = y.log();
    let bd = |p: &(H2Jac<f64>, H2Jac<f64>)| (dense_bits::<_, 5>(&p.0), dense_bits::<_, 5>(&p.1));
    let factors = |a: (HJac<f64>, HJac<f64>), b: (RnJac<f64, 2>, RnJac<f64, 2>)| {
        (
            block_diag::<3, 2, 5>(dense_bits::<_, 3>(&a.0), dense_bits::<_, 2>(&b.0)),
            block_diag::<3, 2, 5>(dense_bits::<_, 3>(&a.1), dense_bits::<_, 2>(&b.1)),
        )
    };
    let (hx, hy, ht) = (x.0, y.0, tau.0);
    let (rx, ry, rt) = (x.1, y.1, tau.1);
    assert_eq!(
        bd(&x.rplus_jacobians(&tau)),
        factors(hx.rplus_jacobians(&ht), rx.rplus_jacobians(&rt))
    );
    assert_eq!(
        bd(&x.lplus_jacobians(&tau)),
        factors(hx.lplus_jacobians(&ht), rx.lplus_jacobians(&rt))
    );
    assert_eq!(
        bd(&y.rminus_jacobians(&x)),
        factors(hy.rminus_jacobians(&hx), ry.rminus_jacobians(&rx))
    );
    assert_eq!(
        bd(&y.lminus_jacobians(&x)),
        factors(hy.lminus_jacobians(&hx), ry.lminus_jacobians(&rx))
    );
    assert_eq!(
        bd(&x.compose_jacobians::<Right>(&y)),
        factors(
            hx.compose_jacobians::<Right>(&hy),
            rx.compose_jacobians::<Right>(&ry)
        )
    );
    assert_eq!(
        bd(&x.compose_jacobians::<Left>(&y)),
        factors(
            hx.compose_jacobians::<Left>(&hy),
            rx.compose_jacobians::<Left>(&ry)
        )
    );
    // The sides differ on the non-abelian factor, so the two rows above are not the same test.
    assert_ne!(
        bd(&x.compose_jacobians::<Right>(&y)).0,
        bd(&x.compose_jacobians::<Left>(&y)).0
    );
    let single = |a: HJac<f64>, b: RnJac<f64, 2>| {
        block_diag::<3, 2, 5>(dense_bits::<_, 3>(&a), dense_bits::<_, 2>(&b))
    };
    assert_eq!(
        dense_bits::<_, 5>(&x.inverse_jacobian::<Right>()),
        single(
            hx.inverse_jacobian::<Right>(),
            rx.inverse_jacobian::<Right>()
        )
    );
    assert_eq!(
        dense_bits::<_, 5>(&x.inverse_jacobian::<Left>()),
        single(hx.inverse_jacobian::<Left>(), rx.inverse_jacobian::<Left>())
    );
    // `Ad`, `ad`, `J_r`, `J_l` and their inverses.
    assert_eq!(
        dense_bits::<_, 5>(&x.adjoint()),
        single(hx.adjoint(), rx.adjoint())
    );
    let rows: [Blocked; 5] = [
        (H2::ad(&tau), (Heis::ad(&ht), Rn::ad(&rt))),
        (H2::jr(&tau), (Heis::jr(&ht), Rn::jr(&rt))),
        (H2::jl(&tau), (Heis::jl(&ht), Rn::jl(&rt))),
        (H2::jr_inv(&tau), (Heis::jr_inv(&ht), Rn::jr_inv(&rt))),
        (H2::jl_inv(&tau), (Heis::jl_inv(&ht), Rn::jl_inv(&rt))),
    ];
    for (whole, (a, b)) in rows {
        assert_eq!(dense_bits::<_, 5>(&whole), single(a, b));
    }
}

/// The dense product `a b` of column-major `n x n` bit matrices, through `Matrix`'s own
/// left-to-right sum, so the test's reference is not a second multiplication routine.
fn matmul<const N: usize>(a: [[u64; N]; N], b: [[u64; N]; N]) -> [[u64; N]; N] {
    let m = |d: [[u64; N]; N]| Matrix::from_cols(d.map(|c| Vector(c.map(f64::from_bits))));
    let p = m(a) * m(b);
    array::from_fn(|c| array::from_fn(|r| p.get(r, c).to_bits()))
}

#[test]
fn mul_is_the_dense_product_in_operand_order() {
    // Dyadic entries, so every sum is exact and the bits are the dense product's in any order.
    let (a, b) = ([0.5, -1.0, 0.25], [1.0, 0.5, -0.75]);
    let ja = ProductJac(heis_jac_at::<f64>(&a, 0), RnJac::<f64, 2>::scalar(2.0));
    let jb = ProductJac(heis_jac_at::<f64>(&b, 0), RnJac::<f64, 2>::scalar(3.0));
    let (da, db) = (dense_bits::<_, 5>(&ja), dense_bits::<_, 5>(&jb));
    let (ab, ba) = (matmul(da, db), matmul(db, da));
    assert_ne!(ab, ba, "the fixture commutes");
    assert_eq!(dense_bits::<_, 5>(&ja.mul(&jb)), ab);
    assert_eq!(dense_bits::<_, 5>(&jb.mul(&ja)), ba);
    // The same on the second block: `Product<Rn<2>, Heis>`.
    let (ka, kb) = (
        ProductJac(RnJac::<f64, 2>::scalar(2.0), heis_jac_at::<f64>(&a, 0)),
        ProductJac(RnJac::<f64, 2>::scalar(3.0), heis_jac_at::<f64>(&b, 0)),
    );
    let (ea, eb) = (dense_bits::<_, 5>(&ka), dense_bits::<_, 5>(&kb));
    assert_eq!(dense_bits::<_, 5>(&ka.mul(&kb)), matmul(ea, eb));
    assert_eq!(dense_bits::<_, 5>(&kb.mul(&ka)), matmul(eb, ea));
}

#[test]
fn sandwich_scales_each_block_pair() {
    // `diag(2 I_2, 3 I_3)` on all ones: `2 * 2`, `2 * 3` across and `3 * 3`.
    let j = ProductJac(RnJac::<f64, 2>::scalar(2.0), RnJac::<f64, 3>::scalar(3.0));
    let ones = Matrix::from_cols([Vector([1.0; 5]); 5]);
    let s = j.sandwich::<5>(&ones);
    for c in 0..5 {
        for r in 0..5 {
            let k = |i: usize| if i < 2 { 2.0_f64 } else { 3.0 };
            assert_eq!(s.get(r, c).to_bits(), (k(r) * k(c)).to_bits(), "({r}, {c})");
        }
    }
}

#[test]
fn blend_selects_each_value_type() {
    let a = Product(rn2(1.0, 1.0), heis(1.0, 2.0, 3.0));
    let b = Product(rn2(2.0, 2.0), heis(4.0, 5.0, 6.0));
    let (ta, tb) = (a.log(), b.log());
    let (ja, jb) = (a.adjoint(), ProductJac(RnJac::scalar(-1.0), b.1.adjoint()));
    for (m, x, t, j) in [(true, a, ta, ja), (false, b, tb, jb)] {
        let g = Product::blend(m, a, b);
        assert_eq!(bits(&g.0 .0 .0), bits(&x.0 .0 .0));
        assert_eq!(bits(&g.1 .0 .0), bits(&x.1 .0 .0));
        let u = <(_, _)>::blend(m, ta, tb);
        assert_eq!(bits(&u.0.rho.0), bits(&t.0.rho.0));
        assert_eq!(bits(&u.1.rho.0), bits(&t.1.rho.0));
        let k = ProductJac::blend(m, ja, jb);
        assert_eq!(dense_bits::<_, 5>(&k), dense_bits::<_, 5>(&j));
    }
}

/// A domain is a `debug_assert!` (D11): the debug profile that `just test` runs panics, including
/// on a `Jac` view that is not `DOF x DOF` in either direction ...
#[cfg(debug_assertions)]
mod out_of_domain {
    use super::*;

    #[test]
    #[should_panic(expected = "Tangent::write_dense")]
    fn write_dense_of_the_wrong_length() {
        <P1<f64> as crate::Manifold>::Tangent::zero().write_dense(&mut [0.0; 6]);
    }

    #[test]
    #[should_panic(expected = "Tangent::read_dense")]
    fn read_dense_of_the_wrong_length() {
        let _ = <P1<f64> as crate::Manifold>::Tangent::read_dense(&[0.0; 4]);
    }

    #[test]
    #[should_panic(expected = "Jac::write_dense")]
    fn write_dense_into_a_larger_view() {
        let mut buf = [0.0; 36];
        let j: <P1<f64> as LieGroup>::Jac = Jac::identity();
        j.write_dense(&mut StridedMut::col_major(&mut buf, 6, 6));
    }

    #[test]
    #[should_panic(expected = "Jac::write_dense")]
    fn write_dense_into_a_smaller_view() {
        let mut buf = [0.0; 16];
        let j: <P1<f64> as LieGroup>::Jac = Jac::identity();
        j.write_dense(&mut StridedMut::col_major(&mut buf, 4, 4));
    }
}

/// ... and a release build (`cargo nextest run --release`) never panics: `write_dense` writes
/// `min(len, DOF)` entries, `read_dense` reads a missing entry as NaN in either factor, and a
/// larger `Jac` view keeps its outside.
#[cfg(not(debug_assertions))]
#[test]
fn out_of_domain_does_not_panic_in_release() {
    type T = <P1<f64> as crate::Manifold>::Tangent;
    let t = T::read_dense(&[1.0, 2.0, 3.0, 4.0, 5.0]);
    let (mut short, mut long) = ([9.0; 4], [9.0; 7]);
    t.write_dense(&mut short);
    t.write_dense(&mut long);
    assert_eq!(bits(&short), bits(&[1.0, 2.0, 3.0, 4.0]));
    assert_eq!(bits(&long), bits(&[1.0, 2.0, 3.0, 4.0, 5.0, 9.0, 9.0]));
    // The missing component is poisoned, not zeroed, so a wrongly sized buffer cannot pass for a
    // tangent whose last component happens to be zero (`0025`).
    let s = T::read_dense(&short);
    assert_eq!(bits(&s.0.rho.0), bits(&[1.0, 2.0, 3.0]));
    assert_eq!(bits(&s.1.rho.0[..1]), bits(&[4.0]));
    assert!(s.1.rho.0[1].is_nan(), "a missing entry must be NaN");
    // A slice shorter than the first factor: `A` keeps what fits, `B` is wholly poisoned.
    let mut tiny = [9.0; 2];
    t.write_dense(&mut tiny);
    assert_eq!(bits(&tiny), bits(&[1.0, 2.0]));
    let z = T::read_dense(&[1.0]);
    assert_eq!(bits(&z.0.rho.0[..1]), bits(&[1.0]));
    assert!(z.0.rho.0[1..].iter().all(|x| x.is_nan()), "A is poisoned");
    assert!(z.1.rho.0.iter().all(|x| x.is_nan()), "B is poisoned");
    // A longer slice drops what is past `DOF`.
    let l = T::read_dense(&[1.0, 2.0, 3.0, 4.0, 5.0, 6.0]);
    assert_eq!(bits(&l.1.rho.0), bits(&[4.0, 5.0]));
    // A larger `Jac` view: the top-left `DOF x DOF` is written and the rest keeps its NaN.
    let mut view = [f64::NAN; 36];
    let j: <P1<f64> as LieGroup>::Jac = Jac::identity();
    j.write_dense(&mut StridedMut::col_major(&mut view, 6, 6));
    for (i, v) in view.iter().enumerate() {
        let (r, c) = (i % 6, i / 6);
        assert_eq!(v.is_nan(), r >= 5 || c >= 5, "entry {i}");
    }
}

/// A smaller `Jac` view is the one documented panic class (D11): without the `debug_assert!` the
/// strided access itself refuses, so the write neither wraps nor lands outside the view.
#[cfg(not(debug_assertions))]
#[test]
#[should_panic(expected = "StridedMut::set: index out of range")]
fn a_smaller_jac_view_panics_in_the_strided_access() {
    let mut buf = [0.0; 16];
    let j: <P1<f64> as LieGroup>::Jac = Jac::identity();
    j.write_dense(&mut StridedMut::col_major(&mut buf, 4, 4));
}

/// `Product<SO3, Rn<3>>` — the group `PHASE4.md` §1.3 names, and the one the generic laws do not
/// instantiate (their four products are abelian or Heisenberg; `Heis` is the only non-abelian
/// factor there).
///
/// Four claims, three of them NORMATIVE in §3:
///
/// 1. **§1.3: the geodesic is slerp and lerp**, bit for bit — not "by construction" but against
///    the two factor curves themselves, so a block swap or a parameter dropped on one factor
///    fails here.
/// 2. **§3: right-invariant under `Product`'s own componentwise law**, exactly. This is the
///    generic `right` leg, run on a quaternion factor for the first time.
/// 3. **§3: right-invariance fails under the SE(3) reading** `a·H = (R_a R_H, R_a t_H + t_a)`,
///    positively — and not merely by more than `1e-6`: the gap is asserted equal to GE.5(b)'s
///    closed form `R_0 M_s t_H`, `M_s = (1−s)I + sE − E_s`, so the test cannot pass on an
///    unrelated defect. **Do not "fix" it:** the lerp is a world-frame straight line while
///    right-invariance forces the screw coupling `ρ = J_l⁻¹(φ) t`, and fixing it gives `ScLerp`,
///    a different function.
/// 4. **`0045` item 5: the left-invariance bound per `‖t_G‖`**, at `0`, `1` and `1e4`, since
///    `γ(G·a, G·b, s)` forms `a⁻¹G⁻¹Gb` and that cancellation grows with the scale `PHASE4.md`
///    §4's own strata reach.
///
/// GE.5(b)'s inequality is what keeps claim 3 from going vacuous a second way: the gap vanishes
/// at `s ∈ {0, 1}`, at `θ = 0`, and for a `t_H` parallel to the axis, so the fixture takes
/// `s = ½`, `θ = 1` about `z`, and `t_H = (1, 2, 3)` whose `(1, 2)` is orthogonal to the axis —
/// `θ²‖t_{H⊥}‖ ≈ 2.2`, far above the `1e-5` the `1e-6` bar needs.
mod so3_r3 {
    use super::*;
    use crate::{RnTangent, SO3Tangent, SO3};

    type P<S> = Product<SO3<S>, Rn<S, 3>>;

    fn pose(phi: [f64; 3], t: [f64; 3]) -> P<f64> {
        Product::from_parts(SO3::exp(&SO3Tangent { phi: Vector(phi) }), Rn(Vector(t)))
    }

    /// `a · H` read as an SE(3) pose, which is **not** `Product`'s `Mul`.
    fn as_se3(a: &P<f64>, h: &P<f64>) -> P<f64> {
        let (ra, ta) = a.parts();
        let (rh, th) = h.parts();
        Product::from_parts(*ra * *rh, Rn(*ra * th.0 + ta.0))
    }

    fn tangent(v: &[f64; 6]) -> <P<f64> as crate::Manifold>::Tangent {
        (
            SO3Tangent {
                phi: Vector([v[0], v[1], v[2]]),
            },
            RnTangent {
                rho: Vector([v[3], v[4], v[5]]),
            },
        )
    }

    /// The worst `left` leg over 20 000 draws with `‖t_G‖` at `scale`; `i` picks the stream, so
    /// the three scales are three independent sweeps and none reorders another's draws.
    fn left_worst(i: usize, scale: f64) -> f64 {
        let mut rng = crate::laws::Rng(0x7363_616C_6500_0000 + i as u64);
        let mut worst = 0.0_f64;
        for _ in 0..20_000 {
            let (a, b, c) = (rng.shaped::<6>(), rng.shaped::<6>(), rng.shaped::<6>());
            let legs = crate::laws::geodesic_legs::<P<f64>, 6>(
                &pose([a[0], a[1], a[2]], [a[3], a[4], a[5]]),
                &tangent(&b),
                &pose(
                    [c[0], c[1], c[2]],
                    [c[3] * scale, c[4] * scale, c[5] * scale],
                ),
                c[0],
            );
            worst = crate::laws::worst(worst, legs[4]);
        }
        worst
    }

    fn flat(p: &P<f64>) -> [f64; 7] {
        let (r, t) = p.parts();
        let q = r.quat();
        [q.w, q.x, q.y, q.z, t.0 .0[0], t.0 .0[1], t.0 .0[2]]
    }

    #[test]
    fn the_geodesic_is_slerp_and_lerp_to_the_bit() {
        let mut rng = crate::laws::Rng(0x736C_6572_705F_6C65);
        for _ in 0..20_000 {
            let (a, b, c) = (rng.shaped::<6>(), rng.shaped::<6>(), rng.unif());
            let x0 = pose([a[0], a[1], a[2]], [a[3], a[4], a[5]]);
            let x1 = pose([b[0], b[1], b[2]], [b[3], b[4], b[5]]);
            let got = P::geodesic(&x0, &x1, c);
            let (r0, t0) = x0.parts();
            let (r1, t1) = x1.parts();
            let slerp = SO3::geodesic(r0, r1, c);
            let lerp = <Rn<f64, 3> as LieGroup>::geodesic(t0, t1, c);
            assert_eq!(
                flat(&got).map(f64::to_bits),
                flat(&Product::from_parts(slerp, lerp)).map(f64::to_bits)
            );
        }
    }

    /// The worst of each leg over 10^6 draws, and of the left leg at the three scales: the figures
    /// the two bounds below are recorded from.
    #[test]
    #[ignore = "measurement: prints the figures the bounds are recorded from"]
    #[allow(clippy::print_stdout)]
    fn measure() {
        let mut rng = crate::laws::Rng(0x736F_335F_7233_0000);
        let mut w = [0.0_f64; crate::laws::GEODESIC_LEGS.len()];
        for _ in 0..1_000_000 {
            let (a, b, c) = (rng.shaped::<6>(), rng.shaped::<6>(), rng.shaped::<6>());
            let legs = crate::laws::geodesic_legs::<P<f64>, 6>(
                &pose([a[0], a[1], a[2]], [a[3], a[4], a[5]]),
                &tangent(&b),
                &pose([c[0], c[1], c[2]], [c[3], c[4], c[5]]),
                c[0],
            );
            for (acc, v) in w.iter_mut().zip(legs) {
                *acc = crate::laws::worst(*acc, v);
            }
        }
        std::print!("so3_r3 legs");
        for (n, v) in crate::laws::GEODESIC_LEGS.iter().zip(w) {
            std::print!("  {n} {v:.4}");
        }
        std::println!();
        for (i, scale) in [0.0, 1.0, 1e4].into_iter().enumerate() {
            std::println!(
                "so3_r3 left at |t_G| = {scale}: {:.4}",
                left_worst(i, scale)
            );
        }
    }

    /// Claim 2, and the rest of the generic legs on a quaternion factor.
    ///
    /// Bounds are twice the worst of 10^6 draws of [`measure`], rounded up: symmetry 5.4233,
    /// velocity 6.1060, left 8.8010, right 9.3204, twin 7.0447. `t=0` and `t=1` are 1.118,
    /// `gerr`'s floor for two bitwise equal elements with a quaternion among them — so, unlike the
    /// four abelian products, this group cannot make the bit-identity claim through `gerr`;
    /// [`the_geodesic_is_slerp_and_lerp_to_the_bit`] makes it directly instead.
    ///
    /// Three legs moved with `0050` and `0051`, and they are one fact. `t=1` was 6.0273 and is now
    /// the floor, because `SO3::geodesic` is exact at both endpoints — on both of `0051`'s arms,
    /// which is why that record routes `t >= 1` to the blend — and `Rn`'s lerp always was. `twin`
    /// was 1.118 and is now 7.0447, because `reference::geodesic` on a product is the factors'
    /// **provided** bodies side by side and one factor no longer uses its provided body, so the leg
    /// compares two different expressions, which is what D6 wants of it. `left` moved too, 8.4010 →
    /// 8.8010 with its bound 17 → 18. **`0051`'s second arm moves none of them** — every figure is
    /// `0050`'s to the digit — so the three that moved are that record's alone.
    #[test]
    fn the_generic_legs_hold_on_a_quaternion_factor() {
        const BOUND: [f64; crate::laws::GEODESIC_LEGS.len()] =
            [3.0, 3.0, 11.0, 13.0, 18.0, 19.0, 15.0];
        let mut rng = crate::laws::Rng(0x736F_335F_7233_0000);
        for _ in 0..20_000 {
            let (a, b, c) = (rng.shaped::<6>(), rng.shaped::<6>(), rng.shaped::<6>());
            let legs = crate::laws::geodesic_legs::<P<f64>, 6>(
                &pose([a[0], a[1], a[2]], [a[3], a[4], a[5]]),
                &tangent(&b),
                &pose([c[0], c[1], c[2]], [c[3], c[4], c[5]]),
                c[0],
            );
            for ((name, v), bound) in crate::laws::GEODESIC_LEGS.iter().zip(legs).zip(BOUND) {
                assert!(v <= bound, "leg `{name}`: {v} u exceeds {bound} u");
            }
        }
    }

    #[test]
    fn the_se3_reading_fails_right_invariance_by_ge5bs_closed_form() {
        let s = 0.5;
        // `θ = 1` about `z`; `t_H`'s `(1, 2)` is orthogonal to the axis, so `t_{H⊥} ≠ 0`.
        let h = pose([0.0, 0.0, 1.0], [1.0, 2.0, 3.0]);
        let x0 = pose([0.3, -0.5, 0.7], [2.0, -1.0, 4.0]);
        let x1 = x0.rplus(&tangent(&[0.0, 0.0, 1.0, 0.5, -0.25, 0.75]));
        let left = P::geodesic(&as_se3(&x0, &h), &as_se3(&x1, &h), s);
        let right = as_se3(&P::geodesic(&x0, &x1, s), &h);
        let gap = {
            let (a, b) = (flat(&left), flat(&right));
            let mut acc = 0.0_f64;
            for (x, y) in a.into_iter().zip(b) {
                acc = acc.max((x - y).abs());
            }
            acc
        };
        // §3's bar.
        assert!(gap > 1e-6, "right-invariance did not fail: gap {gap}");

        // GE.5(b): the translation gap is `R_0 M_s t_H`, `M_s = (1−s)I + sE − E_s`, `E` the
        // relative rotation and `E_s` its `s`-th power. Nothing else in the pose moves.
        let (r0, _) = x0.parts();
        let e = r0.inverse() * *x1.parts().0;
        let es = SO3::geodesic(&SO3::identity(), &e, s);
        let th = Vector([1.0, 2.0, 3.0]);
        let ms = (th.scale(1.0 - s) + (e * th).scale(s)) - (es * th);
        let want = *r0 * ms;
        let predicted = want.0.into_iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        assert!(
            (gap - predicted).abs() <= 8.0 * f64::EPSILON * predicted.max(1.0),
            "the gap is {gap}, GE.5(b) predicts {predicted}"
        );
    }

    /// `0045` item 5: the left-invariance leg at the three translation scales, each bound set from
    /// its own measurement and not from the `‖t_G‖ = 1` case alone.
    ///
    /// Measured 6.5853, 5.8123 and 3.8000 at `‖t_G‖ = 0, 1, 1e4` over 20 000 draws each — and the
    /// reading at `1e4` is the **smallest**, which answers the worry `0045` item 5 raises. The
    /// absolute cancellation in `a⁻¹G⁻¹Gb` does grow with `‖t_G‖`, but `gerr` divides by
    /// `max(‖Log b‖, 1)` and that grows with it too, so the relative figure falls. The bound is
    /// still recorded per scale, because the record asks for it and because a change of metric
    /// would show here first.
    ///
    /// `0050` moved the first two in opposite directions — 5.8658 → 6.5853 at `0`, 6.8112 → 5.8123
    /// at `1` — so the largest is now at `‖t_G‖ = 0` and not at `1`, and `0051`'s second arm moves
    /// neither. The conclusion the paragraph above draws is about `1e4` and is untouched; what the
    /// swap shows is that the two small scales were never separated by much, which is why the record
    /// asked for three bounds rather than one.
    #[test]
    fn left_invariance_at_three_translation_scales() {
        // Twice the worst of 20 000 draws per scale, rounded up.
        const BOUND: [f64; 3] = [14.0, 12.0, 8.0];
        for (i, scale) in [0.0, 1.0, 1e4].into_iter().enumerate() {
            let worst = left_worst(i, scale);
            assert!(
                worst <= BOUND[i],
                "left invariance at |t_G| = {scale}: {worst} u exceeds {}",
                BOUND[i]
            );
        }
    }
}

/// Heterogeneous [`Product`] manifolds with [`ProductChart`] (`0128`): a Lie group × `S²`,
/// and a `WithChart`-retracted SE(3) × `R³`.
mod product_chart_tests {
    use super::*;
    use crate::{
        Chart, Decoupled, Gaussian, LeftChart, Lifted, Manifold, ProductChart, RightChart, S2Chart,
        Twist, WithChart, WorldTranslation, S2, SE3,
    };

    #[test]
    fn product_se3_s2_chart_operations_match_components() {
        type M = Product<SE3<f64>, S2<f64>>;
        assert_eq!(<M as Manifold>::DOF, 8);
        let mut rng = crate::laws::Rng(0x7072_6F64_5F73_3201);
        for _ in 0..500 {
            let a = rng.shaped::<6>();
            let sa = rng.shaped::<3>();
            let b = rng.shaped::<6>();
            let sb = rng.shaped::<2>();
            let c = rng.shaped::<6>();
            let sc = rng.shaped::<3>();

            let x_se3 = SE3::exp(&Twist::read_dense(&a));
            let y_se3 = SE3::exp(&Twist::read_dense(&c));
            let x_s2 = S2::from_vec_normalized(Vector(sa));
            let y_s2 = S2::from_vec_normalized(Vector(sc));
            let x: M = Product(x_se3, x_s2);
            let y: M = Product(y_se3, y_s2);

            let dx: <M as Manifold>::Tangent =
                (Twist::read_dense(&b), crate::RnTangent { rho: Vector(sb) });
            let chart: ProductChart<RightChart<SE3<f64>>, S2Chart<f64>> =
                <M as Manifold>::Chart::at(&x);
            let ca = RightChart::at(&x_se3);
            let cb = S2Chart::at(&x_s2);

            let r = chart.retract(&dx);
            assert_eq!(
                r.0.log().phi.0.map(f64::to_bits),
                ca.retract(&dx.0).log().phi.0.map(f64::to_bits)
            );
            assert_eq!(
                r.1.vec().0.map(f64::to_bits),
                cb.retract(&dx.1).vec().0.map(f64::to_bits)
            );

            let back = chart.local(&r);
            let mut db = [0.0; 8];
            let mut bb = [0.0; 8];
            dx.write_dense(&mut db);
            back.write_dense(&mut bb);
            assert!(e::<f64>(&bb, &db) <= 16.0);

            let (loc, j_both) = chart.local_with_jacobian(&y);
            let loc_sep = chart.local(&y);
            let j_sep = chart.local_jacobian(&y);
            let mut lb = [0.0; 8];
            let mut lsb = [0.0; 8];
            loc.write_dense(&mut lb);
            loc_sep.write_dense(&mut lsb);
            assert_eq!(lb.map(f64::to_bits), lsb.map(f64::to_bits));
            assert_eq!(dense_bits::<_, 8>(&j_both), dense_bits::<_, 8>(&j_sep));
            assert_eq!(
                dense_bits::<_, 8>(&chart.retract_jacobian(&dx)),
                block_diag::<6, 2, 8>(
                    dense_bits::<_, 6>(&ca.retract_jacobian(&dx.0)),
                    dense_bits::<_, 2>(&cb.retract_jacobian(&dx.1)),
                )
            );
        }
    }

    #[test]
    fn product_with_chart_decoupled_rn3_roundtrips_and_matches_two_calls() {
        type M = Product<WithChart<SE3<f64>, Decoupled<f64>>, Rn<f64, 3>>;
        assert_eq!(<M as Manifold>::DOF, 9);
        let mut rng = crate::laws::Rng(0x7072_6F64_5F64_6563);
        for _ in 0..500 {
            let a = rng.shaped::<9>();
            let b = rng.shaped::<9>();
            let c = rng.shaped::<9>();

            let x = Product(
                WithChart::new(SE3::exp(&Twist::read_dense(&a[..6]))),
                Rn(Vector([a[6], a[7], a[8]])),
            );
            let y = Product(
                WithChart::new(SE3::exp(&Twist::read_dense(&c[..6]))),
                Rn(Vector([c[6], c[7], c[8]])),
            );
            let dx = <M as Manifold>::Tangent::read_dense(&b);
            let chart: ProductChart<Lifted<Decoupled<f64>>, RightChart<Rn<f64, 3>>> =
                <M as Manifold>::Chart::at(&x);

            let r = chart.retract(&dx);
            let back = chart.local(&r);
            let mut bb = [0.0; 9];
            back.write_dense(&mut bb);
            assert!(e::<f64>(&bb, &b) <= 16.0);

            let r_back = chart.retract(&chart.local(&y));
            let err2 = <M as Manifold>::Chart::at(&r_back).local(&y);
            let mut eb = [0.0; 9];
            err2.write_dense(&mut eb);
            assert!(e::<f64>(&eb, &[0.0; 9]) <= 16.0);

            let (loc, j_both) = chart.local_with_jacobian(&y);
            let loc_sep = chart.local(&y);
            let j_sep = chart.local_jacobian(&y);
            let mut lb = [0.0; 9];
            let mut lsb = [0.0; 9];
            loc.write_dense(&mut lb);
            loc_sep.write_dense(&mut lsb);
            assert_eq!(lb.map(f64::to_bits), lsb.map(f64::to_bits));
            assert_eq!(dense_bits::<_, 9>(&j_both), dense_bits::<_, 9>(&j_sep));
        }
    }

    #[test]
    fn value_types_blend_selects_branch() {
        let x0 = SE3::<f64>::exp(&Twist::read_dense(&[0.1, -0.2, 0.3, 1.0, 2.0, -0.5]));
        let x1 = SE3::<f64>::exp(&Twist::read_dense(&[-0.3, 0.1, 0.2, -1.0, 0.5, 1.5]));
        let c0 = Decoupled::at(&x0);
        let c1 = Decoupled::at(&x1);
        assert_eq!(
            Decoupled::blend(true, c0, c1)
                .base()
                .log()
                .phi
                .0
                .map(f64::to_bits),
            c0.base().log().phi.0.map(f64::to_bits)
        );
        assert_eq!(
            Decoupled::blend(false, c0, c1)
                .base()
                .log()
                .phi
                .0
                .map(f64::to_bits),
            c1.base().log().phi.0.map(f64::to_bits)
        );
        let w0_tr = WorldTranslation::at(&x0);
        let w1_tr = WorldTranslation::at(&x1);
        assert_eq!(
            WorldTranslation::blend(false, w0_tr, w1_tr)
                .base()
                .log()
                .phi
                .0
                .map(f64::to_bits),
            x1.log().phi.0.map(f64::to_bits)
        );
        let s0 = S2Chart::at(&S2::from_vec_normalized(Vector([0.0, 0.0, 1.0])));
        let s1 = S2Chart::at(&S2::from_vec_normalized(Vector([0.0, 1.0, 0.0])));
        assert_eq!(
            S2Chart::blend(true, s0, s1)
                .base()
                .vec()
                .0
                .map(f64::to_bits),
            s0.base().vec().0.map(f64::to_bits)
        );
        assert_eq!(
            S2Chart::blend(false, s0, s1)
                .base()
                .vec()
                .0
                .map(f64::to_bits),
            s1.base().vec().0.map(f64::to_bits)
        );
        let g0 = Gaussian::<SE3<f64>, Right, 6>::new(x0, Matrix::identity());
        let g1 = Gaussian::<SE3<f64>, Right, 6>::new(x1, Matrix::identity().scale(2.0));
        assert_eq!(
            Gaussian::blend(true, g0, g1).cov().get(0, 0).to_bits(),
            1.0_f64.to_bits()
        );
        assert_eq!(
            Gaussian::blend(false, g0, g1).cov().get(0, 0).to_bits(),
            2.0_f64.to_bits()
        );
        let w0 = g0.whitener().0;
        let w1 = g1.whitener().0;
        let p = SE3::identity();
        assert_eq!(
            crate::Whitener::blend(true, w0, w1)
                .mahalanobis_sq(&p)
                .to_bits(),
            w0.mahalanobis_sq(&p).to_bits()
        );
        let rc = RightChart::blend(true, RightChart::at(&x0), RightChart::at(&x1));
        assert_eq!(
            rc.base().log().phi.0.map(f64::to_bits),
            x0.log().phi.0.map(f64::to_bits)
        );
        let lc = LeftChart::blend(true, LeftChart::at(&x0), LeftChart::at(&x1));
        assert_eq!(
            lc.base().log().phi.0.map(f64::to_bits),
            x0.log().phi.0.map(f64::to_bits)
        );
        let lf = Lifted::blend(
            true,
            <Lifted<Decoupled<f64>> as Chart>::at(&WithChart::new(x0)),
            <Lifted<Decoupled<f64>> as Chart>::at(&WithChart::new(x1)),
        );
        assert_eq!(
            lf.base().0.log().phi.0.map(f64::to_bits),
            x0.log().phi.0.map(f64::to_bits)
        );
        let pc = <Product<SE3<f64>, S2<f64>> as Manifold>::Chart::blend(
            true,
            <Product<SE3<f64>, S2<f64>> as Manifold>::Chart::at(&Product(x0, s0.base())),
            <Product<SE3<f64>, S2<f64>> as Manifold>::Chart::at(&Product(x1, s1.base())),
        );
        assert_eq!(
            pc.base().0.log().phi.0.map(f64::to_bits),
            x0.log().phi.0.map(f64::to_bits)
        );
    }
}

proptest::proptest! {
    /// `0125`: a product of vector spaces is one, bit for bit; one non-vector factor is not.
    #[test]
    fn a_product_of_vector_spaces_is_one_bit_for_bit(
        a in crate::laws::sample::<5>(),
        b in crate::laws::sample::<5>(),
    ) {
        type V<S> = Product<Rn<S, 2>, Rn<S, 3>>;
        crate::laws::vector_space_identities::<f64, V<f64>>(&a, &b);
        let (a32, b32) = (a.map(|x| x as f32), b.map(|x| x as f32));
        crate::laws::vector_space_identities::<f32, V<f32>>(&a32, &b32);
    }
}

#[test]
fn only_rn_and_its_products_are_vector_spaces() {
    use crate::{SEn3, Sim3, SO3};
    const { assert!(<Rn<f64, 3> as LieGroup>::VECTOR_SPACE) };
    const { assert!(<Product<Rn<f64, 1>, Rn<f64, 2>> as LieGroup>::VECTOR_SPACE) };
    const { assert!(!<SO3<f64> as LieGroup>::VECTOR_SPACE) };
    const { assert!(!<SEn3<f64, 1> as LieGroup>::VECTOR_SPACE) };
    const { assert!(!<Sim3<f64> as LieGroup>::VECTOR_SPACE) };
    const { assert!(!<Heis<f64> as LieGroup>::VECTOR_SPACE) };
    const { assert!(!<Product<SO3<f64>, Rn<f64, 3>> as LieGroup>::VECTOR_SPACE) };
    const { assert!(!<Product<Rn<f64, 3>, Heis<f64>> as LieGroup>::VECTOR_SPACE) };
}
