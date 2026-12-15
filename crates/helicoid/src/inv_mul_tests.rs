//! `LieGroup::inv_mul` and `inv_mul_jacobians` (`0124`, `NUMERICS.md` §2.3's `X⁻¹Y` row): the
//! trait method is the inherent body to the bit where one exists, and the Jacobians match §14's
//! dense chain and `Dual`, on both sides, on every group that ships.
//!
//! The bounds are twice the worst of `measure_inv_mul` (`10⁶` `laws::Rng::shaped` pairs per group
//! and precision), rounded up, `0` where that is `0`.

use crate::laws::{self, Sample};
use crate::{LieGroup, Product, Rn, SEn3, Sim3, SO3};
use helicoid_linalg::{Dual, Real};
use proptest::prelude::*;
use std::vec::Vec;

type Se3<S> = SEn3<S, 1>;
type Se23<S> = SEn3<S, 2>;
type Rn3<S> = Rn<S, 3>;
type Se3So3<S> = Product<SEn3<S, 1>, SO3<S>>;

fn el<S: Sample, G: LieGroup<S>, const D: usize>(v: &[f64; D]) -> G {
    G::exp(&laws::tangent::<S, G, D>(v))
}

/// The bits of an `SEn3`'s quaternion and columns.
fn sen3_bits<S: Real, const N: usize>(g: &SEn3<S, N>) -> Vec<u64> {
    let (r, x) = g.parts();
    let q = r.quat();
    let mut out: Vec<u64> = [q.w, q.x, q.y, q.z]
        .iter()
        .map(|s| s.value_f64().to_bits())
        .collect();
    out.extend(x.iter().flat_map(|c| c.0.map(|s| s.value_f64().to_bits())));
    out
}

/// The bits of a `Sim3`'s quaternion, translation and log-scale.
fn sim3_bits<S: Real>(g: &Sim3<S>) -> Vec<u64> {
    let (r, t, sigma) = g.parts();
    let q = r.quat();
    [q.w, q.x, q.y, q.z, t.0[0], t.0[1], t.0[2], sigma]
        .iter()
        .map(|s| s.value_f64().to_bits())
        .collect()
}

/// `LieGroup::inv_mul` against the inherent `inv_mul` it delegates to, bit for bit, on `SE3`,
/// `SE23` and `Sim3`; and `Product`'s against its factors' side by side.
fn inherent<S: Sample>(a: &[f64; 9], b: &[f64; 9]) -> bool {
    let six = |v: &[f64; 9]| -> [f64; 6] { core::array::from_fn(|i| v[i]) };
    let seven = |v: &[f64; 9]| -> [f64; 7] { core::array::from_fn(|i| v[i]) };
    let (x1, y1): (Se3<S>, Se3<S>) = (el(&six(a)), el(&six(b)));
    let (x2, y2): (Se23<S>, Se23<S>) = (el(a), el(b));
    let (x3, y3): (Sim3<S>, Sim3<S>) = (el(&seven(a)), el(&seven(b)));
    let (x4, y4): (Se3So3<S>, Se3So3<S>) = (el(a), el(b));
    let (p, q) = (LieGroup::inv_mul(&x4, &y4), x4.parts());
    let so3 = |r: &SO3<S>| {
        let q = r.quat();
        [q.w, q.x, q.y, q.z].map(|s| s.value_f64().to_bits())
    };
    sen3_bits(&LieGroup::inv_mul(&x1, &y1)) == sen3_bits(&SEn3::inv_mul(&x1, &y1))
        && sen3_bits(&LieGroup::inv_mul(&x2, &y2)) == sen3_bits(&SEn3::inv_mul(&x2, &y2))
        && sim3_bits(&LieGroup::inv_mul(&x3, &y3)) == sim3_bits(&Sim3::inv_mul(&x3, &y3))
        && sen3_bits(p.parts().0) == sen3_bits(&SEn3::inv_mul(q.0, y4.parts().0))
        && so3(p.parts().1) == so3(&(y4.parts().1.inverse() * *q.1))
}

proptest! {
    #[test]
    fn inv_mul_is_the_inherent_body(a in laws::sample::<9>(), b in laws::sample::<9>()) {
        prop_assert!(inherent::<f64>(&a, &b));
        prop_assert!(inherent::<f32>(&a, &b));
    }
}

macro_rules! inv_mul_for {
    ($m:ident, $G:ident, $D:literal, $twin:expr, $dual:expr) => {
        mod $m {
            use super::*;
            /// `inv_mul_jacobians_match_reference`'s bound, in `u`, both precisions.
            const TWIN: f64 = $twin;
            /// `inv_mul_jacobians_match_dual`'s bound, in `u`.
            const DUAL: f64 = $dual;
            proptest! {
                #[test]
                fn inv_mul_jacobians_match_reference(
                    a in laws::sample::<$D>(),
                    b in laws::sample::<$D>(),
                ) {
                    laws::within(laws::inv_mul_jacobians_match_reference::<f64, $G<f64>, $D>(
                        &el(&a), &el(&b)), TWIN)?;
                    laws::within(laws::inv_mul_jacobians_match_reference::<f32, $G<f32>, $D>(
                        &el(&a), &el(&b)), TWIN)?;
                }
                #[test]
                fn inv_mul_jacobians_match_dual(
                    a in laws::sample::<$D>(),
                    b in laws::sample::<$D>(),
                ) {
                    laws::within(laws::inv_mul_jacobians_match_dual::<
                        f64, $G<Dual<f64, $D>>, $D>(&a, &b), DUAL)?;
                }
            }

            /// The worst of each law over `10⁶` seeded pairs, the figures the bounds are recorded
            /// from: `cargo nextest run -p helicoid --cargo-profile ndebug -- measure_inv_mul
            /// --ignored --no-capture`.
            #[test]
            #[ignore = "measurement: prints the figures the bounds are recorded from"]
            #[allow(clippy::print_stdout)]
            fn measure_inv_mul() {
                let mut rng = laws::Rng(0x0124_696E_765F_6D75);
                let mut w = [0.0_f64; 3];
                for _ in 0..1_000_000 {
                    let (a, b) = (rng.shaped::<$D>(), rng.shaped::<$D>());
                    let got = [
                        laws::inv_mul_jacobians_match_reference::<f64, $G<f64>, $D>(
                            &el(&a),
                            &el(&b),
                        ),
                        laws::inv_mul_jacobians_match_reference::<f32, $G<f32>, $D>(
                            &el(&a),
                            &el(&b),
                        ),
                        laws::inv_mul_jacobians_match_dual::<f64, $G<Dual<f64, $D>>, $D>(&a, &b),
                    ];
                    for (acc, v) in w.iter_mut().zip(got) {
                        *acc = laws::worst(*acc, v);
                    }
                }
                std::println!(
                    "{}: twin f64 {:.3} f32 {:.3}; dual {:.3} u",
                    stringify!($m),
                    w[0],
                    w[1],
                    w[2]
                );
            }
        }
    };
}

// Worst of `measure_inv_mul`, `twin f64 / f32; dual`, in `u`: SO3 5.881 / 6.048; 6.876, SE3
// 5.726 / 5.831; 7.756, SE23 5.608 / 5.664; 7.630, Sim3 5.805 / 5.240; 8.940, SE3×SO3
// 5.306 / 4.738; 7.511, R3 0 / 0; 0 (its rows are `±I`, and `Dual` differentiates a sum exactly).
inv_mul_for!(so3, SO3, 3, 13.0, 14.0);
inv_mul_for!(se3, Se3, 6, 12.0, 16.0);
inv_mul_for!(se23, Se23, 9, 12.0, 16.0);
inv_mul_for!(sim3, Sim3, 7, 12.0, 18.0);
inv_mul_for!(rn3, Rn3, 3, 0.0, 0.0);
inv_mul_for!(se3_so3, Se3So3, 9, 11.0, 16.0);
