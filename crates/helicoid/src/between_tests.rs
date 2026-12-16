//! `LieGroup::{between, between_jacobians, mul_inv}` (`0124`, `0129`, `NUMERICS.md` §2.3's
//! `X⁻¹Y` row): `Product` delegates componentwise to the bit, `Sim3` and `SEn3` match the
//! quaternion half of `a⁻¹ * b` and `a * b⁻¹` to the bit, and `between_jacobians` matches §14's
//! dense chain and `Dual`, on both sides, on every group that ships.
//!
//! The bounds are twice the worst of `measure_between` (`10⁶` `laws::Rng::shaped` pairs per group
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

fn el<G: LieGroup, const D: usize>(v: &[f64; D]) -> G
where
    G::Scalar: Sample,
{
    G::exp(&laws::tangent::<G, D>(v))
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

/// `Product::{between, mul_inv}` delegate componentwise to the bit, and `SO3::between` equals
/// `a.inverse() * *b` to the bit.
fn delegation<S: Sample>(a: &[f64; 9], b: &[f64; 9]) -> bool {
    let (x4, y4): (Se3So3<S>, Se3So3<S>) = (el(a), el(b));
    let (xa, xb) = x4.parts();
    let (ya, yb) = y4.parts();
    let btw = Se3So3::<S>::between(&x4, &y4);
    let minv = x4.mul_inv(&y4);
    let so3 = |r: &SO3<S>| {
        let q = r.quat();
        [q.w, q.x, q.y, q.z].map(|s| s.value_f64().to_bits())
    };
    sen3_bits(btw.parts().0) == sen3_bits(&Se3::between(xa, ya))
        && so3(btw.parts().1) == so3(&SO3::between(xb, yb))
        && so3(&SO3::between(xb, yb)) == so3(&(xb.inverse() * *yb))
        && sen3_bits(minv.parts().0) == sen3_bits(&xa.mul_inv(ya))
        && so3(minv.parts().1) == so3(&xb.mul_inv(yb))
}

proptest! {
    #[test]
    fn product_and_default_between_delegate_to_the_bit(
        a in laws::sample::<9>(),
        b in laws::sample::<9>(),
    ) {
        prop_assert!(delegation::<f64>(&a, &b));
        prop_assert!(delegation::<f32>(&a, &b));
    }
}

macro_rules! between_for {
    ($m:ident, $G:ident, $D:literal, $twin:expr, $dual:expr) => {
        mod $m {
            use super::*;
            /// `between_jacobians_match_reference`'s bound, in `u`, both precisions.
            const TWIN: f64 = $twin;
            /// `between_jacobians_match_dual`'s bound, in `u`.
            const DUAL: f64 = $dual;
            proptest! {
                #[test]
                fn between_jacobians_match_reference(
                    a in laws::sample::<$D>(),
                    b in laws::sample::<$D>(),
                ) {
                    laws::within(laws::between_jacobians_match_reference::<$G<f64>, $D>(
                        &el(&a), &el(&b)), TWIN)?;
                    laws::within(laws::between_jacobians_match_reference::<$G<f32>, $D>(
                        &el(&a), &el(&b)), TWIN)?;
                }
                #[test]
                fn between_jacobians_match_dual(
                    a in laws::sample::<$D>(),
                    b in laws::sample::<$D>(),
                ) {
                    laws::within(laws::between_jacobians_match_dual::<
                        f64, $G<Dual<f64, $D>>, $D>(&a, &b), DUAL)?;
                }
            }

            /// The worst of each law over `10⁶` seeded pairs, the figures the bounds are recorded
            /// from: `cargo nextest run -p helicoid --cargo-profile ndebug -- measure_between
            /// --ignored --no-capture`.
            #[test]
            #[ignore = "measurement: prints the figures the bounds are recorded from"]
            #[allow(clippy::print_stdout)]
            fn measure_between() {
                let mut rng = laws::Rng(0x0124_696E_765F_6D75);
                let mut w = [0.0_f64; 3];
                for _ in 0..1_000_000 {
                    let (a, b) = (rng.shaped::<$D>(), rng.shaped::<$D>());
                    let got = [
                        laws::between_jacobians_match_reference::<$G<f64>, $D>(&el(&a), &el(&b)),
                        laws::between_jacobians_match_reference::<$G<f32>, $D>(&el(&a), &el(&b)),
                        laws::between_jacobians_match_dual::<f64, $G<Dual<f64, $D>>, $D>(&a, &b),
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

// Worst of `measure_between`, `twin f64 / f32; dual`, in `u`: SO3 5.881 / 6.048; 6.876, SE3
// 5.726 / 5.831; 7.756, SE23 5.608 / 5.664; 7.630, Sim3 5.805 / 5.240; 8.940, SE3×SO3
// 5.306 / 4.738; 7.511, R3 0 / 0; 0 (its rows are `±I`, and `Dual` differentiates a sum exactly).
between_for!(so3, SO3, 3, 13.0, 14.0);
between_for!(se3, Se3, 6, 12.0, 16.0);
between_for!(se23, Se23, 9, 12.0, 16.0);
between_for!(sim3, Sim3, 7, 12.0, 18.0);
between_for!(rn3, Rn3, 3, 0.0, 0.0);
between_for!(se3_so3, Se3So3, 9, 11.0, 16.0);
