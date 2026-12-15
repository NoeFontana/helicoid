//! `SO3::from_x_axis_z_hint` (`NUMERICS.md` §23, `docs/maths/so3.md` SO.16–SO.17, `0123`): its
//! laws, its mask and its degenerate arms, and its orthonormality across `ψ`.

use crate::laws::{
    frame_axes, frame_equivariance, frame_scaling, sample, tangent, unit, within, Rng, Sample,
};
use crate::so3::frame::frame;
use crate::{Left, LieGroup, Right, Side, SO3};
use helicoid_linalg::{Dual, Mask, Real, Vec3, Vector};
use proptest::prelude::*;
use std::vec::Vec;

fn vec3<S: Sample>(v: [f64; 3]) -> Vec3<S> {
    Vector(v.map(S::constant))
}

fn f64s<S: Real>(v: Vec3<S>) -> [f64; 3] {
    v.0.map(S::value_f64)
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit3(v: [f64; 3]) -> [f64; 3] {
    let n = dot(v, v).sqrt();
    v.map(|e| e / n)
}

// Double-double arithmetic without a fused multiply-add (Dekker, Knuth), so that a Gram matrix of
// binary64 columns is read to `u²` and an orthonormality figure in `u` is the frame's, not the
// check's.
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bb = s - a;
    (s, (a - (s - bb)) + (b - bb))
}

fn split(a: f64) -> (f64, f64) {
    let c = 134_217_729.0 * a;
    let hi = c - (c - a);
    (hi, a - hi)
}

fn two_prod(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    let ((ah, al), (bh, bl)) = (split(a), split(b));
    (p, ((ah * bh - p) + ah * bl + al * bh) + al * bl)
}

/// `‖CᵀC − I‖_F / u` of the columns `c`, each Gram entry to `u²`.
fn orthonormality<S: Real>(c: [[f64; 3]; 3]) -> f64 {
    let mut s = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            let (mut hi, mut lo) = (if i == j { -1.0 } else { 0.0 }, 0.0);
            for k in 0..3 {
                let (p, e) = two_prod(c[i][k], c[j][k]);
                let (h, l) = two_sum(hi, p);
                hi = h;
                lo += l + e;
            }
            let g = hi + lo;
            s += g * g;
        }
    }
    s.sqrt() / unit::<S>()
}

/// `(x, z)`: `x` a direction of the stream times a length in `[0.5, 2]`, and `z` at the angle
/// `psi` from it before rounding, times another; formed in `f64` and rounded to `S`.
fn at_angle<S: Sample>(rng: &mut Rng, psi: f64) -> ([f64; 3], [f64; 3]) {
    let xh = unit3(rng.arr::<3>());
    // `r` less its component along `x̂`, twice.
    let o = unit3(cross(cross(xh, rng.arr::<3>()), xh));
    let o = unit3(core::array::from_fn(|i| o[i] - dot(o, xh) * xh[i]));
    let (lx, lz) = (1.25 + 0.75 * rng.unif(), 1.25 + 0.75 * rng.unif());
    let (s, c) = psi.sin_cos();
    let x = xh.map(|e| e * lx);
    let z: [f64; 3] = core::array::from_fn(|i| (c * xh[i] + s * o[i]) * lz);
    let round = |v: [f64; 3]| v.map(|e| S::constant(e).value_f64());
    (round(x), round(z))
}

/// The algorithm of `0123` decision 2 run through a scratch binary64 transcription (Python floats,
/// which are IEEE without a fused multiply-add): `(x, z, [x̂ ŷ ẑ], sin ψ, q)` as bits, `q` as
/// `[w, x, y, z]`. The kernel must be it to the bit, on every operation order the record fixes.
type Scratch = ([u64; 3], [u64; 3], [u64; 9], u64, [u64; 4]);

const SCRATCH: [Scratch; 8] = [
    (
        [0x3FF0000000000000, 0x4000000000000000, 0x4008000000000000],
        [0x3FE0000000000000, 0xBFF0000000000000, 0x4010000000000000],
        [
            0x3FD11ACEE560242A,
            0x3FE11ACEE560242A,
            0x3FE9A8365810363F,
            0xBFEEB99EC614C571,
            0x3FCBEE9056FB9C39,
            0x3FC6587378C949C6,
            0xBFB4E6FDF33CF032,
            0xBFEA20BD700C2C3D,
            0x3FE24A1E34D5522B,
        ],
        0x3FE79738F756F7C5,
        [
            0x3FE6F29F31C07271,
            0x3FD61CC26834AB89,
            0xBFD3B5F5B20AE972,
            0x3FE0ACA16117FA57,
        ],
    ),
    (
        [0x3FD3333333333333, 0xBFE6666666666666, 0x3FC999999999999A],
        [0x3FD3D70A3D70A3D7, 0xBFE6147AE147AE14, 0x3FCAE147AE147AE1],
        [
            0x3FD8624F6C0A4DBB,
            0xBFEC72B1FE0C055A,
            0x3FD0418A4806DE7D,
            0x3FE559153CFD5CF4,
            0x3FB2F9D9FD52FD2A,
            0xBFE7B8507CA7BCAA,
            0x3FE47C0E53818E0B,
            0x3FDCEB5F84F322DA,
            0x3FE3E1D1AB6727ED,
        ],
        0x3F9659279709E1C4,
        [
            0x3FE70E4780C0DCDC,
            0xBFDA7EDB051DB5B9,
            0x3FC1267225E884A1,
            0xBFE147485DCD2FAE,
        ],
    ),
    (
        [0x5F138D352E5096AF, 0x5EF7763FD12D819F, 0xDF238D352E5096AF],
        [0x20CA2FE76A3F9475, 0x2094F31F8832DD2A, 0x20E3A3ED8FAFAF58],
        [
            0x3FDC5E1490024F58,
            0x3FC1053F899AFC68,
            0xBFEC5E1490024F58,
            0xBFCB7B397EB8FABF,
            0x3FEF3A92CA2F4B7C,
            0x3FA3FC86E7CC5946,
            0x3FEBD9964C7E3235,
            0x3FC625A6DA9A4D97,
            0x3FDD82CF9CE35E6E,
        ],
        0x3FE6F804A656882C,
        [
            0x3FEB27722168530B,
            0xBFA4360D3C4840D1,
            0x3FE090002B6870F3,
            0x3FBA38C93A5C5D9A,
        ],
    ),
    (
        [0x4000000000000000, 0x3E112E0BE826D695, 0x0000000000000000],
        [0x4000000000000000, 0x0000000000000000, 0x3E112E0BE826D695],
        [
            0x3FF0000000000000,
            0x3E012E0BE826D695,
            0x0000000000000000,
            0xBDF84BC6EB0AA98A,
            0x3FE6A09E667F3BCC,
            0x3FE6A09E667F3BCC,
            0x3DF84BC6EB0AA98A,
            0xBFE6A09E667F3BCC,
            0x3FE6A09E667F3BCC,
        ],
        0x3E084BC6EB0AA98B,
        [
            0x3FED906BCF328D46,
            0x3FD87DE2A6AEA963,
            0x3DDA4C3CF6A1669B,
            0x3DEFBE87C259649F,
        ],
    ),
    (
        [0xBFD0000000000000, 0x3FF8000000000000, 0x3FC0000000000000],
        [0x3FF8000000000000, 0xBFD0000000000000, 0x401C000000000000],
        [
            0xBFC4F8EB16A5984A,
            0x3FEF7560A1F8646F,
            0x3FB4F8EB16A5984A,
            0xBFEED5C0C770CE2E,
            0xBFC6B10D7CBD5D3D,
            0x3FC99E9B9D59ED64,
            0x3FCB0B85703F0C65,
            0xBFA7A07C8540BACB,
            0x3FEF3E201C10124C,
        ],
        0x3FEFFF76D8E23A98,
        [
            0x3FE475C5A30D7FBF,
            0x3FB8A7680ABD0D51,
            0x3FA9E5FE71358AA6,
            0x3FE85B6C3F6CDD6D,
        ],
    ),
    (
        [0xBFFCA61325DBCC14, 0xBFFA6B8891D92D66, 0xBFD7BF00F7786428],
        [0xBFF91B70794ABEAC, 0x3FF9AD3E0EFFA4A4, 0xBFFD8EE3ECF78DAA],
        [
            0xBFE74171873F1BDD,
            0xBFE5724E50278AAD,
            0xBFC346A35E3CEDA2,
            0xBFE0677616672C31,
            0x3FD886CFF33AB69C,
            0x3FE8963EAD23D930,
            0xBFDD434D33DEFCDA,
            0x3FE456AE81F4D920,
            0xBFE3E8056122204D,
        ],
        0x3FEFC6C13FFBCB9E,
        [
            0xBFB7BF08CA4E4406,
            0xBFD6E652F93A181D,
            0x3FEA723B0BEAF132,
            0x3FDB2E140B27B43D,
        ],
    ),
    (
        [0x3FC28912E3FD07A0, 0xBFE57A8BBA8C172C, 0x3FF68896506A4B6A],
        [0xBFF5C8175EEB6700, 0xBFE4D615A7064CB4, 0xBFE54628E4C5E0F0],
        [
            0x3FB7A8F0D1788B90,
            0xBFDB6AB97C37A884,
            0x3FECC36C8CEC14B0,
            0xBFE1887D5B02042A,
            0x3FE76B90EAF1D1E0,
            0x3FD9EDECC76AAAE7,
            0xBFEA9AF4480764FC,
            0xBFE0F53F4C2B5A9A,
            0xBFC562CC797814C5,
        ],
        0x3FEED0D675954CF3,
        [
            0xBFE498E9D1659636,
            0xBFD73E73C51F04E1,
            0x3FE581546967655F,
            0xBFA7C4B0CCF9211B,
        ],
    ),
    (
        [0xBFF04F3E5EB095C4, 0xBFFFE4A130C0B496, 0xBFD0503AC73EC470],
        [0xBFFA648A58F890AA, 0x3FD8FC474C1541A0, 0xBFFB8722C7F27E4E],
        [
            0xBFDCF3C9DE4A9EC4,
            0xBFEC4ED2DA4584F5,
            0xBFBCF589EFFDEE6B,
            0xBFE56934CAA97642,
            0x3FD02DC798DC87F0,
            0x3FE65D1716AD3BED,
            0xBFE2DE47495D2040,
            0x3FD913EA2D5F2A4F,
            0xBFE6999FCCD0A51C,
        ],
        0x3FEF031B59ED296E,
        [
            0xBFC3A38DBF783718,
            0xBFE002359D41C849,
            0x3FE8D8957E252551,
            0x3FD679DDFB05F32D,
        ],
    ),
];

#[test]
fn the_kernel_is_the_scratch_transcription_to_the_bit() {
    for (x, z, cols, sin, q) in SCRATCH {
        let (x, z) = (Vector(x.map(f64::from_bits)), Vector(z.map(f64::from_bits)));
        let f = frame(x, z);
        assert!(f.valid);
        let got: Vec<u64> = f.cols.iter().flat_map(|c| c.0.map(f64::to_bits)).collect();
        assert_eq!(got, cols, "x {x:?}");
        assert_eq!(f.sin.to_bits(), sin, "x {x:?}");
        let r = SO3::from_x_axis_z_hint(x, z).0.quat();
        assert_eq!([r.w, r.x, r.y, r.z].map(f64::to_bits), q, "x {x:?}");
    }
}

/// Every pair `z = k x` exactly in `S` clears the mask (SO.16(a)), with a power-of-two `k` and a
/// general one, and keeps `x̂` with `sin ψ = 0`. The integer mantissas keep `k x` exact: at most
/// `2^50` (`f64`) and `2^23` (`f32`).
fn exactly_parallel_clears<S: Sample>(seed: u64, bits: (u32, u32), exp: (i32, i32)) -> f64 {
    let mut rng = Rng(seed);
    let mut int = |b: u32| ((rng.next() >> 11) % (1 << b)) as f64;
    let mut drawn = Vec::new();
    for _ in 0..20_000 {
        drawn.push((
            int(bits.0),
            int(bits.0),
            int(bits.0),
            int(bits.1),
            int(8),
            int(8),
        ));
    }
    let mut rng = Rng(seed ^ 0x5555);
    let mut worst = 0.0_f64;
    for (i, (a0, a1, a2, b, e, f)) in drawn.into_iter().enumerate() {
        let sign = |v: f64, r: &mut Rng| if r.next() & 1 == 0 { v } else { -v };
        let p2 = |e: f64, span: i32| 2_f64.powi((e as i32) % (2 * span + 1) - span);
        let x = [a0, a1, a2].map(|a| sign(a, &mut rng) * p2(e, exp.0));
        let k = match i % 2 {
            0 => sign(1.0, &mut rng) * p2(f, 5),
            _ => sign(b + 1.0, &mut rng) * p2(f, exp.1),
        };
        let z = x.map(|v| v * k);
        let (xs, zs) = (vec3::<S>(x), vec3::<S>(z));
        // The inputs are exact in `S`, and so is `k x`.
        let bits = |v: [f64; 3]| v.map(f64::to_bits);
        assert!(
            bits(f64s(xs)) == bits(x) && bits(f64s(zs)) == bits(z),
            "{x:?} {k}"
        );
        let (r, sin, valid) = SO3::from_x_axis_z_hint(xs, zs);
        assert!(!valid.any(), "{x:?} {k}");
        assert_eq!(sin.value_f64().to_bits(), 0, "{x:?} {k}");
        if x.iter().any(|&v| v.abs() > 0.0) {
            let ex = f64s(r.to_matrix().col(0));
            let angle = dot(cross(ex, x), cross(ex, x)).sqrt() / dot(x, x).sqrt();
            assert!(dot(ex, x) > 0.0, "{x:?} {k}");
            worst = worst.max(angle / unit::<S>());
        }
    }
    worst
}

/// Measured worst angle of `R e_x` from `x` over the 20 000 draws, read on `R(q)` and so through
/// the frame's quaternion and `to_matrix`: `f64` 3.91 `u`, `f32` 3.89 `u`; the bound is twice the
/// larger, rounded up.
#[test]
fn exactly_parallel_inputs_clear_the_mask() {
    let worst = parallel_worst::<f64>().max(parallel_worst::<f32>());
    assert!(worst <= PARALLEL_AXIS, "{worst} u");
}

const PARALLEL_AXIS: f64 = 8.0;

fn parallel_worst<S: Sample>() -> f64 {
    match S::PRECISION {
        helicoid_linalg::Precision::F64 => {
            exactly_parallel_clears::<S>(0x0123_0001, (20, 30), (40, 30))
        }
        helicoid_linalg::Precision::F32 => {
            exactly_parallel_clears::<S>(0x0123_0002, (10, 13), (20, 10))
        }
    }
}

fn zero_x_is_the_identity<S: Sample>() {
    for z in [[0.0; 3], [-0.0; 3], [0.5, -2.0, 3.0], [0.0, 0.0, 1e-30]] {
        for x in [[0.0; 3], [-0.0, 0.0, -0.0]] {
            let (r, sin, valid) = SO3::<S>::from_x_axis_z_hint(vec3(x), vec3(z));
            let q = r.quat();
            assert!(!valid.any());
            assert_eq!(
                [q.w, q.x, q.y, q.z, sin].map(|v| v.value_f64().to_bits()),
                [1.0, 0.0, 0.0, 0.0, 0.0].map(f64::to_bits),
                "x {x:?} z {z:?}"
            );
        }
    }
}

#[test]
fn a_zero_axis_gives_the_identity() {
    zero_x_is_the_identity::<f64>();
    zero_x_is_the_identity::<f32>();
}

/// `z = 0` keeps `x̂` and takes `(ŷ, ẑ)` from `S2Chart`'s basis at it, bit for bit.
fn zero_hint_keeps_the_axis<S: Sample>() {
    for x in [
        [1.0, 2.0, -3.0],
        [0.0, 0.0, -2.0],
        [1e-30, 0.0, 0.0],
        [-0.5, 0.25, 0.125],
    ] {
        let f = frame::<S>(vec3(x), vec3([0.0; 3]));
        assert!(!f.valid.any());
        assert_eq!(f.sin.value_f64().to_bits(), 0);
        let (b1, b2) = crate::s2::basis(f.cols[0]);
        for (got, want) in [(f.cols[1], b1), (f.cols[2], b2)] {
            assert_eq!(f64s(got).map(f64::to_bits), f64s(want).map(f64::to_bits));
        }
        let cols = f.cols.map(f64s);
        assert!(orthonormality::<S>(cols) <= 4.0, "{x:?}");
        let xh = unit3(x);
        assert!(dot(cross(cols[0], cols[1]), cols[2]) > 0.0);
        assert!(dot(cross(cols[0], xh), cross(cols[0], xh)).sqrt() <= 2.0 * unit::<S>());
    }
}

#[test]
fn a_zero_hint_keeps_the_axis() {
    zero_hint_keeps_the_axis::<f64>();
    zero_hint_keeps_the_axis::<f32>();
}

/// A NaN or an infinity in any of the six inputs gives a NaN rotation and sine and a clear mask.
fn non_finite_is_nan<S: Sample>() {
    let (x, z) = ([1.0, -2.0, 0.5], [0.25, 1.0, 3.0]);
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for i in 0..6 {
            let (mut x, mut z) = (x, z);
            match i < 3 {
                true => x[i] = bad,
                false => z[i - 3] = bad,
            }
            let (r, sin, valid) = SO3::<S>::from_x_axis_z_hint(vec3(x), vec3(z));
            let q = r.quat();
            assert!(!valid.any(), "{bad} at {i}");
            assert!(
                [q.w, q.x, q.y, q.z, sin]
                    .iter()
                    .all(|v| v.value_f64().is_nan()),
                "{bad} at {i}"
            );
        }
    }
}

#[test]
fn a_non_finite_input_is_nan() {
    non_finite_is_nan::<f64>();
    non_finite_is_nan::<f32>();
}

/// Every finite scale is reached: at `ψ = 0.7` the inputs scaled by `(kx, kz)` against the same
/// directions at unit scale, rotation by `‖⊖_R‖` and the sine, both in `u`. The scaled inputs are
/// rounded, so this is the frame's conditioning on one input rounding and not zero.
///
/// Measured worst over the 2 000 draws per scale, both errors and every scale: `f64` 4.78 `u`,
/// `f32` 5.03 `u`; the bound is twice the larger, rounded up.
fn every_scale_is_reached<S: Sample>(scales: &[(f64, f64)]) -> f64 {
    let mut worst = 0.0_f64;
    for &(kx, kz) in scales {
        let mut rng = Rng(0x0123_0003);
        for _ in 0..2_000 {
            let (x, z) = at_angle::<S>(&mut rng, 0.7);
            let (r, sin, valid) = SO3::<S>::from_x_axis_z_hint(vec3(x), vec3(z));
            let (xs, zs) = (vec3::<S>(x.map(|e| e * kx)), vec3::<S>(z.map(|e| e * kz)));
            let (rs, sins, valid_s) = SO3::<S>::from_x_axis_z_hint(xs, zs);
            assert!(valid.all() && valid_s.all(), "({kx}, {kz})");
            let q = rs.quat();
            assert!(
                [q.w, q.x, q.y, q.z, sins]
                    .iter()
                    .all(|v| v.value_f64().is_finite()),
                "({kx}, {kz})"
            );
            let d = f64s(rs.rminus(&r).phi);
            worst = worst
                .max(dot(d, d).sqrt() / unit::<S>())
                .max((sins.value_f64() - sin.value_f64()).abs() / unit::<S>());
        }
    }
    worst
}

const F64_SCALES: [(f64, f64); 8] = [
    (1e-150, 1.0),
    (1e150, 1.0),
    (1.0, 1e-150),
    (1.0, 1e150),
    (1e150, 1e150),
    (1e-150, 1e-150),
    (1e-300, 1e300),
    (1e300, 1e-300),
];

const F32_SCALES: [(f64, f64); 8] = [
    (1e-30, 1.0),
    (1e30, 1.0),
    (1.0, 1e-30),
    (1.0, 1e30),
    (1e30, 1e30),
    (1e-30, 1e-30),
    (1e-30, 1e30),
    (1e30, 1e-30),
];

#[test]
fn every_finite_scale_is_reached() {
    let worst =
        every_scale_is_reached::<f64>(&F64_SCALES).max(every_scale_is_reached::<f32>(&F32_SCALES));
    assert!(worst <= FRAME_SCALE, "{worst} u");
}

const FRAME_SCALE: f64 = 11.0;

/// The frame `[x̂ ŷ ẑ]` before its quaternion, orthonormal across `ψ`, its Gram matrix read to
/// `u²`, and the quaternion made of it, unit: `|‖q‖² − 1| / u`, also to `u²`, which
/// is all that separates `R(q)` from a rotation. The mask is set at every draw. The definition
/// evaluated as written reads `6.0e12 u` at `ψ = 1e-12` (`0123`'s *Context*).
fn orthonormal_across_psi<S: Sample>(psis: &[f64]) -> (f64, f64) {
    let (mut frame_worst, mut q_worst) = (0.0_f64, 0.0_f64);
    for &psi in psis {
        let mut rng = Rng(0x0123_0004);
        for _ in 0..2_000 {
            let (x, z) = at_angle::<S>(&mut rng, psi);
            let f = frame::<S>(vec3(x), vec3(z));
            let (r, _, valid) = SO3::<S>::from_x_axis_z_hint(vec3(x), vec3(z));
            assert!(f.valid.all() && valid.all(), "psi {psi}");
            let q = r.quat();
            let q = [q.w, q.x, q.y, q.z].map(S::value_f64);
            let (mut hi, mut lo) = (-1.0, 0.0);
            for v in q {
                let (p, e) = two_prod(v, v);
                let (h, l) = two_sum(hi, p);
                hi = h;
                lo += l + e;
            }
            frame_worst = frame_worst.max(orthonormality::<S>(f.cols.map(f64s)));
            q_worst = q_worst.max((hi + lo).abs() / unit::<S>());
        }
    }
    (frame_worst, q_worst)
}

const F64_PSI: [f64; 7] = [
    1e-12,
    1e-8,
    1e-4,
    1e-1,
    core::f64::consts::FRAC_PI_2,
    core::f64::consts::PI - 1e-4,
    core::f64::consts::PI - 1e-8,
];

const F32_PSI: [f64; 7] = [
    1e-6,
    1e-4,
    1e-2,
    1e-1,
    core::f64::consts::FRAC_PI_2,
    core::f64::consts::PI - 1e-2,
    core::f64::consts::PI - 1e-4,
];

/// Measured worst over 2 000 draws per `ψ`, frame / `|‖q‖² − 1|`: `f64` 9.67 / 1.42 `u`, `f32`
/// 8.69 / 1.65 `u` (`0123` read 7.33 and 7.62 on the frame over 400 draws per `ψ`, and 3.00 and
/// 3.37 on `q` through `SO3::from_matrix` before its amendment). The frame's bound is twice the
/// larger, rounded up; `q`'s is 1.5 times, so that it fails on the `from_matrix` quaternion.
#[test]
fn the_frame_is_orthonormal_at_every_angle() {
    let (a, b) = orthonormal_across_psi::<f64>(&F64_PSI);
    let (c, d) = orthonormal_across_psi::<f32>(&F32_PSI);
    assert!(a.max(c) <= FRAME_ORTHO, "{a} u, {c} u");
    assert!(b.max(d) <= QUAT_UNIT, "{b} u, {d} u");
}

const FRAME_ORTHO: f64 = 20.0;
const QUAT_UNIT: f64 = 2.5;

/// At `f32` the definition in `f64` on the stored inputs is a reference to well below `u`: each
/// product of two binary32 numbers is exact in binary64, and `ψ ≥ 1e-6` keeps the cancellation
/// at `2^-53 / 1e-6`. Against it, the forward error of the frame weighted by `sin ψ`, and the
/// error of `sin ψ`, in `u`.
fn f32_forward() -> (f64, f64) {
    let (mut fwd, mut sin) = (0.0_f64, 0.0_f64);
    for psi in F32_PSI {
        let mut rng = Rng(0x0123_0005);
        for _ in 0..2_000 {
            let (x, z) = at_angle::<f32>(&mut rng, psi);
            let f = frame::<f32>(vec3(x), vec3(z));
            let xh = unit3(x);
            let zh = unit3(core::array::from_fn(|i| z[i] - dot(z, xh) * xh[i]));
            let want = [xh, cross(zh, xh), zh];
            let sin_ref = dot(cross(x, z), cross(x, z)).sqrt() / (dot(x, x) * dot(z, z)).sqrt();
            let got = f.cols.map(f64s);
            let err: f64 = (0..9)
                .map(|i| (got[i / 3][i % 3] - want[i / 3][i % 3]).powi(2))
                .sum();
            fwd = fwd.max(err.sqrt() * sin_ref / unit::<f32>());
            sin = sin.max((f64::from(f.sin) - sin_ref).abs() / unit::<f32>());
        }
    }
    (fwd, sin)
}

/// Measured worst over 2 000 draws per `ψ`: 4.14 `u` (frame `× sin ψ`) and 0.81 `u` (`sin ψ`; the
/// quotient by `‖z'‖ n_x` it replaced read 4.00 at `ψ = π/2`); each bound is twice its figure,
/// rounded up.
#[test]
fn at_f32_the_frame_is_forward_stable() {
    let (fwd, sin) = f32_forward();
    assert!(fwd <= F32_FORWARD, "{fwd} u");
    assert!(sin <= F32_SINE, "{sin} u");
}

const F32_FORWARD: f64 = 9.0;
const F32_SINE: f64 = 2.0;

// The laws, `0123` decision 6, on `laws::sample`'s distribution. Bounds are twice the worst of
// 10^6 draws of `Rng::shaped` (the proptest's distribution), rounded up: equivariance `f64` 8.06
// / `f32` 8.27 `u`, `R e_x ∥ x` 5.06 / 4.88 `u` (read on `R(q)`, through the frame's quaternion
// and `to_matrix`).
const EQUIVARIANCE: f64 = 17.0;
const AXES: f64 = 11.0;

fn frame_laws<S: Sample>(
    x: &[f64; 3],
    z: &[f64; 3],
    t: &[f64; 3],
    jx: i32,
    jz: i32,
) -> Result<(), TestCaseError> {
    let q = SO3::<S>::exp(&tangent::<S, SO3<S>, 3>(t));
    let (x, z) = (vec3::<S>(*x), vec3::<S>(*z));
    within(frame_equivariance(q, x, z), EQUIVARIANCE)?;
    within(frame_axes(x, z), AXES)?;
    let k = |j: i32| S::constant(2_f64.powi(j));
    prop_assert!(frame_scaling(x, z, k(jx), k(jz)));
    Ok(())
}

proptest! {
    #[test]
    fn frame_laws_f64(
        x in sample::<3>(), z in sample::<3>(), t in sample::<3>(),
        jx in -20_i32..=20, jz in -20_i32..=20,
    ) {
        frame_laws::<f64>(&x, &z, &t, jx, jz)?;
    }

    #[test]
    fn frame_laws_f32(
        x in sample::<3>(), z in sample::<3>(), t in sample::<3>(),
        jx in -20_i32..=20, jz in -20_i32..=20,
    ) {
        frame_laws::<f32>(&x, &z, &t, jx, jz)?;
    }
}

fn laws_worst<S: Sample>() -> (f64, f64) {
    let mut rng = Rng(0x0123_0006);
    let (mut eq, mut ax) = (0.0_f64, 0.0_f64);
    for _ in 0..1_000_000 {
        let (x, z, t) = (rng.shaped::<3>(), rng.shaped::<3>(), rng.shaped::<3>());
        let q = SO3::<S>::exp(&tangent::<S, SO3<S>, 3>(&t));
        let (x, z) = (vec3::<S>(x), vec3::<S>(z));
        eq = crate::laws::worst(eq, frame_equivariance(q, x, z));
        ax = crate::laws::worst(ax, frame_axes(x, z));
    }
    (eq, ax)
}

#[test]
#[ignore = "measurement: prints the figures the bounds are recorded from"]
#[allow(clippy::print_stdout)]
fn measure_from_x_axis_z_hint() {
    std::println!(
        "parallel R e_x: f64 {} f32 {}",
        parallel_worst::<f64>(),
        parallel_worst::<f32>()
    );
    std::println!(
        "scale: f64 {} f32 {}",
        every_scale_is_reached::<f64>(&F64_SCALES),
        every_scale_is_reached::<f32>(&F32_SCALES)
    );
    std::println!(
        "orthonormality (frame, |q|^2-1): f64 {:?} f32 {:?}",
        orthonormal_across_psi::<f64>(&F64_PSI),
        orthonormal_across_psi::<f32>(&F32_PSI)
    );
    std::println!("f32 forward (fwd*sin, sin): {:?}", f32_forward());
    std::println!(
        "laws (equivariance, axes): f64 {:?} f32 {:?}",
        laws_worst::<f64>(),
        laws_worst::<f32>()
    );
}

// The Jacobians (`0123` decision 5, SO.17).

/// `[∂δ/∂x | ∂δ/∂z]`, `3 x 6`, row-major, from the closed forms.
fn closed<S: Real, Sd: Side>(x: Vec3<S>, z: Vec3<S>) -> [[f64; 6]; 3] {
    let (_, jx, jz, _, _) = SO3::from_x_axis_z_hint_jacobians::<Sd>(x, z);
    core::array::from_fn(|r| {
        core::array::from_fn(|c| match c < 3 {
            true => jx.get(r, c).value_f64(),
            false => jz.get(r, c - 3).value_f64(),
        })
    })
}

/// `[∂δ/∂x | ∂δ/∂z]` by `Dual<S, 6>` through the value function: `x`, `z` seeded, `δ` the
/// `rminus` (right) or `lminus` (left) of the moved rotation from the unmoved one.
fn by_dual<S: Real, Sd: Side>(x: Vec3<S>, z: Vec3<S>) -> [[f64; 6]; 3] {
    type D<S> = Dual<S, 6>;
    let seed =
        |v: Vec3<S>, at: usize| Vector(core::array::from_fn(|i| D::variable(v.0[i], at + i)));
    let lift = |v: Vec3<S>| Vector(v.0.map(D::constant));
    let (moved, _, _) = SO3::<D<S>>::from_x_axis_z_hint(seed(x, 0), seed(z, 3));
    let (base, _, _) = SO3::<D<S>>::from_x_axis_z_hint(lift(x), lift(z));
    let delta = match Sd::IS_RIGHT {
        true => moved.rminus(&base),
        false => moved.lminus(&base),
    };
    core::array::from_fn(|r| core::array::from_fn(|c| delta.phi.0[r].d[c].value_f64()))
}

/// The closed forms against [`by_dual`], both blocks scored relative to the Jacobian's size,
/// `‖ΔJ‖ ‖v‖ sin ψ / u` with `v` the block's input (`‖J‖ ‖v‖ sin ψ = 1`, SO.17): `(that, that
/// sin ψ)`, the second `0123` decision 6's `sin²ψ` weight.
fn dual_err<S: Real, Sd: Side>(x: Vec3<S>, z: Vec3<S>) -> (f64, f64) {
    let (a, b) = (closed::<S, Sd>(x, z), by_dual::<S, Sd>(x, z));
    let (_, sin, valid) = SO3::from_x_axis_z_hint(x, z);
    assert!(valid.all());
    let s = sin.value_f64();
    let block = |from: usize, v: Vec3<S>| {
        let d: f64 = (0..3)
            .flat_map(|r| (from..from + 3).map(move |c| (r, c)))
            .map(|(r, c)| (a[r][c] - b[r][c]).powi(2))
            .sum();
        let v = f64s(v);
        d.sqrt() * dot(v, v).sqrt() * s / unit::<S>()
    };
    let rel = crate::laws::worst(block(0, x), block(3, z));
    (rel, rel * s)
}

/// 20 000 draws uniform on `[-2, 2]³` each, and 500 per `ψ` of the orthonormality sweep, both
/// sides: the worst relative error where `sin ψ ≥ √u`, and the worst `sin ψ`-weighted one over all.
///
/// The two sides differentiate one rounded frame, so they differ at second order in its error,
/// `(u / sin ψ)²` relative, which passes `u` at `sin ψ ≈ √u`: at `ψ = 1e-12` the relative figure
/// reads `3.7e6 u` (`f64`), at `1e-6` `2.4e3 u` (`f32`). Above `√u` it stays a few `u`.
fn dual_worst<S: Sample>(psis: &[f64]) -> (f64, f64) {
    let mut rng = Rng(0x0123_0007);
    let (mut rel, mut weighted) = (0.0_f64, 0.0_f64);
    let mut both = |x: Vec3<S>, z: Vec3<S>| {
        let (_, sin, _) = SO3::from_x_axis_z_hint(x, z);
        for (r, w) in [dual_err::<S, Right>(x, z), dual_err::<S, Left>(x, z)] {
            weighted = crate::laws::worst(weighted, w);
            if sin.value_f64() >= unit::<S>().sqrt() {
                rel = crate::laws::worst(rel, r);
            }
        }
    };
    for _ in 0..20_000 {
        let (x, z) = (
            rng.arr::<3>().map(|v| 2.0 * v),
            rng.arr::<3>().map(|v| 2.0 * v),
        );
        both(vec3(x), vec3(z));
    }
    for &psi in psis {
        for _ in 0..500 {
            let (x, z) = at_angle::<S>(&mut rng, psi);
            both(vec3(x), vec3(z));
        }
    }
    (rel, weighted)
}

/// `NUMERICS.md` §14's row for the Jacobians: `Dual<S, 6>` through the value function and
/// `rminus` (`lminus` for the left), both sides, both precisions.
///
/// Measured worst, relative where `sin ψ ≥ √u` / weighted everywhere: `f64` 12.60 / 12.60 `u`,
/// `f32` 10.21 / 10.20 `u`, both at the uniform draws; each bound is twice the larger, rounded up.
#[test]
fn from_x_axis_z_hint_jacobians_match_dual() {
    let ((a, b), (c, d)) = (dual_worst::<f64>(&F64_PSI), dual_worst::<f32>(&F32_PSI));
    assert!(a.max(c) <= JAC_DUAL, "{a} u, {c} u");
    assert!(b.max(d) <= JAC_DUAL_WEIGHTED, "{b} u, {d} u");
}

const JAC_DUAL: f64 = 26.0;
const JAC_DUAL_WEIGHTED: f64 = 26.0;

/// The Jacobians' rotation, sine and mask are the value function's to the bit, both sides, on
/// valid and degenerate inputs alike; the Jacobians are zero on a finite degenerate input and NaN
/// on a non-finite one.
fn the_jacobians_share_the_value<S: Sample, Sd: Side>() {
    let mut rng = Rng(0x0123_0008);
    let mut cases: Vec<([f64; 3], [f64; 3])> =
        (0..200).map(|_| (rng.arr::<3>(), rng.arr::<3>())).collect();
    let degenerate = [
        ([0.0; 3], [1.0, 2.0, 3.0]),
        ([0.0; 3], [0.0; 3]),
        ([1.0, -2.0, 0.5], [0.0; 3]),
        ([1.0, -2.0, 0.5], [3.0, -6.0, 1.5]),
        ([0.0, 0.0, -3.0], [0.0, 0.0, 0.25]),
    ];
    let bad = [
        ([f64::NAN, 1.0, 0.0], [0.0, 0.0, 1.0]),
        ([1.0, 0.0, 0.0], [0.0, f64::INFINITY, 1.0]),
        ([1.0, f64::NEG_INFINITY, 0.0], [0.0; 3]),
        ([0.0; 3], [0.0, 0.0, f64::NAN]),
    ];
    cases.extend(degenerate);
    cases.extend(bad);
    for (i, (x, z)) in cases.into_iter().enumerate() {
        let (x, z) = (vec3::<S>(x), vec3::<S>(z));
        let (r, sin, valid) = SO3::from_x_axis_z_hint(x, z);
        let (rj, jx, jz, sinj, validj) = SO3::from_x_axis_z_hint_jacobians::<Sd>(x, z);
        let bits = |r: SO3<S>, s: S| {
            let q = r.quat();
            [q.w, q.x, q.y, q.z, s].map(|v| v.value_f64().to_bits())
        };
        assert_eq!(bits(r, sin), bits(rj, sinj), "{i}");
        assert_eq!(valid.all(), validj.all(), "{i}");
        let entries: Vec<f64> = (0..9)
            .flat_map(|k| [jx.get(k / 3, k % 3), jz.get(k / 3, k % 3)])
            .map(S::value_f64)
            .collect();
        let n = 200 + degenerate.len();
        if (200..n).contains(&i) {
            assert!(
                !valid.any() && entries.iter().all(|e| e.abs() <= 0.0),
                "{i}"
            );
        }
        if i >= n {
            assert!(!valid.any() && entries.iter().all(|e| e.is_nan()), "{i}");
        }
    }
}

#[test]
fn the_jacobians_share_the_value_and_vanish_where_it_is_degenerate() {
    the_jacobians_share_the_value::<f64, Right>();
    the_jacobians_share_the_value::<f64, Left>();
    the_jacobians_share_the_value::<f32, Right>();
    the_jacobians_share_the_value::<f32, Left>();
}

#[test]
#[ignore = "measurement: prints the figure `JAC_DUAL` is recorded from"]
#[allow(clippy::print_stdout)]
fn measure_from_x_axis_z_hint_jacobians() {
    std::println!(
        "dual (relative, weighted): f64 {:?} f32 {:?}",
        dual_worst::<f64>(&F64_PSI),
        dual_worst::<f32>(&F32_PSI)
    );
}
