//! The leaf of the `helicoid` workspace: the scalar model and fixed-size linear algebra.
//!
//! Implemented so far: the scalar model (`docs/PHASE2.md` §2), i.e. [`Mask`], [`Real`], [`Blend`]
//! and [`Precision`], with `f64` and `f32` as `Real` (mask `bool`, every transcendental through
//! `libm` but `atan2`, which is the portable [`math::atan2`]/[`math::atan2f`]), forward-mode [`Dual`] numbers (§3), also a `Real`, and the fixed-size [`Vector`],
//! [`Point`] and column-major [`Matrix`] with [`hat`]/[`vee`], [`Mat2::inverse_adj`], [`Mat3::inverse_adj`] and the
//! Cholesky factorization [`chol`] with [`solve_lower`]/[`solve_upper`]/[`chol_solve`] (§4), the
//! strided views [`Strided`]/[`StridedMut`] over caller memory (§5), and (§6) the real roots of a
//! cubic, [`solve_cubic`], the eigendecomposition of a symmetric 3x3 matrix, [`eig3`] (its
//! eigenvalues alone, [`eig3_values`]), and of a symmetric `N x N` one, `4 <= N <= 16`,
//! [`eig_sym`], and the singular value decomposition of a 3x3 matrix,
//! [`svd3`], with the nearest rotation, [`nearest_rotation`].
//!
//! The optional feature `mint` (off by default) adds `From`/`Into` between [`Vector`]/[`Point`]/
//! [`Matrix`] and the `mint` types, for `f32` and `f64` (§7); it is the only interop, so
//! nalgebra, glam and cgmath reach these types through `mint`. `mint` has no 4-D point, so
//! `Point` converts at `N` = 2 and 3 only.
//!
//! Numeric code is written once, generic over `S: Real`; a comparison yields `S::Mask` and control
//! flow goes through [`Real::branch`] and [`Real::select`].
//!
//! ```
//! use helicoid_linalg::Real;
//!
//! /// `sqrt(|x|)` with a branch that evaluates one arm for `f64`.
//! fn root<S: Real>(x: S) -> S {
//!     let neg = x.lt(S::zero());
//!     S::branch(neg, || (-x).sqrt(), || x.sqrt())
//! }
//! assert_eq!(root(-4.0_f64).value_f64().to_bits(), 2.0_f64.to_bits());
//! ```

#![no_std]
#![forbid(unsafe_code)]
#![deny(missing_docs)]

mod chol;
mod cubic;
mod dual;
mod eig3;
mod eig_sym;
mod float;
mod jacobi;
pub mod math;
mod matrix;
#[cfg(feature = "mint")]
mod mint;
mod point;
mod polar;
mod real;
mod rq3;
mod scale;
mod skew;
mod strided;
mod svd3;
mod tri;
mod vector;

pub use chol::{chol, chol_solve, solve_lower, solve_upper};
pub use cubic::solve_cubic;
pub use dual::Dual;
pub use eig3::{eig3, eig3_values};
pub use eig_sym::eig_sym;
pub use matrix::{Mat2, Mat3, Matrix};
pub use point::{Point, Point2, Point3};
pub use polar::nearest_rotation;
pub use real::{Blend, Mask, Precision, Real};
pub use rq3::{lq3, rq3};
pub use skew::{hat, vee};
pub use strided::{Strided, StridedMut};
pub use svd3::svd3;
pub use tri::{LowerTri3, UpperTri3};
pub use vector::{Vec2, Vec3, Vector};

/// The crate README, compiled as a doctest so its example cannot rot.
///
/// `cfg(doctest)`, so the module exists only while `cargo test --doc` is collecting: it is not in
/// the rustdoc front page (which is this file's own header) and not in the built library.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
mod readme {}

// `proptest` and the `format!` in its macros need `std`; the library itself stays `no_std`.
#[cfg(test)]
extern crate std;

#[cfg(test)]
mod chol_tests;
#[cfg(test)]
mod cubic_tests;
#[cfg(test)]
mod dual_tests;
#[cfg(test)]
mod eig3_tests;
#[cfg(test)]
mod eig_sym_tests;
#[cfg(test)]
mod linalg_tests;
#[cfg(test)]
mod math_tests;
#[cfg(all(test, feature = "mint"))]
mod mint_tests;
#[cfg(test)]
mod polar_tests;
#[cfg(test)]
mod rq3_tests;
#[cfg(test)]
mod sin_tests;
#[cfg(test)]
mod sqrt_tests;
#[cfg(test)]
mod svd3_tests;
#[cfg(test)]
mod tests;
