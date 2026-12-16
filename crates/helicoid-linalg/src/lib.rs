//! The leaf of the `helicoid` workspace: the scalar model and fixed-size linear algebra — `no_std`,
//! no `alloc`, `#![forbid(unsafe_code)]`.
//!
//! Provides the [`Real`]/[`Mask`]/[`Blend`] scalar model (`f64`, `f32`, and forward-mode [`Dual`]
//! numbers), column-major fixed-size [`Vector`], [`Point`] and [`Matrix`], [`Strided`] views, and
//! small dense decompositions (`chol`, `solve_cubic`, `eig3`, `eig_sym` for `4 <= N <= 64`,
//! `svd3`, `nearest_rotation`, `rq3`/`lq3`). Every transcendental routes through `libm` except
//! `atan2`, which uses the portable kernel in [`math`]. See `docs/API.md` and `docs/PHASE2.md` §0.0
//! for the full surface and status.
//!
//! # Conventions and interop
//!
//! Numeric code is written once, generic over `S: Real` (which deliberately omits `PartialOrd`);
//! comparisons return `S::Mask` and control flow goes through [`Real::branch`] and [`Real::select`].
//!
//! The optional feature `mint` (off by default) adds `From`/`Into` between [`Vector`]/[`Point`]/
//! [`Matrix`] and the `mint` types for `f32` and `f64`; `Point` converts at `N` = 2 and 3 only
//! (`mint` has no 4-D point).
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
