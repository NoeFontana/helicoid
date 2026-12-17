//! Uniform cumulative B-splines on Lie groups (`docs/PHASE7.md`, `docs/NUMERICS.md` §21).
//!
//! The caller hands over a window of `K` controls in its own storage, the segment parameter `u` and
//! `1/h`; it picks the segment from its own time, so nothing here compares a float or owns a time
//! type (`0114`). [`Segment`] forms the increments once per segment; [`Weights`] the basis at one
//! `u`; [`Segment::kinematics`] the value, body velocity, body acceleration and (`D = 3`, `0120`)
//! its derivative by Sommer et al.'s recursion, and [`JacSegment::kinematics_jacobians`] their
//! `O(K)` Jacobians on every control, either side, to the acceleration. Each group evaluates with
//! the [`Kernel`] its [`SplineGroup`] impl names (`0125`): [`Cumulative`] is the generic recursion,
//! [`Linear`] the weighted sum of Rⁿ's controls, and a [`Pair`] runs a product's factors side by
//! side, each with its own.
//!
//! Orders `K = 2..=6` ([`ValidOrder`]); every table is exact integers (`0115`).

#![no_std]
#![forbid(unsafe_code)]
#![deny(missing_docs)]

mod gram;
mod jacobian;
mod kernel;
mod order;
pub mod reference;
mod segment;
mod weights;

#[cfg(test)]
mod tests;

pub use gram::derivative_gram;
pub use jacobian::{ControlJacobians, JacSegment, SplineSide};
pub use kernel::{Cumulative, Kernel, Linear, Pair, SplineGroup};
pub use order::{Order, ValidOrder};
pub use segment::{Kinematics, Segment};
pub use weights::Weights;
