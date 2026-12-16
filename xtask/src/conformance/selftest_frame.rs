//! The `0123` half of `--self-test` (`docs/PHASE1.md` §10): decision 6's three seeded defects over
//! `so3_from_x_z`, planted in the seeded evaluator (`seeded::frame`, §23 written out), against that
//! evaluator clean.
//!
//! - The clean evaluator must read finite on every stratum, at both precisions; its maxima are
//!   printed first.
//! - Each defect must read more than [`FACTOR`](super::selftest::FACTOR) times the clean maximum (at least 1) on the strata
//!   it is judged on ([`Planted::judged`]): `ŷ = x̂ × ẑ` on every `psi:*` and `scale:*` stratum, the
//!   single projection on `psi:1e-8` (`psi:1e-6@f32`), `c = z × x̂` on `exact:parallel`. The other
//!   strata are printed and not judged.

use std::path::Path;

use super::selftest::{check_planted, PlantedSpec, Report};
use crate::seeded::frame::{Frame, Planted};
use crate::shipped::frame::IDS;

pub(super) fn check(dir: &Path) -> Result<Report, String> {
    check_planted(
        dir,
        "0123: the clean seeded frame, max u per stratum",
        IDS[0],
        "seeded:frame",
        || Box::new(Frame(None)),
        &Planted::ALL,
        &PlantedSpec {
            name: Planted::name,
            judged: |p, s| p.judged(s),
            subject: |p| Box::new(Frame(Some(p))),
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::conformance::corpus_dir;

    #[test]
    fn the_three_frame_defects_are_detected_and_the_clean_frame_is_finite() -> Result<(), String> {
        let report = check(&corpus_dir()?)?;
        assert!(
            report.failures.is_empty(),
            "{:?}\n{}",
            report.failures,
            report.text
        );
        Ok(())
    }
}
