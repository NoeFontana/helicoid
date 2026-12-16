//! The `0122` half of `--self-test` (`docs/PHASE1.md` §10): decision 6's two seeded defects over
//! `so3_chordal_mean`, planted in the seeded evaluator (`seeded::chordal`, the twin's
//! composition), against that evaluator clean.
//!
//! - The clean evaluator must read finite on every stratum, at both precisions; its maxima are
//!   printed first.
//! - Each defect must read more than [`FACTOR`](super::selftest::FACTOR) times the clean maximum (at least 1) on its
//!   stratum, at both precisions: the conditioning without `d` on `det:neg`, the summed quaternions
//!   on `qsign`. Its other strata are printed and not judged.

use std::path::Path;

use super::corpus::F32_SUFFIX;
use super::selftest::{check_planted, PlantedSpec, Report};
use crate::seeded::chordal::{Chordal, Planted, ID};

pub(super) fn check(dir: &Path) -> Result<Report, String> {
    check_planted(
        dir,
        "0122: the clean seeded chordal mean, max u per stratum",
        ID,
        "seeded:chordal",
        || Box::new(Chordal(None)),
        &Planted::ALL,
        &PlantedSpec {
            name: Planted::name,
            judged: |p, s| s.trim_end_matches(F32_SUFFIX) == p.site(),
            subject: |p| Box::new(Chordal(Some(p))),
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::conformance::corpus_dir;

    #[test]
    fn both_chordal_defects_are_detected_and_the_clean_mean_is_finite() -> Result<(), String> {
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
