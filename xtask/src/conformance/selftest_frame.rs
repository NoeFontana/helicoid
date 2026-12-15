//! The `0123` half of `--self-test` (`docs/PHASE1.md` §10): decision 6's three seeded defects over
//! `so3_from_x_z`, planted in the seeded evaluator (`seeded::frame`, §23 written out), against that
//! evaluator clean.
//!
//! - The clean evaluator must read finite on every stratum, at both precisions; its maxima are
//!   printed first.
//! - Each defect must read more than [`FACTOR`] times the clean maximum (at least 1) on the strata
//!   it is judged on ([`Planted::judged`]): `ŷ = x̂ × ẑ` on every `psi:*` and `scale:*` stratum, the
//!   single projection on `psi:1e-8` (`psi:1e-6@f32`), `c = z × x̂` on `exact:parallel`. The other
//!   strata are printed and not judged.

use std::fmt::Write;
use std::path::Path;

use helicoid_linalg::Precision;

use super::corpus;
use super::evaluate;
use super::report::Row;
use super::selftest::Report;
use super::subject::{Registered, Subject};
use crate::seeded::frame::{Frame, Planted};
use crate::shipped::frame::IDS;

/// How far above the clean maximum a planted one must read, as `selftest_spline`'s.
const FACTOR: f64 = 1024.0;

fn rows(dir: &Path, subject: Box<dyn Subject>, precision: Precision) -> Result<Vec<Row>, String> {
    let entries: Vec<_> = corpus::manifest(dir)?
        .into_iter()
        .filter(|e| e.fn_id == IDS[0])
        .collect();
    if entries.is_empty() {
        return Err(format!("no corpus file for `{}`", IDS[0]));
    }
    let registered = [Registered {
        version: "self-test".into(),
        version_f32: "self-test".into(),
        no_f32: None,
        subject,
        planted: true,
    }];
    Ok(evaluate(dir, &entries, &registered, precision)?.remove(0))
}

pub(super) fn check(dir: &Path) -> Result<Report, String> {
    let mut text = String::from("0123: the clean seeded frame, max u per stratum\n");
    let mut failures = Vec::new();
    for precision in [Precision::F64, Precision::F32] {
        let clean = rows(dir, Box::new(Frame(None)), precision)?;
        let cells: Vec<String> = clean
            .iter()
            .map(|r| format!("{} {:.3}", r.stratum, r.max_u))
            .collect();
        let _ = writeln!(text, "  {} ({precision:?}): {}", IDS[0], cells.join(", "));
        for r in &clean {
            if !r.max_u.is_finite() || r.nonfinite > 0 {
                failures.push(format!(
                    "seeded:frame: {} reads {} ({} non-finite)",
                    r.stratum, r.max_u, r.nonfinite
                ));
            }
        }
        for planted in Planted::ALL {
            let got = rows(dir, Box::new(Frame(Some(planted))), precision)?;
            for (c, p) in clean.iter().zip(&got) {
                let (stratum, cm, pm) = (&c.stratum, c.max_u, p.max_u);
                let judged = planted.judged(stratum);
                let _ = writeln!(
                    text,
                    "  {} {stratum} ({precision:?}): clean {cm:.3}, planted {pm:.3e}{}",
                    planted.name(),
                    if judged { "" } else { " (not judged)" }
                );
                let above = !pm.is_finite() || p.nonfinite > 0 || pm > FACTOR * cm.max(1.0);
                if judged && !above {
                    failures.push(format!(
                        "{}: not detected on {} {stratum} ({pm} against {cm})",
                        planted.name(),
                        IDS[0]
                    ));
                }
            }
        }
    }
    Ok(Report { text, failures })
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
