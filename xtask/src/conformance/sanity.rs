//! The harness against its own oracles, over the committed corpus: a subject that returns the
//! correctly rounded reference, and one that returns the neighbouring ulp. Both know the answer,
//! so a wrong metric, floor or reader shows here before any real subject exists.

use helicoid_linalg::Precision;

use super::corpus::Record;
use super::metric;
use super::report::Row;
use super::subject::{Output, Registered, Subject};
use super::testkit::{record, Fixed, Perfect};
use super::{corpus, corpus_dir, evaluate};

/// The rows of `subject` over the corpus files `keep` selects.
fn rows(subject: impl Subject + 'static, keep: impl Fn(&str) -> bool) -> Result<Vec<Row>, String> {
    rows_at(subject, keep, Precision::F64)
}

/// [`rows`] at `precision`.
fn rows_at(
    subject: impl Subject + 'static,
    keep: impl Fn(&str) -> bool,
    precision: Precision,
) -> Result<Vec<Row>, String> {
    let dir = corpus_dir()?;
    let entries: Vec<_> = corpus::manifest(&dir)?
        .into_iter()
        .filter(|e| keep(&e.fn_id))
        .collect();
    let registered = [Registered::new("test", Box::new(subject))];
    Ok(evaluate(&dir, &entries, &registered, precision)?.remove(0))
}

/// Ids whose every output field is one number: the ones where the score of a rounding is bounded
/// by `u` per record whatever the floor (a vector of subnormals can read up to `√n`). Scored by a
/// `Forward` rule, too: a `Masked` one (`gaussian_mahalanobis_*`) scores nothing on a stratum whose
/// mask is clear, so no ulp can move it.
fn scalar_output(fn_id: &str) -> Result<bool, String> {
    if !matches!(metric::rule(fn_id), Some(metric::Rule::Forward(_))) {
        return Ok(false);
    }
    let dir = corpus_dir()?;
    let text =
        std::fs::read_to_string(dir.join(format!("{fn_id}.jsonl"))).map_err(|e| e.to_string())?;
    let first = corpus::parse_line(text.lines().next().unwrap_or_default())?;
    Ok(first.reference.values().all(|t| t.data.len() == 1))
}

fn scalar_ids() -> Result<Vec<String>, String> {
    let mut ids = Vec::new();
    for e in corpus::manifest(&corpus_dir()?)? {
        if scalar_output(&e.fn_id)? {
            ids.push(e.fn_id);
        }
    }
    Ok(ids)
}

#[test]
fn every_family_has_a_rule_and_the_corpus_has_exactly_the_fields_it_scores() -> Result<(), String> {
    let dir = corpus_dir()?;
    for e in corpus::manifest(&dir)? {
        let rule = metric::rule(&e.fn_id).ok_or(format!("{} has no rule", e.fn_id))?;
        let text = std::fs::read_to_string(dir.join(format!("{}.jsonl", e.fn_id)))
            .map_err(|e| e.to_string())?;
        let first = corpus::parse_line(text.lines().next().unwrap_or_default())?;
        let mut corpus: Vec<&str> = first.reference.keys().map(String::as_str).collect();
        corpus.sort_unstable();
        assert_eq!(rule.reference_fields(), corpus, "{}", e.fn_id);
    }
    Ok(())
}

#[test]
fn a_perfectly_rounded_subject_scores_at_most_one_on_every_scalar_id_and_stratum(
) -> Result<(), String> {
    let ids = scalar_ids()?;
    assert!(
        ids.iter().any(|i| i == "coeff_e") && ids.iter().any(|i| i == "so2_log"),
        "{ids:?}"
    );
    let rows = rows(Perfect::exact(), |id| ids.iter().any(|i| i == id))?;
    assert!(rows.len() > 200, "{} rows", rows.len());
    for r in &rows {
        assert!(
            r.max_u <= 1.0 && r.nonfinite == 0,
            "{} {}: {}",
            r.fn_id,
            r.stratum,
            r.max_u
        );
    }
    Ok(())
}

#[test]
fn the_neighbouring_ulp_scores_above_one_half_and_at_most_three_on_every_scalar_id_and_stratum(
) -> Result<(), String> {
    let ids = scalar_ids()?;
    let rows = rows(Perfect::next_up(), |id| ids.iter().any(|i| i == id))?;
    for r in &rows {
        assert!(
            r.max_u > 0.5 && r.max_u <= 3.0,
            "{} {}: {}",
            r.fn_id,
            r.stratum,
            r.max_u
        );
    }
    Ok(())
}

/// The `@f32` strata of the coefficient ids, from the corpus.
fn coeff_f32_strata() -> Result<usize, String> {
    corpus::f32_strata_total(&corpus_dir()?, |id| id.starts_with("coeff_"))
}

/// The scalar ids with `@f32` strata, each of one number per output field, which the `f32` sanity
/// bounds below need: the coefficient ids (`docs/decisions/0016`) and `0056`'s `real_*`. `0056`'s
/// vector ids have `@f32` strata too and are not scalar.
fn f32_ids() -> Result<Vec<String>, String> {
    let dir = corpus_dir()?;
    let mut ids = Vec::new();
    for e in corpus::manifest(&dir)? {
        if corpus::mentions_f32(&dir, &e)? && scalar_output(&e.fn_id)? {
            ids.push(e.fn_id);
        }
    }
    // Exactly the two scalar families, each whole: every coefficient id and every `real_*` id of
    // the manifest, and nothing else.
    let count = |p: &str| ids.iter().filter(|i| i.starts_with(p)).count();
    let all = |p: &str| -> Result<usize, String> {
        Ok(corpus::manifest(&dir)?
            .iter()
            .filter(|e| e.fn_id.starts_with(p))
            .count())
    };
    assert_eq!(
        (ids.len(), count("coeff_"), count("real_")),
        (
            all("coeff_")? + all("real_")?,
            all("coeff_")?,
            all("real_")?
        ),
        "{ids:?}"
    );
    Ok(ids)
}

/// The correctly rounded binary32 reference scores at most one `u = 2^-24` on every `@f32` stratum
/// of every scalar id, and only those strata are scored.
#[test]
fn a_perfectly_rounded_f32_subject_scores_at_most_one_on_every_f32_stratum() -> Result<(), String> {
    let ids = f32_ids()?;
    let rows = rows_at(
        Perfect::exact(),
        |id| ids.iter().any(|i| i == id),
        Precision::F32,
    )?;
    // One row per `@f32` stratum of every coefficient id, as the corpus holds them.
    let coeff = rows
        .iter()
        .filter(|r| r.fn_id.starts_with("coeff_"))
        .count();
    assert_eq!(coeff, coeff_f32_strata()?);
    for r in &rows {
        assert!(
            r.stratum.ends_with("@f32") && r.precision == Precision::F32,
            "{r:?}"
        );
        assert!(r.n > 0 && r.max_u <= 1.0 && r.nonfinite == 0, "{r:?}");
    }
    let n: usize = rows
        .iter()
        .filter(|r| r.fn_id == "coeff_k")
        .map(|r| r.n)
        .sum();
    assert_eq!(n, 1710);
    Ok(())
}

/// One binary32 ulp above the correct rounding is between 0.5 and 3 `u` on every `@f32` stratum:
/// an ulp of `x` is `2^-23` to `2^-24` of it, and the reference's own rounding adds at most half.
#[test]
fn the_neighbouring_f32_ulp_scores_above_one_half_and_at_most_three_on_every_f32_stratum(
) -> Result<(), String> {
    let ids = f32_ids()?;
    let rows = rows_at(
        Perfect::next_up(),
        |id| ids.iter().any(|i| i == id),
        Precision::F32,
    )?;
    let coeff = rows
        .iter()
        .filter(|r| r.fn_id.starts_with("coeff_"))
        .count();
    assert_eq!(coeff, coeff_f32_strata()?);
    for r in &rows {
        assert!(
            r.max_u > 0.5 && r.max_u <= 3.0,
            "{} {}: {}",
            r.fn_id,
            r.stratum,
            r.max_u
        );
    }
    Ok(())
}

/// The correctly rounded binary32 is rounded once from the reference: `1 + 2^-24 + 2^-60` is above
/// the binary32 tie `1 + 2^-24`, which binary64 holds as the tie itself (to even, 1), so an oracle
/// rounding through binary64 would return 1, the farther neighbour, and score a hair over 1 u.
#[test]
fn the_f32_oracle_rounds_the_reference_once_and_not_through_binary64() -> Result<(), String> {
    let rec = record(&[], &[("v", &["1.00000005960464477625798673799e0"])])?;
    let at = |s: Perfect| s.eval("", &rec, Precision::F32)["v"][0].to_bits();
    let up = 1.0f32 + f32::EPSILON;
    assert_eq!(at(Perfect::exact()), f64::from(up).to_bits());
    assert_eq!(at(Perfect::next_up()), f64::from(up.next_up()).to_bits());
    Ok(())
}

#[test]
fn a_binary64_run_scores_the_binary64_strata_only() -> Result<(), String> {
    let rows = rows(Perfect::exact(), |id| id == "coeff_cos_half")?;
    assert!(rows.iter().all(|r| !r.stratum.ends_with("@f32")));
    assert_eq!(rows.iter().map(|r| r.n).sum::<usize>(), 1710);
    Ok(())
}

/// `svd3`'s metric also scores the rounded factors' products (`0101` decision 8): with every entry
/// within `u` of its own, `|U^T U - I|_F <= 2 |dU|_F <= 2 sqrt(3) u` and the backward error is at
/// most `3u`, so its bound is `2 sqrt(3)`; 2.01 is read at `svd:gap-1e-8/top`. `so3_chordal_mean`'s
/// (`0122`) reads a rounded quaternion's `η = ‖q‖² − 1`, `|η| <= 2u`, as `2 sqrt(3) |η| / u`, so its
/// bound is `4 sqrt(3)`; where its mean is not unique (`gap:0`, `det:neg`'s half turns) the reference
/// stores no rotation, `q = 0`, whose rounding is no answer, so those two strata are not bounded;
/// nor are `so3_from_x_z`'s `exact:*` and `nonfinite` (`0123`: no frame, or a non-finite answer
/// expected) and `so3_from_x_z_jac`'s `nonfinite`.
#[test]
fn a_perfectly_rounded_subject_is_finite_and_within_two_u_on_every_forward_id() -> Result<(), String>
{
    let rows = rows(Perfect::exact(), |_| true)?;
    assert!(rows.len() > 1900, "{} rows", rows.len());
    for r in &rows {
        let no_rotation = matches!(r.stratum.trim_end_matches("@f32"), "gap:0" | "det:neg");
        if r.fn_id == "so3_chordal_mean" && no_rotation {
            continue;
        }
        let degenerate = r.stratum.starts_with("exact:") || r.stratum.starts_with("nonfinite");
        let expected_nonfinite = r.stratum.starts_with("nonfinite");
        if (r.fn_id == "so3_from_x_z" && degenerate)
            || (r.fn_id == "so3_from_x_z_jac" && expected_nonfinite)
        {
            continue;
        }
        let bound = match r.fn_id.as_str() {
            "svd3" => 2.0 * 3f64.sqrt(),
            "so3_chordal_mean" => 4.0 * 3f64.sqrt(),
            _ => 2.0,
        };
        assert!(
            r.nonfinite == 0 && r.max_u <= bound,
            "{} {}: {}",
            r.fn_id,
            r.stratum,
            r.max_u
        );
    }
    // Every binary64 record reaches an aggregate (`@f32` strata are `f32`'s).
    for e in corpus::manifest(&corpus_dir()?)? {
        let binary64 = corpus::read(&corpus_dir()?, &e)?
            .iter()
            .filter(|r| !r.is_f32_stratum())
            .count();
        let mine = rows.iter().filter(|r| r.fn_id == e.fn_id);
        assert_eq!(mine.map(|r| r.n).sum::<usize>(), binary64, "{}", e.fn_id);
    }
    Ok(())
}

/// The correctly rounded reference with every value of `field` negated.
fn negated(field: &'static str) -> impl Fn(&Record) -> Output {
    move |rec| {
        let mut out = Perfect::exact().eval("", rec, Precision::F64);
        if let Some(values) = out.get_mut(field) {
            values.iter_mut().for_each(|x| *x = -*x);
        }
        out
    }
}

#[test]
fn so3_log_forgives_a_sign_only_at_w_plus_zero_and_sen3_log_never() -> Result<(), String> {
    let so3 = rows(Fixed::new("flip", negated("phi")), |id| id == "so3_log")?;
    for r in &so3 {
        match r.stratum.as_str() {
            "q:w0" => assert!(r.max_u <= 1.0, "{}", r.max_u),
            "theta:exact0" => assert!(r.max_u <= 1.0, "{}", r.max_u),
            s => assert!(r.max_u > 1e14, "{s}: {}", r.max_u),
        }
    }
    assert!(so3.iter().any(|r| r.stratum == "q:w0"));
    let sen3 = rows(Fixed::new("flip", negated("tau")), |id| id == "sen3_log_n1")?;
    let w0 = sen3.iter().find(|r| r.stratum == "q:w0").ok_or("q:w0")?;
    assert!(w0.max_u > 1e15, "{}", w0.max_u);
    Ok(())
}

#[test]
fn a_gross_error_against_a_zero_reference_is_non_finite_not_infinite() -> Result<(), String> {
    let gross = Fixed::new("gross", |rec| {
        let mut out = Perfect::exact().eval("", rec, Precision::F64);
        out.insert("phi".into(), vec![1.0, 0.0, 0.0]);
        out
    });
    let rows = rows(gross, |id| id == "so3_log")?;
    let zero = rows
        .iter()
        .find(|r| r.stratum == "theta:exact0")
        .ok_or("theta:exact0")?;
    assert!(zero.n > 0 && zero.nonfinite == zero.n, "{zero:?}");
    assert!(rows.iter().all(|r| !r.max_u.is_infinite()));
    Ok(())
}
