//! The nalgebra oracle (`docs/PHASE1.md` §7, `docs/decisions/0056` decision 4): reads
//! corpus JSONL and writes one answer file per function id it supports. It never reads a reference
//! and never scores; `cargo xtask conformance --oracle nalgebra` does, with the harness's exact
//! metric.
//!
//! ```text
//! nalgebra_runner --version                               the pin, one line: the result rows' subject_version
//! nalgebra_runner [--precision f32] --out DIR FILE.jsonl…  DIR/<id>.jsonl for each FILE whose id is supported
//! ```
//!
//! An answer line is `{"id":N,"out":{"<field>":["<hex float>",…]}}`, `N` the record's `id`, fields
//! flat (matrices column-major, no `shape`), values as in [`runners_common::hexfloat`]. In binary64
//! every record is answered; with `--precision f32` the `@f32` records alone, in binary32
//! (`docs/decisions/0077`).

mod convert;

use std::process::ExitCode;

use convert::{answer, supported, Fields, Precision};
use runners_common::Runner;

/// The oracle, as `Cargo.toml` pins it.
const PIN: &str = "nalgebra@0.35.0";

type EvalFn = fn(&str, &Fields, runners_common::Precision) -> Option<Result<Fields, String>>;

fn convert_precision(p: runners_common::Precision) -> Precision {
    match p {
        runners_common::Precision::F64 => Precision::F64,
        runners_common::Precision::F32 => Precision::F32,
    }
}

fn runner() -> Runner<'static, fn(&str) -> bool, EvalFn> {
    Runner {
        name: "nalgebra_runner",
        pin: PIN,
        supports_f32: true,
        is_supported: |fn_id| supported().any(|id| id == fn_id),
        evaluate: |fn_id, given, p| answer(fn_id, given, convert_precision(p)),
    }
}

fn main() -> ExitCode {
    runners_common::run_protocol(&runner())
}

#[cfg(test)]
mod tests {
    use super::*;
    use runners_common::{hexfloat, inputs};
    use serde_json::Value;

    const CORPUS: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../conformance/corpus");

    /// A corpus line as the generator writes it, its reference elided to what the runner ignores.
    const LINE: &str = r#"{"id":0,"in":{"A":["0x1.0000000000000p+2","0x1.0000000000000p+1","0x1.0000000000000p+1","0x1.0000000000000p+1","0x1.4000000000000p+2","0x1.8000000000000p+1","0x1.0000000000000p+1","0x1.8000000000000p+1","0x1.8000000000000p+2"],"shape":[3,3]},"out":{"valid":["1e0"]},"stratum":"chol:spd"}"#;

    fn answer_file(fn_id: &str, text: &str, precision: Precision) -> Result<String, String> {
        let precision = match precision {
            Precision::F64 => runners_common::Precision::F64,
            Precision::F32 => runners_common::Precision::F32,
        };
        runners_common::answer_file(fn_id, text, Some(precision), runner().evaluate)
    }

    #[test]
    fn a_record_is_answered_with_its_id_and_hex_floats() -> Result<(), String> {
        let out = answer_file("chol_n3", LINE, Precision::F64)?;
        let line: Value = serde_json::from_str(out.trim_end()).map_err(|e| e.to_string())?;
        assert_eq!(line["id"], 0);
        let floats = |key: &str| -> Result<Vec<f64>, String> {
            line["out"][key]
                .as_array()
                .ok_or(format!("no {key}"))?
                .iter()
                .map(|v| hexfloat::parse(v.as_str().unwrap_or_default()))
                .collect()
        };
        // `[[4, 2, 2], [2, 5, 3], [2, 3, 6]]`, whose factor is exact.
        let l = [2.0, 1.0, 1.0, 0.0, 2.0, 1.0, 0.0, 0.0, 2.0];
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(&floats("L")?), bits(&l));
        assert_eq!(bits(&floats("valid")?), bits(&[1.0]));
        assert!(line["out"].get("shape").is_none());
        assert_eq!(out.matches('\n').count(), 1);
        Ok(())
    }

    #[test]
    fn a_bad_line_or_an_unsupported_id_is_an_error_naming_the_line() {
        let e = answer_file("chol_n3", &format!("{LINE}\n{{}}\n"), Precision::F64)
            .err()
            .unwrap_or_default();
        assert!(e.contains("line 2"), "{e}");
        let bad = LINE.replacen("0x1.0000000000000p+2", "4.0", 1);
        assert!(answer_file("chol_n3", &bad, Precision::F64)
            .err()
            .unwrap_or_default()
            .contains("bad hex float"));
        let bad = LINE.replace("[3,3]", "[3,\"3\"]");
        assert!(answer_file("chol_n3", &bad, Precision::F64)
            .err()
            .unwrap_or_default()
            .contains("not a dimension"));
        assert!(answer_file("chol_n6", LINE, Precision::F64).is_err());
        assert!(answer_file("so3_exp", LINE, Precision::F64).is_err());
    }

    /// Every input of every supported corpus file is `float.hex()` to the byte, every matrix of an
    /// id nalgebra answers from one triangle exactly symmetric (`mat2_inverse_adj`'s and `svd3`'s
    /// are general), and every record answered without a panic. A non-finite answer is the
    /// harness's to record (§7), not this test's to refuse. The corpus is committed, so this reads
    /// it as it is.
    #[test]
    fn the_whole_supported_corpus_is_answered() -> Result<(), String> {
        for fn_id in supported() {
            let path = format!("{CORPUS}/{fn_id}.jsonl");
            let text = std::fs::read_to_string(&path).map_err(|e| format!("{path}: {e}"))?;
            for line in text.lines() {
                let record: Value = serde_json::from_str(line).map_err(|e| e.to_string())?;
                let object = record["in"].as_object().ok_or("in")?;
                for (key, value) in object.iter().filter(|(k, _)| *k != "shape") {
                    let items = match value {
                        Value::Array(items) => items.clone(),
                        v => vec![v.clone()],
                    };
                    for s in &items {
                        let s = s.as_str().ok_or("string")?;
                        assert_eq!(hexfloat::format(hexfloat::parse(s)?), s, "{fn_id} {key}");
                    }
                }
                let given = inputs(object)?;
                let general = ["mat2_inverse_adj", "svd3"].contains(&fn_id);
                if let Some(a) = given.get("A").filter(|_| !general) {
                    let n = (a.len() as f64).sqrt() as usize;
                    for (i, j) in (0..n).flat_map(|i| (0..n).map(move |j| (i, j))) {
                        assert_eq!(a[i + n * j].to_bits(), a[j + n * i].to_bits(), "{fn_id}");
                    }
                }
            }
            let answers = answer_file(fn_id, &text, Precision::F64)?;
            assert_eq!(answers.lines().count(), text.lines().count(), "{fn_id}");
            // In binary32: the `@f32` records, ids in order, every value a binary32.
            let f32_ids: Vec<u64> = text
                .lines()
                .filter(|l| l.contains("@f32\""))
                .map(|l| serde_json::from_str::<Value>(l).map(|r| r["id"].as_u64()))
                .collect::<Result<Option<_>, _>>()
                .map_err(|e| e.to_string())?
                .ok_or("id")?;
            assert!(!f32_ids.is_empty(), "{fn_id}");
            let answers = answer_file(fn_id, &text, Precision::F32)?;
            let mut ids = Vec::new();
            for line in answers.lines() {
                let answer: Value = serde_json::from_str(line).map_err(|e| e.to_string())?;
                ids.push(answer["id"].as_u64().ok_or("id")?);
                for values in answer["out"].as_object().ok_or("out")?.values() {
                    for v in values.as_array().ok_or("array")? {
                        let x = hexfloat::parse(v.as_str().ok_or("string")?)?;
                        let narrow = f64::from(x as f32);
                        assert!(
                            x.is_nan() || narrow.to_bits() == x.to_bits(),
                            "{fn_id}: {x:e}"
                        );
                    }
                }
            }
            assert_eq!(ids, f32_ids, "{fn_id}");
        }
        Ok(())
    }

    /// The narrowing is exact or refused: an input of an `@f32` record that is not a binary32 is
    /// an error, never a rounding.
    #[test]
    fn a_binary32_answer_refuses_an_input_that_is_not_a_binary32() {
        let f32_line = LINE.replace("chol:spd", "chol:spd@f32");
        assert!(answer_file("chol_n3", &f32_line, Precision::F32).is_ok());
        // `1 + 2⁻³⁰` is a binary64 and no binary32.
        let bad = f32_line.replacen("0x1.0000000000000p+2", "0x1.0000000400000p+2", 1);
        let e = answer_file("chol_n3", &bad, Precision::F32)
            .err()
            .unwrap_or_default();
        assert!(e.contains("not a binary32"), "{e}");
        // A binary64 record is not answered in binary32.
        assert_eq!(
            answer_file("chol_n3", LINE, Precision::F32).as_deref(),
            Ok("")
        );
    }

    #[test]
    fn the_pin_is_the_version_of_the_manifest_and_of_the_lockfile() -> Result<(), String> {
        let version = PIN.strip_prefix("nalgebra@").ok_or("PIN")?;
        let pinned = format!("nalgebra = {{ version = \"={version}\"");
        assert!(include_str!("../Cargo.toml").contains(&pinned));
        let locked = format!("name = \"nalgebra\"\nversion = \"{version}\"\nsource = \"registry+");
        assert!(include_str!("../Cargo.lock").contains(&locked));
        Ok(())
    }

    #[test]
    fn the_command_line_is_version_or_out_with_files() {
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let r = runner();
        let mut go = |args: &[&str]| {
            let args: Vec<String> = args.iter().map(ToString::to_string).collect();
            runners_common::run(&r, &args, &mut out, &mut err)
        };
        assert!(go(&["--version"]).is_ok());
        for bad in [
            &[][..],
            &["--out", "d"],
            &["--nope"],
            &["x.jsonl"],
            &["--precision", "f32", "--version"],
            &["--precision", "f16", "--out", "d", "x.jsonl"],
            &["--precision", "f32", "--out", "d"],
        ] {
            assert!(go(bad).is_err(), "{bad:?}");
        }
        assert_eq!(String::from_utf8_lossy(&out), format!("{PIN}\n"));
    }
}
