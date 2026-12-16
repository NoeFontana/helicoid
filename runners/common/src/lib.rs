//! Shared file-protocol harness (`docs/PHASE1.md` §7) and hex-float codec for Rust oracle runners.

pub mod hexfloat;

use std::collections::BTreeMap;
use std::io::Write;
use std::path::Path;
use std::process::ExitCode;

use serde_json::{json, Map, Value};

/// Named arrays: a record's `in` object (its `shape` as two numbers), or the `out` of the answer.
pub type Fields = BTreeMap<String, Vec<f64>>;

/// The floating-point precision a record is answered in.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Precision {
    /// Binary64 (`f64`), answering every record in the file.
    F64,
    /// Binary32 (`f32`), answering only `@f32` strata (`docs/decisions/0077`).
    F32,
}

/// Oracle runner identity and evaluation callbacks for [`run`] and [`run_protocol`].
pub struct Runner<'a, S, E> {
    /// Binary name printed in usage and error lines.
    pub name: &'a str,
    /// Oracle crate pin printed by `--version`.
    pub pin: &'a str,
    /// Whether `--precision f32` is accepted and strata are inspected.
    pub supports_f32: bool,
    /// Returns whether the runner answers `fn_id`.
    pub is_supported: S,
    /// Evaluates `(fn_id, inputs, precision)`, returning `None` if `fn_id` is unsupported.
    pub evaluate: E,
}

/// Parses the `in` object of a corpus record: every entry is a hex-float string or an array of
/// them, except a matrix's sibling `shape`, two integers kept as two numbers.
pub fn inputs(object: &Map<String, Value>) -> Result<Fields, String> {
    let mut fields = BTreeMap::new();
    for (key, value) in object {
        let one = |v: &Value| match (key.as_str(), v) {
            ("shape", v) => v
                .as_u64()
                .and_then(|n| u32::try_from(n).ok())
                .map(f64::from)
                .ok_or_else(|| format!("`shape`: not a dimension: {v}")),
            (_, Value::String(s)) => hexfloat::parse(s),
            (_, v) => Err(format!("`{key}`: not a string: {v}")),
        };
        let values = match value {
            Value::Array(items) => items.iter().map(one).collect::<Result<_, _>>()?,
            v => vec![one(v)?],
        };
        fields.insert(key.clone(), values);
    }
    Ok(fields)
}

/// Produces the JSONL answer text for `fn_id` from corpus `text`.
///
/// When `precision` is `Some(p)`, each record's `stratum` is required and [`Precision::F32`] skips
/// records whose stratum does not end in `@f32`. When `precision` is `None`, every record is
/// evaluated as [`Precision::F64`] without inspecting `stratum`.
pub fn answer_file<E>(
    fn_id: &str,
    text: &str,
    precision: Option<Precision>,
    mut evaluate: E,
) -> Result<String, String>
where
    E: FnMut(&str, &Fields, Precision) -> Option<Result<Fields, String>>,
{
    let mut out = String::with_capacity(text.len() / 2);
    let eval_precision = precision.unwrap_or(Precision::F64);
    for (i, line) in text.lines().enumerate() {
        let at = |e: String| format!("line {}: {e}", i + 1);
        let record: Value = serde_json::from_str(line).map_err(|e| at(e.to_string()))?;
        let id = record
            .get("id")
            .and_then(Value::as_u64)
            .ok_or_else(|| at("no `id`".into()))?;
        if let Some(p) = precision {
            let stratum = record
                .get("stratum")
                .and_then(Value::as_str)
                .ok_or_else(|| at("no `stratum`".into()))?;
            if p == Precision::F32 && !stratum.ends_with("@f32") {
                continue;
            }
        }
        let object = record
            .get("in")
            .and_then(Value::as_object)
            .ok_or_else(|| at("no `in` object".into()))?;
        let given = inputs(object).map_err(at)?;
        let answered = evaluate(fn_id, &given, eval_precision)
            .ok_or_else(|| format!("`{fn_id}` is not supported"))?
            .map_err(at)?;
        let out_fields: Map<String, Value> = answered
            .into_iter()
            .map(|(k, v)| {
                (
                    k,
                    v.iter()
                        .map(|&x| Value::from(hexfloat::format(x)))
                        .collect(),
                )
            })
            .collect();
        out.push_str(&json!({ "id": id, "out": out_fields }).to_string());
        out.push('\n');
    }
    Ok(out)
}

/// Executes the runner CLI for `args`, writing `--version` to `stdout` and status to `stderr`.
pub fn run<S, E>(
    runner: &Runner<'_, S, E>,
    args: &[String],
    stdout: &mut impl Write,
    stderr: &mut impl Write,
) -> Result<(), String>
where
    S: Fn(&str) -> bool,
    E: Fn(&str, &Fields, Precision) -> Option<Result<Fields, String>>,
{
    let io = |e: std::io::Error| e.to_string();
    let (precision, rest) = if runner.supports_f32 {
        match args {
            [flag, p, rest @ ..] if flag == "--precision" && p == "f32" => {
                (Some(Precision::F32), rest)
            }
            rest => (Some(Precision::F64), rest),
        }
    } else {
        (None, args)
    };
    match rest {
        [flag] if flag == "--version" && rest.len() == args.len() => {
            writeln!(stdout, "{}", runner.pin).map_err(io)
        }
        [flag, dir, files @ ..] if flag == "--out" && !files.is_empty() => {
            let dir = Path::new(dir);
            std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
            let (mut answered, mut skipped) = (Vec::new(), 0usize);
            for file in files {
                let path = Path::new(file);
                let fn_id = path
                    .file_stem()
                    .and_then(|s| s.to_str())
                    .unwrap_or_default();
                if !(runner.is_supported)(fn_id) {
                    skipped += 1;
                    continue;
                }
                let text = std::fs::read_to_string(path).map_err(|e| format!("{file}: {e}"))?;
                let lines = answer_file(fn_id, &text, precision, &runner.evaluate)
                    .map_err(|e| format!("{file}: {e}"))?;
                let target = dir.join(format!("{fn_id}.jsonl"));
                std::fs::write(&target, lines).map_err(|e| format!("{}: {e}", target.display()))?;
                answered.push(fn_id);
            }
            match precision {
                Some(p) => writeln!(
                    stderr,
                    "answered {answered:?} in {p:?}; {skipped} files of other ids skipped"
                ),
                None => writeln!(
                    stderr,
                    "answered {answered:?}; {skipped} files of other ids skipped"
                ),
            }
            .map_err(io)
        }
        _ => {
            let precision_flag = if runner.supports_f32 {
                "[--precision f32] "
            } else {
                ""
            };
            Err(format!(
                "usage: {} --version | {precision_flag}--out DIR FILE.jsonl…",
                runner.name
            ))
        }
    }
}

/// Runs the file-protocol CLI using process arguments and standard streams.
pub fn run_protocol<S, E>(runner: &Runner<'_, S, E>) -> ExitCode
where
    S: Fn(&str) -> bool,
    E: Fn(&str, &Fields, Precision) -> Option<Result<Fields, String>>,
{
    let args: Vec<String> = std::env::args().skip(1).collect();
    match run(
        runner,
        &args,
        &mut std::io::stdout(),
        &mut std::io::stderr(),
    ) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            // Nothing else to do with a failed write to stderr.
            let _ = writeln!(std::io::stderr(), "{}: {e}", runner.name);
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const LINE_F64: &str = r#"{"id":0,"in":{"A":["0x1.0000000000000p+0"],"shape":[1,1]},"out":{"y":["1e0"]},"stratum":"s"}"#;
    const LINE_F32: &str = r#"{"id":1,"in":{"A":["0x1.8000000000000p+0"],"shape":[1,1]},"out":{"y":["1e0"]},"stratum":"s@f32"}"#;

    fn echo(_: &str, given: &Fields, precision: Precision) -> Option<Result<Fields, String>> {
        let mut out = BTreeMap::new();
        let a = given.get("A")?.clone();
        let scale = match precision {
            Precision::F64 => 1.0,
            Precision::F32 => 2.0,
        };
        out.insert("y".into(), a.into_iter().map(|x| x * scale).collect());
        Some(Ok(out))
    }

    #[test]
    fn answer_file_filters_f32_strata_when_precision_is_requested() -> Result<(), String> {
        let corpus = format!("{LINE_F64}\n{LINE_F32}\n");
        let f64_out = answer_file("echo", &corpus, Some(Precision::F64), echo)?;
        assert_eq!(f64_out.lines().count(), 2);

        let f32_out = answer_file("echo", &corpus, Some(Precision::F32), echo)?;
        assert_eq!(f32_out.lines().count(), 1);
        let row: Value = serde_json::from_str(f32_out.trim_end()).map_err(|e| e.to_string())?;
        assert_eq!(row["id"], 1);
        let y = row["out"]["y"][0].as_str().ok_or("y")?;
        assert_eq!(hexfloat::parse(y)?.to_bits(), 3.0_f64.to_bits());

        let none_out = answer_file("echo", &corpus, None, echo)?;
        assert_eq!(none_out.lines().count(), 2);
        Ok(())
    }

    #[test]
    fn answer_file_reports_line_on_malformed_record() {
        let e = answer_file("echo", &format!("{LINE_F64}\n{{}}\n"), None, echo)
            .err()
            .unwrap_or_default();
        assert!(e.contains("line 2"), "{e}");
    }

    #[test]
    fn cli_respects_supports_f32_flag() {
        let runner_f32 = Runner {
            name: "r32",
            pin: "pin@1",
            supports_f32: true,
            is_supported: |id: &str| id == "echo",
            evaluate: echo,
        };
        let runner_f64 = Runner {
            name: "r64",
            pin: "pin@1",
            supports_f32: false,
            is_supported: |id: &str| id == "echo",
            evaluate: echo,
        };
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let to_args = |a: &[&str]| -> Vec<String> { a.iter().map(ToString::to_string).collect() };

        assert!(run(&runner_f32, &to_args(&["--version"]), &mut out, &mut err).is_ok());
        assert_eq!(String::from_utf8_lossy(&out), "pin@1\n");
        assert!(run(
            &runner_f32,
            &to_args(&["--precision", "f32", "--version"]),
            &mut out,
            &mut err
        )
        .is_err());

        let e = run(
            &runner_f64,
            &to_args(&["--precision", "f32", "--out", "d", "x.jsonl"]),
            &mut out,
            &mut err,
        )
        .err()
        .unwrap_or_default();
        assert!(e.contains("usage: r64 --version | --out"), "{e}");
    }
}
