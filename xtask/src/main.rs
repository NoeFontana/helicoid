//! `cargo xtask <task>`. Tasks land with the `docs/PHASE1.md` steps that own them; an unknown
//! task name is refused rather than silently succeeding.

#![allow(clippy::print_stderr)]

mod bench;
mod compare;
mod conformance;
mod determinism;
mod envelope;
mod lint;
mod release_notes;
mod seeded;
mod shipped;
mod thresholds;

use std::process::ExitCode;

/// Every implemented task; the usage line and the unknown-task error read this list.
const TASKS: &[&str] = &[
    "lint",
    "conformance",
    "thresholds",
    "envelope",
    "bench-gate",
    "compare",
    "determinism",
    "release-notes",
];

type TaskFn<'a> = Box<dyn FnOnce(&[String]) -> Result<(), String> + 'a>;

struct Handlers<'a> {
    lint: Box<dyn FnOnce() -> Result<Vec<lint::Violation>, String> + 'a>,
    conformance: TaskFn<'a>,
    thresholds: TaskFn<'a>,
    envelope: TaskFn<'a>,
    bench_gate: TaskFn<'a>,
    compare: TaskFn<'a>,
    determinism: TaskFn<'a>,
    release_notes: TaskFn<'a>,
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let handlers = Handlers {
        lint: Box::new(lint::run),
        conformance: Box::new(conformance::run),
        thresholds: Box::new(thresholds::run),
        envelope: Box::new(envelope::run),
        bench_gate: Box::new(bench::run),
        compare: Box::new(compare::run),
        determinism: Box::new(determinism::run),
        release_notes: Box::new(release_notes::run),
    };
    if dispatch(&args, handlers) {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    }
}

/// Runs the task named by `args[0]` with the rest as its arguments, reporting on stderr; `true`
/// only when it ran and found nothing to complain about. The tasks are injected so the exit policy
/// tests without touching the disk.
fn dispatch(args: &[String], handlers: Handlers<'_>) -> bool {
    let run_task = |name: &str, f: TaskFn<'_>| match f(&args[1..]) {
        Ok(()) => true,
        Err(e) => {
            eprintln!("xtask {name}: {e}");
            false
        }
    };
    match args.first().map(String::as_str) {
        Some("lint") => match (handlers.lint)() {
            Ok(violations) if violations.is_empty() => true,
            Ok(violations) => {
                for v in &violations {
                    eprintln!("{v}");
                }
                eprintln!("xtask lint: {} violation(s)", violations.len());
                false
            }
            Err(e) => {
                eprintln!("xtask lint: {e}");
                false
            }
        },
        Some("conformance") => run_task("conformance", handlers.conformance),
        Some("thresholds") => run_task("thresholds", handlers.thresholds),
        Some("envelope") => run_task("envelope", handlers.envelope),
        Some("bench-gate") => run_task("bench-gate", handlers.bench_gate),
        Some("compare") => run_task("compare", handlers.compare),
        Some("determinism") => run_task("determinism", handlers.determinism),
        Some("release-notes") => run_task("release-notes", handlers.release_notes),
        Some(task) => {
            eprintln!("xtask: `{task}` is not implemented (docs/PHASE1.md §0.0); have: {TASKS:?}");
            false
        }
        None => {
            eprintln!("usage: cargo xtask <task>; tasks: {TASKS:?}");
            false
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    impl Handlers<'_> {
        fn unused() -> Self {
            let err = || Box::new(|_: &[String]| Err("unused".to_string()));
            Self {
                lint: Box::new(|| Err("unused".to_string())),
                conformance: err(),
                thresholds: err(),
                envelope: err(),
                bench_gate: err(),
                compare: err(),
                determinism: err(),
                release_notes: err(),
            }
        }
    }

    #[test]
    fn exit_policy() {
        let violation = || lint::Violation::new("a.md", 1, "bad");
        let run = |args: &[&str],
                   lint: Result<Vec<lint::Violation>, String>,
                   conf: Result<(), String>| {
            let args: Vec<String> = args.iter().map(ToString::to_string).collect();
            dispatch(
                &args,
                Handlers {
                    lint: Box::new(|| lint),
                    conformance: Box::new(|_| conf),
                    ..Handlers::unused()
                },
            )
        };
        assert!(run(&["lint"], Ok(vec![]), Ok(())));
        assert!(!run(&["lint"], Ok(vec![violation()]), Ok(())));
        assert!(!run(&["lint"], Err("boom".into()), Ok(())));
        assert!(!run(&["nope"], Ok(vec![]), Ok(())));
        assert!(!run(&[], Ok(vec![]), Ok(())));
        assert!(run(
            &["conformance", "--fn", "x"],
            Err("unused".into()),
            Ok(())
        ));
        assert!(!run(&["conformance"], Ok(vec![]), Err("nonfinite".into())));
        // `thresholds` gets the arguments after its name, and its `Err` fails the run.
        let thr = |args: &[&str]| {
            let args: Vec<String> = args.iter().map(ToString::to_string).collect();
            let check = |rest: &[String]| match *rest == ["--check"] {
                true => Ok(()),
                false => Err("usage".to_string()),
            };
            dispatch(
                &args,
                Handlers {
                    thresholds: Box::new(check),
                    ..Handlers::unused()
                },
            )
        };
        assert!(thr(&["thresholds", "--check"]) && !thr(&["thresholds"]));
        // `envelope` gets the arguments after its name, and its `Err` fails the run.
        let env = |args: &[&str], out: Result<(), String>| {
            let args: Vec<String> = args.iter().map(ToString::to_string).collect();
            dispatch(
                &args,
                Handlers {
                    envelope: Box::new(|rest| {
                        assert_eq!(rest, ["--check"]);
                        out
                    }),
                    ..Handlers::unused()
                },
            )
        };
        assert!(env(&["envelope", "--check"], Ok(())));
        assert!(!env(&["envelope", "--check"], Err("1 failure(s)".into())));
        // `compare` gets the arguments after its name, and its `Err` fails the run.
        let cmp = |out: Result<(), String>| {
            let args: Vec<String> = ["compare", "--a", "x"].map(String::from).to_vec();
            dispatch(
                &args,
                Handlers {
                    compare: Box::new(|rest| {
                        assert_eq!(rest, ["--a", "x"]);
                        out
                    }),
                    ..Handlers::unused()
                },
            )
        };
        assert!(cmp(Ok(())) && !cmp(Err("usage".into())));
    }

    #[test]
    fn conformance_receives_the_arguments_after_its_name() {
        let args: Vec<String> = ["conformance", "--fn", "so2_exp"]
            .map(String::from)
            .to_vec();
        let seen = std::cell::RefCell::new(Vec::new());
        let ok = dispatch(
            &args,
            Handlers {
                conformance: Box::new(|rest| {
                    seen.borrow_mut().extend(rest.iter().cloned());
                    Ok(())
                }),
                ..Handlers::unused()
            },
        );
        assert!(ok && *seen.borrow() == ["--fn", "so2_exp"]);
    }

    #[test]
    fn release_notes_receives_the_arguments_after_its_name() {
        let args: Vec<String> = ["release-notes", "0.0.5", "--out", "n.md"]
            .map(String::from)
            .to_vec();
        let run = |out: Result<(), String>| {
            dispatch(
                &args,
                Handlers {
                    release_notes: Box::new(|rest| {
                        assert_eq!(rest, ["0.0.5", "--out", "n.md"]);
                        out.clone()
                    }),
                    ..Handlers::unused()
                },
            )
        };
        assert!(run(Ok(())) && !run(Err("no section".into())));
    }
}
