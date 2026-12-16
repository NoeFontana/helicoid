//! The `helicoid` conformance subject (`docs/PHASE1.md` §5) over the eight `coeff_*` ids: the
//! shipped groups of `helicoid::coeffs` through the hidden `__sweep` feature, so the code scored is
//! the code shipped (`0004` item 4), at both precisions on `Dual<S, 1>` seeded at the branch variable.
//!
//! The arguments are the seeded subject's (`seeded::input`: `z = fl(θ·θ)`, `n²` and `w` for `r`,
//! formed at the precision, `@f32` inputs cast losslessly) and the answer its fields, `value` and
//! `d_branch`. Each id reads the group that holds it at the call sites of `docs/PHASE3.md` §3:
//! `k` and `cos θ/2` from `exp_coeffs`, `a` and `b` from `jr_coeffs`, `c` from `jr_inv_coeff`, `d`
//! and `e` from `q_coeffs`, `r` from `log_ratio`. `b` also lives in `q_coeffs`; the two agree to
//! the bit at both precisions (`b_is_the_same_in_both_groups_that_hold_it` and its `_at_f32` twin,
//! sweep tests), so one is scored. The group ids, the geodesics and `0056`'s routines follow, each
//! family an enum; `0056`'s are answered at both precisions.
//!
//! What these tests do not cover: the boundary (`s = switch`, `w = 0`) and the safe-argument
//! pattern. A scalar mask makes `S::branch` lazy, so the exact arm never sees an unsafe argument
//! and a finite score is no evidence for it; the `helicoid` crate's lane and boundary tests are.
//!
//! `subject_version` is the workspace version: there is no other version of the shipped kernel.

use helicoid::Quat;
use helicoid_linalg::{Matrix, Precision, Real, Vector};

use crate::conformance::corpus::{exact_f32, Record};
use crate::conformance::subject::{Output, Registered, Subject};
use crate::seeded::{Host, Swept};

mod chart;
mod chordal;
mod coeff;
mod composed_inv_act;
mod exp_gamma;
pub(crate) mod frame;
mod gaussian;
mod geodesic;
mod homogeneous_r;
mod inv_act;
mod libm_atan2;
mod linalg;
mod r_times_u;
mod s2;
mod sen3;
mod sim3;
mod so3;
pub(crate) mod spline;

use chart::ChartId;
use coeff::Unswept;
use frame::FrameId;
use gaussian::GaussianId;
use geodesic::Geodesic;
use inv_act::{inv_act_inputs, inv_act_out, InvActId};
use linalg::Linalg;
use sen3::{sen3_of, Sen3};
use sim3::{sim3_of, Sim3Id};
use so3::{from_matrix, Gamma, So3};
use spline::SplineId;

pub(crate) use chordal::{chordal_inputs, chordal_out};
#[cfg(test)]
pub(crate) use coeff::shipped;
pub(crate) use composed_inv_act::registered as composed_inv_act_twin;
pub(crate) use homogeneous_r::registered as homogeneous_r_twin;
pub(crate) use libm_atan2::registered as libm_atan2_twin;
pub(crate) use r_times_u::registered as r_times_u_twin;
pub(crate) use s2::{s2_of, Sphere};

/// The id named `fn_id` in a family's `ALL` table.
pub(super) fn lookup<T: Copy>(all: &[(&str, T)], fn_id: &str) -> Option<T> {
    all.iter()
        .find(|(name, _)| *name == fn_id)
        .map(|&(_, id)| id)
}

/// The values a record holds under `key` at `S`: binary64 as stored, or at `f32` each exactly a
/// binary32 (`0016`), else nothing.
pub(crate) fn scalars<S: Real>(record: &Record, key: &str) -> Option<Vec<S>> {
    record
        .input(key)?
        .iter()
        .map(|&x| match S::PRECISION {
            Precision::F64 => Some(S::lit(x)),
            Precision::F32 => exact_f32(x).map(|x| S::lit(f64::from(x))),
        })
        .collect()
}

/// The quaternion a record holds under `key`, built from its fields.
///
/// Not through `Quat::from_wxyz_unchecked`, whose `debug_assert!` would reject the `q:nonunit` and
/// `q:w0` strata that `so3_log` and `so3_act` carry on purpose, and would make the scale
/// invariance §3.2 states unreachable from the corpus.
pub(crate) fn quat_of<S: Real>(record: &Record, key: &str) -> Option<Quat<S>> {
    let &[w, x, y, z] = scalars::<S>(record, key)?.first_chunk::<4>()?;
    Some(Quat { w, x, y, z })
}

/// A `3`-vector a record holds under `key`.
pub(super) fn vec3_of<S: Real>(record: &Record, key: &str) -> Option<Vector<S, 3>> {
    let &[a, b, c] = scalars::<S>(record, key)?.first_chunk::<3>()?;
    Some(Vector([a, b, c]))
}

/// `q` as the corpus holds it, `w` first (`NUMERICS.md` §1).
pub(super) fn quat_out<S: Real + Into<f64>>(q: &Quat<S>) -> Output {
    Output::from([(
        "q".to_string(),
        [q.w, q.x, q.y, q.z].map(Into::into).to_vec(),
    )])
}

/// An `R x C` matrix column-major, as the corpus holds one.
pub(super) fn cols_out<S: Real + Into<f64>, const R: usize, const C: usize>(
    m: &Matrix<S, R, C>,
) -> Vec<f64> {
    (0..C).flat_map(|c| m.col(c).0).map(Into::into).collect()
}

/// Every corpus function id [`Helicoid`] answers, parsed once so [`Helicoid::supports`] and
/// [`program`] cannot drift apart.
#[derive(Clone, Copy)]
enum ShippedId {
    Linalg(Linalg),
    Gamma(Gamma),
    Sphere(Sphere),
    Sim3(Sim3Id),
    Gaussian(GaussianId),
    InvAct(InvActId),
    Spline(SplineId),
    Chordal,
    Frame(FrameId),
    So3(So3),
    Geodesic(Geodesic),
    Chart(ChartId),
    Sen3(Sen3, usize),
    Unswept(Unswept),
    Swept(Swept),
}

impl ShippedId {
    fn parse(fn_id: &str) -> Option<Self> {
        Linalg::of_fn(fn_id)
            .map(Self::Linalg)
            .or_else(|| Gamma::of_fn(fn_id).map(Self::Gamma))
            .or_else(|| Sphere::of_fn(fn_id).map(Self::Sphere))
            .or_else(|| Sim3Id::of_fn(fn_id).map(Self::Sim3))
            .or_else(|| GaussianId::of_fn(fn_id).map(Self::Gaussian))
            .or_else(|| InvActId::of_fn(fn_id).map(Self::InvAct))
            .or_else(|| SplineId::of_fn(fn_id).map(Self::Spline))
            .or_else(|| (fn_id == chordal::ID).then_some(Self::Chordal))
            .or_else(|| FrameId::of_fn(fn_id).map(Self::Frame))
            .or_else(|| So3::of_fn(fn_id).map(Self::So3))
            .or_else(|| Geodesic::of_fn(fn_id).map(Self::Geodesic))
            .or_else(|| ChartId::of_fn(fn_id).map(Self::Chart))
            .or_else(|| Sen3::of_fn(fn_id).map(|(op, n)| Self::Sen3(op, n)))
            .or_else(|| Unswept::of_fn(fn_id).map(Self::Unswept))
            .or_else(|| Swept::of_fn(fn_id).map(Self::Swept))
    }
}

pub(crate) struct Helicoid;

impl Subject for Helicoid {
    fn name(&self) -> &str {
        "helicoid"
    }

    fn supports(&self, fn_id: &str) -> bool {
        ShippedId::parse(fn_id).is_some()
    }

    fn eval(&self, fn_id: &str, record: &Record, precision: Precision) -> Output {
        program::<f64, f32>(fn_id, record, precision)
    }
}

/// The shipped program at `D` (binary64) and `F` (binary32), for every id [`Helicoid`] supports.
/// [`Helicoid`] is it at `f64` and `f32`; a twin is it at a scalar with one variable changed, so
/// the dispatch it scores is the candidate's by construction.
pub(crate) fn program<D, F>(fn_id: &str, record: &Record, precision: Precision) -> Output
where
    D: Real<Mask = bool> + Into<f64>,
    F: Real<Mask = bool> + Into<f64>,
{
    let Some(id) = ShippedId::parse(fn_id) else {
        return Output::new();
    };
    match id {
        ShippedId::Linalg(id) => match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => id.answer::<F>(record),
        },
        ShippedId::Gamma(id) => match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => id.answer::<F>(record),
        },
        ShippedId::Sphere(id) => match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => id.answer::<F>(record),
        },
        ShippedId::Sim3(id) => match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => id.answer::<F>(record),
        },
        ShippedId::Gaussian(id) => match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => id.answer::<F>(record),
        },
        ShippedId::InvAct(id) => match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => id.answer::<F>(record),
        },
        ShippedId::Spline(id) => match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => id.answer::<F>(record),
        },
        ShippedId::Chordal => match precision {
            Precision::F64 => chordal::answer::<D>(record),
            Precision::F32 => chordal::answer::<F>(record),
        },
        ShippedId::Frame(id) => match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => id.answer::<F>(record),
        },
        // A plain `f32` run skips every `so3_*` id but `so3_from_matrix`; asking for another
        // by name at `f32` is the harness's error, not this subject's.
        ShippedId::So3(So3::FromMatrix) => match precision {
            Precision::F64 => So3::FromMatrix.answer::<D>(record),
            Precision::F32 => from_matrix::<F>(record),
        },
        ShippedId::So3(id) => match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => Output::new(),
        },
        // `f64` as for the other vector ids: the geodesic strata have no `@f32` twin.
        ShippedId::Geodesic(id) => match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => Output::new(),
        },
        // `f64`, as `0060` decision 8 states: no vector id has an `@f32` stratum.
        ShippedId::Chart(id) => match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => Output::new(),
        },
        // `f32` as for the `so3_*` ids: no vector id has an `@f32` stratum until a record
        // extends `0016`.
        ShippedId::Sen3(op, n) => match precision {
            Precision::F64 => sen3::at::<D>(op, n, record),
            Precision::F32 => Output::new(),
        },
        ShippedId::Unswept(id) => match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => id.answer::<F>(record),
        },
        ShippedId::Swept(id) => match precision {
            Precision::F64 => coeff::answer::<D>(id, record),
            Precision::F32 => coeff::answer::<F>(id, record),
        },
    }
}

/// The library's own host-`std` twin: this subject's program at [`Host`], whose transcendentals
/// are Rust `std`'s — the host's libm, so glibc on Linux — where a default build routes them
/// through the `libm` crate (D16).
///
/// `judge_with` reads a twin to attribute a domination failure to D16, and the twin it read could
/// only ever be `seeded:host-std`: the *stand-in's* program, which answers `exp`, `jr` and `jl`
/// and nothing else of `PHASE1.md` §10's. That left every `sen3_log`, `sen3_jr_inv` and
/// `sen3_jl_inv` failure unattributed, and attributed the rest through a program that is not the
/// one being judged. This twin is the candidate's own, for every id it answers, which is what
/// `judge_with`'s own words ask for — "the candidate's own program with one variable changed".
///
/// It is planted, so a plain `just conformance` skips it and no bar reads its rows: the envelope
/// comparing `helicoid` with a differently-rounded copy of itself would measure nothing.
pub(crate) struct HostStd;

impl Subject for HostStd {
    fn name(&self) -> &str {
        "helicoid:host-std"
    }

    /// Every id the candidate answers, so D16's price is measured wherever the candidate is scored.
    fn supports(&self, fn_id: &str) -> bool {
        Helicoid.supports(fn_id)
    }

    fn eval(&self, fn_id: &str, record: &Record, precision: Precision) -> Output {
        // `f64` alone, as `seeded:host-std` is: `std`'s `f32` transcendentals are not the host's
        // `f32` libm on every target (LLVM may widen), so an `f32` twin would change two things.
        if precision != Precision::F64 {
            return Output::new();
        }
        program::<Host, f32>(fn_id, record, precision)
    }
}

/// The shipped kernel's `subject_version`: the workspace version and the `libm` it linked, as
/// semver build metadata (`0034` plan step 2).
pub(crate) fn subject_version() -> String {
    format!(
        "{}+libm.{}",
        env!("CARGO_PKG_VERSION"),
        env!("HELICOID_LIBM_VERSION")
    )
}

pub(crate) fn host_std() -> Registered {
    let version = env!("CARGO_PKG_VERSION");
    Registered {
        version: format!("{version}@host-std"),
        version_f32: format!("{version}@host-std"),
        no_f32: Some(
            "the twin measures the host's binary64 transcendentals; `0016`'s `@f32` strata are \
             the coefficient ids' own"
                .to_string(),
        ),
        planted: true,
        subject: Box::new(HostStd),
    }
}

pub(crate) fn registered() -> Registered {
    let version = subject_version();
    Registered {
        version: version.clone(),
        version_f32: version,
        no_f32: None,
        subject: Box::new(Helicoid),
        planted: false,
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use helicoid_linalg::Dual;

    use super::*;
    use crate::conformance::corpus::{self, Record};
    use crate::conformance::corpus_dir;
    use crate::conformance::metric::{rule, Score};
    use crate::conformance::subject::registry;
    use crate::conformance::testkit::record;
    use crate::seeded::{d12, Seeded, Series, D1};

    type F32 = Dual<f32, 1>;

    /// Every record of `coeff_<id>` at `precision`: the strata without the suffix at binary64, the
    /// `@f32` ones at binary32.
    fn records(id: Swept, precision: Precision) -> Result<Vec<Record>, String> {
        let dir = corpus_dir()?;
        let fn_id = format!("coeff_{}", id.name());
        let entry = corpus::manifest(&dir)?
            .into_iter()
            .find(|e| e.fn_id == fn_id);
        let all = corpus::read(&dir, &entry.ok_or("no corpus file")?)?;
        let f32 = precision == Precision::F32;
        Ok(all
            .into_iter()
            .filter(|r| r.is_f32_stratum() == f32)
            .collect())
    }

    /// The largest score per stratum of `subject` on `id`, `None` for a non-finite record.
    fn maxima(
        subject: &dyn Subject,
        id: Swept,
        precision: Precision,
    ) -> Result<BTreeMap<String, Option<f64>>, String> {
        let fn_id = format!("coeff_{}", id.name());
        let rule = rule(&fn_id).ok_or("no rule")?;
        let mut out: BTreeMap<String, Option<f64>> = BTreeMap::new();
        for rec in records(id, precision)? {
            let answer = subject.eval(&fn_id, &rec, precision);
            let score = match rule.score(&rec, &answer, precision)? {
                Score::Finite(u) => Some(u),
                _ => None,
            };
            let slot = out.entry(rec.stratum).or_insert(Some(0.0));
            *slot = slot.zip(score).map(|(a, b)| a.max(b));
        }
        Ok(out)
    }

    /// Equal to the bit, but for the payload of a NaN, which Rust leaves unspecified.
    fn same(a: &Output, b: &Output) -> bool {
        let bits = |o: &Output| -> Vec<(String, Vec<u64>)> {
            let nan = f64::NAN.to_bits();
            let map = |x: &f64| if x.is_nan() { nan } else { x.to_bits() };
            o.iter()
                .map(|(k, v)| (k.clone(), v.iter().map(map).collect()))
                .collect()
        };
        bits(a) == bits(b)
    }

    #[test]
    fn the_registry_holds_helicoid_as_a_plain_subject_with_both_precisions() {
        let all = registry();
        let h = &all[0];
        assert_eq!((h.subject.name(), h.planted), ("helicoid", false));
        assert_eq!(h.version, subject_version());
        assert!(h.version.starts_with(env!("CARGO_PKG_VERSION")) && h.version.contains("+libm.0."));
        assert_eq!(h.version_at(Precision::F32), h.version_at(Precision::F64));
        assert!(h.no_f32.is_none());
        assert_eq!(
            all.iter()
                .filter(|r| r.subject.name() == "helicoid")
                .count(),
            1
        );
    }

    /// The library's twin answers the candidate's ids, at `f64` only, and its answers **differ** —
    /// so the swap reaches the group code and is a change, not a relabelling.
    ///
    /// The seeded twin's `the_scalar_differs_from_the_libm_crate_in_the_transcendentals_only`
    /// proves that of the scalar; this proves it of the path the groups take to it.
    #[test]
    fn the_library_twin_answers_every_candidate_id_and_differs_somewhere() -> Result<(), String> {
        let twin = HostStd;
        for (id, _) in So3::ALL {
            assert!(twin.supports(id), "{id}");
        }
        for id in Swept::ALL.map(|i| format!("coeff_{}", i.name())) {
            assert!(twin.supports(&id), "{id}");
        }
        for op in ["exp", "log", "ad", "jr", "jl", "jr_inv", "jl_inv"] {
            let id = format!("sen3_{op}_n2");
            assert!(twin.supports(&id), "{id}");
        }
        assert!(!twin.supports("so3_jl_jr"));
        // `Unswept`'s ids are not in the loop above: the twin must answer each, not only claim it,
        // or `just conformance-twin` stops on it.
        let alpha = record(&[("theta", &[0.5])], &[])?;
        assert!(twin.supports("coeff_alpha"));
        assert!(twin
            .eval("coeff_alpha", &alpha, Precision::F64)
            .contains_key("value"));
        // `GaussianId`'s too: answered, not only claimed, at a pose one unit from the mean.
        let sigma: Vec<f64> = (0..36)
            .map(|i| if i % 7 == 0 { 1.0 } else { 0.0 })
            .collect();
        let at = [1.0, 0.0, 0.0, 0.0];
        let gauss = record(
            &[
                ("q0", &at),
                ("x0", &[0.0; 3]),
                ("q1", &at),
                ("x1", &[1.0, 0.0, 0.0]),
                ("side", &[0.0]),
                ("Sigma", &sigma),
            ],
            &[],
        )?;
        for (id, _) in GaussianId::ALL {
            assert!(twin.supports(id), "{id}");
        }
        // `InvActId`'s, answered: `0103`'s four fields at the identity.
        let at_rest = record(
            &[("q", &at), ("x", &[1.0, 2.0, 3.0]), ("p", &[1.5, 2.0, 3.0])],
            &[],
        )?;
        for (id, field) in InvActId::ALL.map(|(n, i)| (n, i.value_field())) {
            assert!(twin.supports(id), "{id}");
            let out = twin.eval(id, &at_rest, Precision::F64);
            for key in [field, "Jr", "Jl", "Jp"] {
                assert!(out.contains_key(key), "{id} {key}");
            }
        }
        let d2 = twin.eval("gaussian_mahalanobis_se3", &gauss, Precision::F64);
        assert_eq!(
            (d2.get("d2"), d2.get("valid")),
            (Some(&vec![1.0]), Some(&vec![1.0]))
        );
        // Sampled, not one point: two libms agreeing to the bit at a given argument is ordinary,
        // so a single quaternion would make this test a property of the host's libc. The claim is
        // that *some* `θ` differs, which is what `host::the_scalar_differs_from_the_libm_crate_
        // in_the_transcendentals_only` asserts of the scalar; this asserts it of the group path.
        let mut state = 0x9E37_79B9_7F4A_7C15_u64;
        let mut next = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        let bits = |o: &Output| o["tau"].iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        let mut differed = 0usize;
        for _ in 0..2000 {
            // A unit quaternion at a random `θ` in `(0, π)` about a random axis, so `Log` is on
            // its exact arm and reaches `atan2`.
            let theta = core::f64::consts::PI * next();
            let v = [next() - 0.5, next() - 0.5, next() - 0.5];
            let n = v
                .iter()
                .map(|c| c * c)
                .sum::<f64>()
                .sqrt()
                .max(f64::MIN_POSITIVE);
            let (sin, cos) = (theta * 0.5).sin_cos();
            let q = [cos, sin * v[0] / n, sin * v[1] / n, sin * v[2] / n];
            let rec = record(&[("q", &q), ("x", &[0.5, -2.0, 0.25])], &[])?;
            let (mine, theirs) = (
                Helicoid.eval("sen3_log_n1", &rec, Precision::F64),
                twin.eval("sen3_log_n1", &rec, Precision::F64),
            );
            assert_eq!(mine.keys().collect::<Vec<_>>(), ["tau"]);
            assert_eq!(theirs.keys().collect::<Vec<_>>(), ["tau"]);
            differed += usize::from(bits(&mine) != bits(&theirs));
        }
        assert!(differed > 0, "the swap changed nothing over 2000 draws");
        let rec = record(
            &[("q", &[1.0, 0.0, 0.0, 0.0]), ("x", &[0.5, -2.0, 0.25])],
            &[],
        )?;
        // `f64` only, for the reason the subject's doc gives.
        assert!(twin.eval("sen3_log_n1", &rec, Precision::F32).is_empty());
        assert!(twin.eval("so3_exp", &rec, Precision::F32).is_empty());
        Ok(())
    }

    /// `0103`'s four fields at the identity rotation, where every entry is a hand value: the
    /// column-major order, the `3 x 6` width, the `−I` and `−Rᵀ` blocks, and both precisions.
    #[test]
    fn the_inverse_action_writes_its_four_fields_column_major() -> Result<(), String> {
        let rec = record(
            &[
                ("q", &[1.0, 0.0, 0.0, 0.0]),
                ("x", &[1.0, 2.0, 3.0]),
                ("p", &[1.5, 2.0, 3.0]),
            ],
            &[],
        )?;
        let neg_i = [-1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, -1.0];
        // `[x]_×` at `x = p − t = (0.5, 0, 0)`, and `[p]_×`, column by column.
        let hat_x = [0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, -0.5, 0.0];
        let hat_p = [0.0, 3.0, -2.0, -3.0, 0.0, 1.5, 2.0, -1.5, 0.0];
        let eye = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
        for precision in [Precision::F64, Precision::F32] {
            let se3 = Helicoid.eval("se3_inv_act", &rec, precision);
            assert_eq!(se3["Xinv_p"], vec![0.5, 0.0, 0.0]);
            assert_eq!(se3["Jr"], [hat_x, neg_i].concat());
            assert_eq!(se3["Jl"], [hat_p, neg_i].concat());
            assert_eq!(se3["Jp"], eye.to_vec());
        }
        let so3 = Helicoid.eval("so3_inv_act", &rec, Precision::F64);
        assert_eq!(so3["Rinv_p"], vec![1.5, 2.0, 3.0]);
        assert_eq!(so3["Jr"], hat_p.to_vec());
        assert_eq!(so3["Jl"], hat_p.to_vec());
        assert_eq!(so3["Jp"], eye.to_vec());
        Ok(())
    }

    #[test]
    fn helicoid_supports_the_coefficient_and_so3_ids_and_answers_nothing_it_cannot(
    ) -> Result<(), String> {
        for id in Swept::ALL {
            assert!(Helicoid.supports(&format!("coeff_{}", id.name())), "{id:?}");
        }
        // Every `so3_*` id the corpus holds, and every `sen3_*` one (`PHASE3.md` §5).
        for (id, _) in So3::ALL {
            assert!(Helicoid.supports(id), "{id}");
        }
        for op in ["exp", "log", "ad", "jr", "jl", "jr_inv", "jl_inv"] {
            for n in 1..=3 {
                let id = format!("sen3_{op}_n{n}");
                assert!(Helicoid.supports(&id), "{id}");
            }
        }
        for id in [
            "coeff_",
            "coeff_f",
            "coeff_series",
            "so3_jl_jr",
            // A width the corpus does not hold, and an op that is not one.
            "sen3_exp_n4",
            "sen3_exp_n0",
            "sen3_adjoint_n1",
            "sen3_exp",
        ] {
            assert!(!Helicoid.supports(id), "{id}");
            let rec = record(&[("theta", &[0.5]), ("n", &[0.5]), ("w", &[1.0])], &[])?;
            assert!(Helicoid.eval(id, &rec, Precision::F64).is_empty(), "{id}");
        }
        // An `so3_*` id reads `phi`, `q`, `p` or `R`; a record without them is answered with
        // nothing, and every one of them is answered with nothing at `f32`, where no `@f32`
        // stratum exists for a vector id.
        let empty = record(&[("theta", &[0.5])], &[])?;
        for (id, _) in So3::ALL {
            assert!(Helicoid.eval(id, &empty, Precision::F64).is_empty(), "{id}");
            assert!(Helicoid.eval(id, &empty, Precision::F32).is_empty(), "{id}");
        }
        // Every `sen3_*` id: the fields the corpus names, the dense width, nothing from a record
        // without its input or at `f32`, and -- for `Ad` at the identity rotation, where the
        // adjoint is `I + ε[x]_×` -- the column-major order and the block the corpus puts it in.
        for n in 1..=3usize {
            let d = 3 + 3 * n;
            let tau: Vec<f64> = (0..d).map(|i| 0.1 * (i as f64 + 1.0)).collect();
            let x: Vec<f64> = (0..3 * n).map(|i| 0.25 * (i as f64 + 1.0)).collect();
            let rec = record(
                &[("tau", &tau), ("q", &[1.0, 0.0, 0.0, 0.0]), ("x", &x)],
                &[],
            )?;
            for (op, field, len) in [
                ("exp", "q", 4),
                ("log", "tau", d),
                ("ad", "Ad", d * d),
                ("jr", "J", d * d),
                ("jl", "J", d * d),
                ("jr_inv", "J", d * d),
                ("jl_inv", "J", d * d),
            ] {
                let id = format!("sen3_{op}_n{n}");
                let out = Helicoid.eval(&id, &rec, Precision::F64);
                let keys: Vec<&str> = out.keys().map(String::as_str).collect();
                let want: Vec<&str> = match op {
                    "exp" => vec!["q", "x"],
                    _ => vec![field],
                };
                assert_eq!(keys, want, "{id}");
                assert_eq!(out[field].len(), len, "{id}");
                assert!(Helicoid.eval(&id, &rec, Precision::F32).is_empty(), "{id}");
                assert!(
                    Helicoid.eval(&id, &empty, Precision::F64).is_empty(),
                    "{id}"
                );
            }
            // `[x₁]_×` sits at block row 1, block column 0: entries `(4, 0)` and `(5, 0)` of the
            // dense matrix are `x_z` and `−x_y`, at flat indices `4` and `5` column-major.
            let ad = Helicoid.eval(&format!("sen3_ad_n{n}"), &rec, Precision::F64);
            assert_eq!(ad["Ad"][4].to_bits(), x[2].to_bits(), "n{n}");
            assert_eq!(ad["Ad"][5].to_bits(), (-x[1]).to_bits(), "n{n}");
            assert_eq!(ad["Ad"][0].to_bits(), 1.0_f64.to_bits(), "n{n}");
        }
        // `r` reads `n` and `w`, the others `theta`; a record without them is answered with nothing.
        let theta = record(&[("theta", &[0.5])], &[])?;
        let nw = record(&[("n", &[0.5]), ("w", &[1.0])], &[])?;
        for precision in [Precision::F64, Precision::F32] {
            assert!(Helicoid.eval("coeff_r", &theta, precision).is_empty());
            assert!(Helicoid.eval("coeff_k", &nw, precision).is_empty());
            let out = Helicoid.eval("coeff_r", &nw, precision);
            assert_eq!(out.keys().collect::<Vec<_>>(), ["d_branch", "value"]);
            let out = Helicoid.eval("coeff_e", &theta, precision);
            assert_eq!(out.keys().collect::<Vec<_>>(), ["d_branch", "value"]);
        }
        // An `f32` subject receives a binary32 or nothing: 0.1 is no binary32, and is not rounded.
        let tenth = record(&[("theta", &[0.1])], &[])?;
        assert!(Helicoid.eval("coeff_k", &tenth, Precision::F32).is_empty());
        assert_eq!(Helicoid.eval("coeff_k", &tenth, Precision::F64).len(), 2);
        Ok(())
    }

    #[test]
    fn helicoid_is_the_seeded_correct_kernel_bit_for_bit_at_both_precisions() -> Result<(), String>
    {
        // The two kernels share every candidate (`the_shipped_arms_are_the_seeded_arms_bit_for_bit`
        // and the two committed sweeps), so they agree on every record, in value and derivative.
        let correct = Seeded::generated();
        let mut n = 0;
        for precision in [Precision::F64, Precision::F32] {
            for id in Swept::ALL {
                let fn_id = format!("coeff_{}", id.name());
                for rec in records(id, precision)? {
                    let (h, c) = (
                        Helicoid.eval(&fn_id, &rec, precision),
                        correct.eval(&fn_id, &rec, precision),
                    );
                    assert!(
                        !h.is_empty() && same(&h, &c),
                        "{fn_id} {precision:?} {}",
                        rec.stratum
                    );
                    n += 1;
                }
            }
        }
        // Seven ids of 3420 records and `coeff_r` of 3426, over both precisions.
        assert_eq!(n, 7 * 3420 + 3426);
        Ok(())
    }

    #[test]
    fn no_record_of_any_stratum_scores_non_finite_at_either_precision() -> Result<(), String> {
        for precision in [Precision::F64, Precision::F32] {
            for id in Swept::ALL {
                for (stratum, max) in maxima(&Helicoid, id, precision)? {
                    let max = max.ok_or(format!("{id:?} {precision:?} {stratum}: non-finite"))?;
                    assert!(max.is_finite() && max >= 0.0, "{id:?} {stratum}: {max}");
                }
            }
        }
        Ok(())
    }

    /// The strata on which the prior (four terms below `z = 0.01`) has a smaller maximum than
    /// `helicoid`, as `(id, precision, stratum)`. It is `tf_tree`'s D12 for `a`, `b`, `c`; for `k`,
    /// `d`, `e` and `cos θ/2` D12 applied to a coefficient it was not defined for, and for `r`
    /// `(4 terms, s < 0.01)`, `θ = 0.2` and not D12's (0014 (draft) questions 10 and 29).
    fn prior_wins() -> Result<Vec<(&'static str, Precision, String)>, String> {
        let dir = corpus_dir()?;
        let (s64, s32) = (Series::<D1>::load(&dir)?, Series::<F32>::load(&dir)?);
        let prior64 = Seeded::uniform(&s64, d12(&s64)?);
        let prior32 = Seeded::uniform_f32(&s32, d12(&s32)?);
        let mut wins = Vec::new();
        for precision in [Precision::F64, Precision::F32] {
            for id in Swept::ALL {
                let prior = match precision {
                    Precision::F64 => &prior64,
                    Precision::F32 => &prior32,
                };
                let (h, p) = (
                    maxima(&Helicoid, id, precision)?,
                    maxima(prior, id, precision)?,
                );
                for (stratum, h) in h {
                    if p[&stratum].zip(h).is_some_and(|(p, h)| p < h) {
                        wins.push((id.name(), precision, stratum));
                    }
                }
            }
        }
        Ok(wins)
    }

    /// **One stratum, at `θ = π − 0.1`, and no other.** `0039` lifted the sweep's grid to span
    /// the domain and the term cap to the corpus's series length, and the nine strata where the
    /// `tf_tree` D12 prior used to beat `helicoid` — all of them `cos θ/2`, where the old switch
    /// sat at `θ < 7.5e-8` because every candidate under `theta:1e0`'s objective tied — are gone:
    /// `cos θ/2`'s switch is now `z = 5.23` at `f64`, so the series arm serves the small-angle
    /// strata the prior used to win.
    ///
    /// What is left is near `π`, where the prior's four-term series below `θ = 0.1` is not what
    /// decides. A stratum's maximum is what the bars compare (D8), the sweep's objective one
    /// maximum over all of them: open, 0014 (draft) question 30. Since `0089` the two that
    /// were left, `b` at `f64` and `d` at `f32`, are gone, and one is new: `c` at `f32`, whose
    /// switch the sweep lifted to `z = 9.65`, so `helicoid` is on its series at `θ = π − 0.1` and
    /// the prior on its exact arm, the margin in the derivative lane.
    #[test]
    fn the_prior_beats_helicoid_near_pi_on_one_stratum_and_on_no_other() -> Result<(), String> {
        let want = [("c", Precision::F32, "theta:pi-1e-1@f32")];
        let mut got = prior_wins()?;
        got.sort_by(|a, b| (a.0, a.2.clone()).cmp(&(b.0, b.2.clone())));
        let mut want = want.map(|(c, p, s)| (c, p, s.to_string())).to_vec();
        want.sort_by(|a, b| (a.0, a.2.clone()).cmp(&(b.0, b.2.clone())));
        assert_eq!(got, want);
        Ok(())
    }
}
