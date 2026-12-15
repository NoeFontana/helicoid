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

use helicoid::__sweep as k;
use helicoid::{
    Chart, Decoupled, Gaussian, Jac, Left, LieGroup, Quat, Right, RnTangent, S2Chart, SEn3,
    SEn3Jac, SEn3Tangent, Screw, Sim3, Sim3Tangent, Tangent, Twist, WorldTranslation, S2, SE3, SO3,
};
use helicoid_linalg::{
    chol, chol_solve, eig3, eig_sym, nearest_rotation, rq3, solve_cubic, svd3, Dual, Mat3, Matrix,
    Precision, Real, StridedMut, Vec3, Vector,
};

use crate::conformance::corpus::{exact_f32, Record};
use crate::conformance::subject::{Output, Registered, Subject};
use crate::seeded::{exact_input, input, Coeff, Host, Input, Swept};

mod chordal;
mod composed_inv_act;
mod exp_gamma;
pub(crate) mod frame;
mod homogeneous_r;
mod libm_atan2;
mod r_times_u;
pub(crate) mod spline;

use spline::SplineId;

pub(crate) use chordal::{chordal_inputs, chordal_out};
pub(crate) use composed_inv_act::registered as composed_inv_act_twin;
pub(crate) use homogeneous_r::registered as homogeneous_r_twin;
pub(crate) use libm_atan2::registered as libm_atan2_twin;
pub(crate) use r_times_u::registered as r_times_u_twin;

/// The group of `id` at `x`, as the shipped kernel evaluates it.
pub(crate) fn shipped<S: Real>(id: Swept, x: Input<Dual<S, 1>>) -> Dual<S, 1> {
    match id {
        Swept::Coeff(Coeff::K) => k::exp_coeffs(x.z).0,
        Swept::CosHalf => k::exp_coeffs(x.z).1,
        Swept::Coeff(Coeff::A) => k::jr_coeffs(x.z).0,
        Swept::Coeff(Coeff::B) => k::jr_coeffs(x.z).1,
        Swept::Coeff(Coeff::C) => k::jr_inv_coeff(x.z),
        Swept::Coeff(Coeff::D) => k::q_coeffs(x.z).1,
        Swept::Coeff(Coeff::E) => k::q_coeffs(x.z).2,
        Swept::R => k::log_ratio(x.z, x.w),
    }
}

/// An `so3_*` id this subject answers.
///
/// An enum with an exhaustive `answer`, not a `&str` match with a `_` arm. The `&str` form had two
/// levels of catch-all: an id added to the supported list without its own arm fell through `eval`
/// into the Jacobian helper and through *that* into `jl_inv`, so the harness would write a scored,
/// committed conformance row labelled with the new id and holding `J_l⁻¹` — no error, no empty
/// output, nothing to notice. Here the same mistake is a non-exhaustive `match`.
#[derive(Clone, Copy)]
enum So3 {
    Exp,
    Log,
    Act,
    FromMatrix,
    Jr,
    Jl,
    JrInv,
    JlInv,
}

impl So3 {
    /// Every `so3_*` id the corpus holds (`PHASE1.md` §4.3), with its name.
    const ALL: [(&'static str, So3); 8] = [
        ("so3_exp", So3::Exp),
        ("so3_log", So3::Log),
        ("so3_act", So3::Act),
        ("so3_from_matrix", So3::FromMatrix),
        ("so3_jr", So3::Jr),
        ("so3_jl", So3::Jl),
        ("so3_jr_inv", So3::JrInv),
        ("so3_jl_inv", So3::JlInv),
    ];

    fn of_fn(fn_id: &str) -> Option<Self> {
        lookup(&Self::ALL, fn_id)
    }

    /// The shipped answer at `S`; nothing when the record holds no usable input.
    ///
    /// `f64` only, by the `From<f64>` bound, which `f32` does not implement: of these ids only
    /// `so3_from_matrix` has `@f32` strata (`0085`), and [`from_matrix`] answers it at both.
    fn answer<S: Real + Into<f64> + From<f64>>(self, record: &Record) -> Output {
        match self {
            So3::Exp => {
                let Some(phi) = vec3_of::<S>(record, "phi") else {
                    return Output::new();
                };
                // Through `read_dense`, so the dense order the corpus writes is the one §1 states
                // and not this file's reading of it (`API.md` R3).
                let tau = <SO3<S> as LieGroup<S>>::Tangent::read_dense(&phi.0);
                let q = SO3::<S>::exp(&tau).quat();
                quat_out(&q)
            }
            So3::Log => {
                let Some(q) = quat_of::<S>(record, "q") else {
                    return Output::new();
                };
                let mut phi = [S::zero(); 3];
                SO3::from_quat_unchecked(q).log().write_dense(&mut phi);
                Output::from([("phi".to_string(), phi.map(Into::into).to_vec())])
            }
            So3::Act => {
                let (Some(q), Some(p)) = (quat_of::<S>(record, "q"), vec3_of::<S>(record, "p"))
                else {
                    return Output::new();
                };
                // §3.3 as written, so a non-unit `q` gives `to_matrix`'s `(1 + η)R − ηI` rather
                // than its normalization; `SO3::act`'s *Domain* has the measured gap.
                let rp = SO3::from_quat_unchecked(q).act(p);
                Output::from([("Rp".to_string(), rp.0.map(Into::into).to_vec())])
            }
            So3::FromMatrix => from_matrix::<S>(record),
            So3::Jr | So3::Jl | So3::JrInv | So3::JlInv => {
                let Some(phi) = vec3_of::<S>(record, "phi") else {
                    return Output::new();
                };
                let tau = <SO3<S> as LieGroup<S>>::Tangent::read_dense(&phi.0);
                let j = match self {
                    So3::Jr => SO3::<S>::jr(&tau),
                    So3::Jl => SO3::<S>::jl(&tau),
                    So3::JrInv => SO3::<S>::jr_inv(&tau),
                    _ => SO3::<S>::jl_inv(&tau),
                };
                jac_out(&j)
            }
        }
    }
}

/// `so3_from_matrix` at `S`: the matrix column-major, as the record's sibling `shape` says
/// (`PHASE1.md` §4.3), and exactly a binary32 in an `@f32` stratum.
fn from_matrix<S: Real + Into<f64>>(record: &Record) -> Output {
    let Some(m) = matrix::<S, 3>(record, "R") else {
        return Output::new();
    };
    quat_out(&SO3::<S>::from_matrix(&m).quat())
}

/// The quaternion a record holds under `key`, built from its fields.
///
/// Not through `Quat::from_wxyz_unchecked`, whose `debug_assert!` would reject the `q:nonunit` and
/// `q:w0` strata that `so3_log` and `so3_act` carry on purpose, and would make the scale
/// invariance §3.2 states unreachable from the corpus.
fn quat_of<S: Real + From<f64>>(record: &Record, key: &str) -> Option<Quat<S>> {
    let &[w, x, y, z] = record.input(key)?.first_chunk::<4>()?;
    Some(Quat {
        w: S::from(w),
        x: S::from(x),
        y: S::from(y),
        z: S::from(z),
    })
}

/// A `3`-vector a record holds under `key`.
fn vec3_of<S: Real + From<f64>>(record: &Record, key: &str) -> Option<Vector<S, 3>> {
    let &[a, b, c] = record.input(key)?.first_chunk::<3>()?;
    Some(Vector([a, b, c].map(S::from)))
}

/// `q` as the corpus holds it, `w` first (`NUMERICS.md` §1).
fn quat_out<S: Real + Into<f64>>(q: &Quat<S>) -> Output {
    Output::from([(
        "q".to_string(),
        [q.w, q.x, q.y, q.z].map(Into::into).to_vec(),
    )])
}

/// `J` as the corpus holds it: the dense `3 x 3`, column-major (`PHASE1.md` §4.3), through
/// `Jac::write_dense` -- the shipped path a consumer takes, structural zeros included.
fn jac_out<S: Real + Into<f64>>(j: &Mat3<S>) -> Output {
    let mut buf = [S::zero(); 9];
    Jac::<S, <SO3<S> as LieGroup<S>>::Tangent>::write_dense(
        j,
        &mut StridedMut::col_major(&mut buf, 3, 3),
    );
    Output::from([("J".to_string(), buf.map(Into::into).to_vec())])
}

/// The subject's answer at `S`: the value and `d/dz`, widened exactly to binary64; nothing when the
/// record holds no usable input.
fn answer<S: Real + Into<f64>>(id: Swept, record: &Record) -> Output {
    let Some(x) = input::<S>(id, record) else {
        return Output::new();
    };
    let r = shipped(id, x.seed());
    Output::from([
        ("value".to_string(), vec![r.v.into()]),
        ("d_branch".to_string(), r.d.map(Into::into).to_vec()),
    ])
}

/// What a `sen3_*` id computes (`docs/PHASE3.md` §5).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Sen3 {
    Exp,
    Log,
    Ad,
    Jr,
    Jl,
    JrInv,
    JlInv,
}

impl Sen3 {
    /// `(op, N)` of `sen3_<op>_n<N>`; `None` for every other id. The same spelling the seeded
    /// subject parses (`seeded::se3::parse`), extended by the ids only the library answers.
    fn of_fn(fn_id: &str) -> Option<(Self, usize)> {
        let (op, n) = fn_id.strip_prefix("sen3_")?.rsplit_once("_n")?;
        let op = match op {
            "exp" => Self::Exp,
            "log" => Self::Log,
            "ad" => Self::Ad,
            "jr" => Self::Jr,
            "jl" => Self::Jl,
            "jr_inv" => Self::JrInv,
            "jl_inv" => Self::JlInv,
            _ => return None,
        };
        let n = match n {
            "1" => 1,
            "2" => 2,
            "3" => 3,
            _ => return None,
        };
        Some((op, n))
    }
}

/// The group a record holds under the keys `(q, x)`, at `N`.
///
/// The keys are parameters because the geodesic ids hold two poses per record, `(q0, x0)` and
/// `(q1, x1)` (`PHASE1.md` §4.3), and one builder for all three is one place for the
/// `from_quat_unchecked` reading below to live.
fn sen3_of<S: Real + From<f64>, const N: usize>(
    record: &Record,
    qk: &str,
    xk: &str,
) -> Option<SEn3<S, N>> {
    let q = quat_of::<S>(record, qk)?;
    let x = record.input(xk).filter(|x| x.len() == 3 * N)?;
    let cols = core::array::from_fn(|i| Vector(core::array::from_fn(|r| S::from(x[3 * i + r]))));
    // Not through `Quat::from_wxyz_unchecked`'s assert, as `quat_of` says: the `q:*` strata carry
    // quaternions that are unit only to rounding on purpose.
    Some(SEn3::from_parts(SO3::from_quat_unchecked(q), cols))
}

/// The dense `(3 + 3N)`-square matrix of a `SEn3Jac` under `field`, column-major as the corpus
/// holds it (`PHASE1.md` §4.3), through `Jac::write_dense` -- the shipped path, structural zeros
/// included.
///
/// `field` is a parameter because the corpus names the adjoint `Ad` and the Jacobians `J`: building
/// one key and renaming it would answer `{"Ad": []}` on a mismatch, which is non-empty, so the
/// harness would score a committed row holding no numbers -- the silent-mislabel failure this
/// module's `So3` note is about.
fn sen3_jac_out<S: Real + Into<f64>, const N: usize>(field: &str, j: &SEn3Jac<S, N>) -> Output {
    let d = 3 + 3 * N;
    let mut buf = vec![S::zero(); d * d];
    Jac::<S, SEn3Tangent<S, N>>::write_dense(j, &mut StridedMut::col_major(&mut buf, d, d));
    Output::from([(
        field.to_string(),
        buf.into_iter().map(Into::into).collect::<Vec<f64>>(),
    )])
}

/// The shipped answer of `op` at `N`, or nothing when the record holds no usable input.
fn sen3_answer<S: Real + Into<f64> + From<f64>, const N: usize>(
    op: Sen3,
    record: &Record,
) -> Output {
    let flat = |v: Vec<Vec3<S>>| {
        v.into_iter()
            .flat_map(|c| c.0)
            .map(Into::into)
            .collect::<Vec<f64>>()
    };
    match op {
        Sen3::Exp => {
            let Some(tau) = record.input("tau").filter(|t| t.len() == 3 + 3 * N) else {
                return Output::new();
            };
            // Through `read_dense`, so the dense order is §1's and not this file's reading of it.
            let tau: Vec<S> = tau.iter().map(|&t| S::from(t)).collect();
            let x = SEn3::<S, N>::exp(&SEn3Tangent::read_dense(&tau));
            let (r, cols) = x.parts();
            let mut out = quat_out(&r.quat());
            out.insert("x".to_string(), flat(cols.to_vec()));
            out
        }
        Sen3::Log => {
            let Some(x) = sen3_of::<S, N>(record, "q", "x") else {
                return Output::new();
            };
            let mut tau = vec![S::zero(); 3 + 3 * N];
            x.log().write_dense(&mut tau);
            Output::from([(
                "tau".to_string(),
                tau.into_iter().map(Into::into).collect::<Vec<f64>>(),
            )])
        }
        Sen3::Ad => {
            let Some(x) = sen3_of::<S, N>(record, "q", "x") else {
                return Output::new();
            };
            sen3_jac_out("Ad", &x.adjoint())
        }
        Sen3::Jr | Sen3::Jl | Sen3::JrInv | Sen3::JlInv => {
            let Some(tau) = record.input("tau").filter(|t| t.len() == 3 + 3 * N) else {
                return Output::new();
            };
            let tau: Vec<S> = tau.iter().map(|&t| S::from(t)).collect();
            let tau = SEn3Tangent::<S, N>::read_dense(&tau);
            // Every arm spelled, no `_`: a variant added to the outer pattern without its own arm
            // here would otherwise be answered with `J_l⁻¹` under its own name, which is the
            // mislabel the `So3` note above describes. A non-exhaustive match is a build error.
            let j = match op {
                Sen3::Jr => SEn3::<S, N>::jr(&tau),
                Sen3::Jl => SEn3::<S, N>::jl(&tau),
                Sen3::JrInv => SEn3::<S, N>::jr_inv(&tau),
                Sen3::JlInv => SEn3::<S, N>::jl_inv(&tau),
                Sen3::Exp | Sen3::Log | Sen3::Ad => return Output::new(),
            };
            sen3_jac_out("J", &j)
        }
    }
}

/// [`sen3_answer`] at the `N` the id names: `N` is a const parameter, so the three widths the
/// corpus holds are three instantiations and the dispatch is this match.
fn sen3_at<S: Real + Into<f64> + From<f64>>(op: Sen3, n: usize, record: &Record) -> Output {
    match n {
        1 => sen3_answer::<S, 1>(op, record),
        2 => sen3_answer::<S, 2>(op, record),
        3 => sen3_answer::<S, 3>(op, record),
        _ => Output::new(),
    }
}

/// A geodesic id this subject answers (`PHASE4.md` §4).
///
/// An enum with an exhaustive `answer`, for the reason the [`So3`] note gives: a `_` arm once
/// scored a committed row under the wrong id's name.
#[derive(Clone, Copy)]
enum Geodesic {
    So3,
    Se3,
}

impl Geodesic {
    const ALL: [(&'static str, Geodesic); 2] = [
        ("so3_geodesic", Geodesic::So3),
        ("se3_geodesic", Geodesic::Se3),
    ];

    fn of_fn(fn_id: &str) -> Option<Self> {
        lookup(&Self::ALL, fn_id)
    }

    /// The shipped answer at `S`; nothing when the record holds no usable input.
    ///
    /// The poses reach the group as the corpus holds them, through `from_quat_unchecked`: the
    /// reference is the geodesic between the two rotations the records *denote*, so it normalizes
    /// both, and a program carrying the stored quaternion reads about half an `u` of `‖q‖² − 1`
    /// for it. That difference is the shipped behaviour and is what the row measures.
    fn answer<S: Real + Into<f64> + From<f64>>(self, record: &Record) -> Output {
        let Some(&[t]) = record.input("t").and_then(|v| v.first_chunk::<1>()) else {
            return Output::new();
        };
        let t = S::from(t);
        match self {
            Geodesic::So3 => {
                let (Some(q0), Some(q1)) = (quat_of::<S>(record, "q0"), quat_of::<S>(record, "q1"))
                else {
                    return Output::new();
                };
                let (x0, x1) = (SO3::from_quat_unchecked(q0), SO3::from_quat_unchecked(q1));
                quat_out(&SO3::geodesic(&x0, &x1, t).quat())
            }
            Geodesic::Se3 => {
                let (Some(x0), Some(x1)) = (
                    sen3_of::<S, 1>(record, "q0", "x0"),
                    sen3_of::<S, 1>(record, "q1", "x1"),
                ) else {
                    return Output::new();
                };
                let (r, cols) = SEn3::<S, 1>::geodesic(&x0, &x1, t).parts();
                let mut out = quat_out(&r.quat());
                out.insert("x".to_string(), cols[0].0.map(Into::into).to_vec());
                out
            }
        }
    }
}

/// An SE(3) chart id this subject answers (`0060` decision 8): `se3_<chart>_{retract,local}`,
/// through the chart types a consumer calls.
///
/// An enum with an exhaustive `answer`, for the reason the [`So3`] note gives.
#[derive(Clone, Copy)]
enum ChartId {
    ScrewRetract,
    ScrewLocal,
    DecoupledRetract,
    DecoupledLocal,
    WorldRetract,
    WorldLocal,
}

impl ChartId {
    const ALL: [(&'static str, ChartId); 6] = [
        ("se3_screw_retract", ChartId::ScrewRetract),
        ("se3_screw_local", ChartId::ScrewLocal),
        ("se3_decoupled_retract", ChartId::DecoupledRetract),
        ("se3_decoupled_local", ChartId::DecoupledLocal),
        ("se3_world_retract", ChartId::WorldRetract),
        ("se3_world_local", ChartId::WorldLocal),
    ];

    fn of_fn(fn_id: &str) -> Option<Self> {
        lookup(&Self::ALL, fn_id)
    }

    /// The shipped answer at `S`; nothing when the record holds no usable input. The poses reach
    /// the group through `from_quat_unchecked`, as the geodesic's do.
    fn answer<S: Real + Into<f64> + From<f64>>(self, record: &Record) -> Output {
        match self {
            ChartId::ScrewRetract => chart_retract::<S, Screw<S>>(record),
            ChartId::ScrewLocal => chart_local::<S, Screw<S>>(record),
            ChartId::DecoupledRetract => chart_retract::<S, Decoupled<S>>(record),
            ChartId::DecoupledLocal => chart_local::<S, Decoupled<S>>(record),
            ChartId::WorldRetract => chart_retract::<S, WorldTranslation<S>>(record),
            ChartId::WorldLocal => chart_local::<S, WorldTranslation<S>>(record),
        }
    }
}

fn chart_retract<S, C>(record: &Record) -> Output
where
    S: Real + Into<f64> + From<f64>,
    C: Chart<S, SE3<S>, Tangent = Twist<S>>,
{
    let (Some(x), Some(tau)) = (
        sen3_of::<S, 1>(record, "q0", "x0"),
        record.input("tau").filter(|t| t.len() == 6),
    ) else {
        return Output::new();
    };
    let tau: Vec<S> = tau.iter().map(|&t| S::from(t)).collect();
    let (r, cols) = C::at(&x).retract(&Twist::read_dense(&tau)).parts();
    let mut out = quat_out(&r.quat());
    out.insert("x".to_string(), cols[0].0.map(Into::into).to_vec());
    out
}

fn chart_local<S, C>(record: &Record) -> Output
where
    S: Real + Into<f64> + From<f64>,
    C: Chart<S, SE3<S>, Tangent = Twist<S>>,
{
    let (Some(x), Some(y)) = (
        sen3_of::<S, 1>(record, "q0", "x0"),
        sen3_of::<S, 1>(record, "q1", "x1"),
    ) else {
        return Output::new();
    };
    let mut tau = [S::zero(); 6];
    C::at(&x).local(&y).write_dense(&mut tau);
    let tau = tau.map(Into::into);
    Output::from([
        ("phi".to_string(), tau[..3].to_vec()),
        ("rho".to_string(), tau[3..].to_vec()),
    ])
}

/// An id of `0056` this subject answers: the routines D7 did not reach, at both precisions.
///
/// An enum with an exhaustive `answer`, for the reason the [`So3`] note gives.
#[derive(Clone, Copy)]
enum Linalg {
    SolveCubic,
    Eig3,
    EigSym4,
    EigSym9,
    EigSym16,
    EigSym24,
    EigSym40,
    EigSym64,
    Svd3,
    NearestRotation,
    Rq3,
    Chol3,
    Chol6,
    CholSolve3,
    CholSolve6,
    Mat2Inverse,
    Renormalize,
    Sqrt,
    Cbrt,
    Acos,
    Exp,
    ExpM1,
    SinCos,
    Atan2,
    Div,
    RoundFromF64,
}

impl Linalg {
    const ALL: [(&'static str, Linalg); 26] = [
        ("solve_cubic", Linalg::SolveCubic),
        ("eig3", Linalg::Eig3),
        ("eig_sym_n4", Linalg::EigSym4),
        ("eig_sym_n9", Linalg::EigSym9),
        ("eig_sym_n16", Linalg::EigSym16),
        ("eig_sym_n24", Linalg::EigSym24),
        ("eig_sym_n40", Linalg::EigSym40),
        ("eig_sym_n64", Linalg::EigSym64),
        ("svd3", Linalg::Svd3),
        ("nearest_rotation", Linalg::NearestRotation),
        ("rq3", Linalg::Rq3),
        ("chol_n3", Linalg::Chol3),
        ("chol_n6", Linalg::Chol6),
        ("chol_solve_n3", Linalg::CholSolve3),
        ("chol_solve_n6", Linalg::CholSolve6),
        ("mat2_inverse_adj", Linalg::Mat2Inverse),
        ("quat_renormalize", Linalg::Renormalize),
        ("real_sqrt", Linalg::Sqrt),
        ("real_cbrt", Linalg::Cbrt),
        ("real_acos", Linalg::Acos),
        ("real_exp", Linalg::Exp),
        ("real_expm1", Linalg::ExpM1),
        ("real_sin_cos", Linalg::SinCos),
        ("real_atan2", Linalg::Atan2),
        ("real_div", Linalg::Div),
        ("real_round_from_f64", Linalg::RoundFromF64),
    ];

    fn of_fn(fn_id: &str) -> Option<Self> {
        lookup(&Self::ALL, fn_id)
    }

    /// The shipped answer at `S`; nothing when the record holds no usable input (an `@f32` record
    /// whose input is not exactly a binary32 included).
    fn answer<S: Real<Mask = bool> + Into<f64>>(self, record: &Record) -> Output {
        let one = |key: &str| scalars::<S>(record, key).and_then(|v| v.first().copied());
        let flat = |v: &[S]| v.iter().map(|&x| x.into()).collect::<Vec<f64>>();
        let bit = |b: bool| if b { 1.0 } else { 0.0 };
        match self {
            Linalg::SolveCubic => {
                let (Some(a), Some(b), Some(c), Some(d)) = (one("a"), one("b"), one("c"), one("d"))
                else {
                    return Output::new();
                };
                let (r, ok) = solve_cubic(a, b, c, d);
                Output::from([
                    ("roots".to_string(), flat(&r.0)),
                    ("valid".to_string(), ok.map(bit).to_vec()),
                ])
            }
            Linalg::Eig3 => eigen_answer(record, eig3::<S>),
            Linalg::EigSym4 => eigen_answer(record, eig_sym::<S, 4>),
            Linalg::EigSym9 => eigen_answer(record, eig_sym::<S, 9>),
            Linalg::EigSym16 => eigen_answer(record, eig_sym::<S, 16>),
            Linalg::EigSym24 => eigen_answer(record, eig_sym::<S, 24>),
            Linalg::EigSym40 => eigen_answer(record, eig_sym::<S, 40>),
            Linalg::EigSym64 => eigen_answer(record, eig_sym::<S, 64>),
            Linalg::Svd3 => {
                let Some(a) = matrix::<S, 3>(record, "A") else {
                    return Output::new();
                };
                let (u, sigma, v) = svd3(&a);
                Output::from([
                    ("U".to_string(), cols_out(&u)),
                    ("sigma".to_string(), flat(&sigma.0)),
                    ("V".to_string(), cols_out(&v)),
                ])
            }
            Linalg::NearestRotation => {
                let Some(m) = matrix::<S, 3>(record, "M") else {
                    return Output::new();
                };
                Output::from([("R".to_string(), cols_out(&nearest_rotation(&m)))])
            }
            Linalg::Rq3 => {
                let Some(m) = matrix::<S, 3>(record, "M") else {
                    return Output::new();
                };
                let (u, r, ok) = rq3(&m);
                Output::from([
                    ("U".to_string(), cols_out(&u.to_matrix())),
                    ("R".to_string(), cols_out(&r)),
                    ("valid".to_string(), vec![if ok { 1.0 } else { 0.0 }]),
                ])
            }
            Linalg::Chol3 => chol_answer::<S, 3>(record),
            Linalg::Chol6 => chol_answer::<S, 6>(record),
            Linalg::CholSolve3 => chol_solve_answer::<S, 3>(record),
            Linalg::CholSolve6 => chol_solve_answer::<S, 6>(record),
            Linalg::Mat2Inverse => {
                let Some(a) = matrix::<S, 2>(record, "A") else {
                    return Output::new();
                };
                let (inv, det) = a.inverse_adj();
                Output::from([
                    ("inv".to_string(), cols_out(&inv)),
                    ("det".to_string(), flat(&[det])),
                ])
            }
            Linalg::Renormalize => {
                let Some(&[w, x, y, z]) = scalars::<S>(record, "q").as_deref() else {
                    return Output::new();
                };
                // Not through `Quat::from_wxyz_unchecked`: its assert is the very drift the strata hold.
                let mut q = Quat { w, x, y, z };
                q.renormalize();
                quat_out(&q)
            }
            Linalg::Sqrt | Linalg::Cbrt | Linalg::Acos | Linalg::Exp | Linalg::ExpM1 => {
                let Some(x) = one("x") else {
                    return Output::new();
                };
                let x = Dual::<S, 1>::variable(x, 0);
                let r = match self {
                    Linalg::Sqrt => x.sqrt(),
                    Linalg::Cbrt => x.cbrt(),
                    Linalg::Exp => x.exp(),
                    Linalg::ExpM1 => x.exp_m1(),
                    _ => x.acos(),
                };
                Output::from([
                    ("value".to_string(), vec![r.v.into()]),
                    ("d".to_string(), vec![r.d[0].into()]),
                ])
            }
            Linalg::SinCos => {
                let Some(x) = one("x") else {
                    return Output::new();
                };
                let (sin, cos) = Dual::<S, 1>::variable(x, 0).sin_cos();
                Output::from([
                    ("sin".to_string(), vec![sin.v.into()]),
                    ("cos".to_string(), vec![cos.v.into()]),
                    ("d_sin".to_string(), vec![sin.d[0].into()]),
                    ("d_cos".to_string(), vec![cos.d[0].into()]),
                ])
            }
            Linalg::Atan2 | Linalg::Div => {
                let (a, b, names) = match self {
                    Linalg::Atan2 => (one("y"), one("x"), ["d_y", "d_x"]),
                    _ => (one("n"), one("d"), ["d_n", "d_d"]),
                };
                let (Some(a), Some(b)) = (a, b) else {
                    return Output::new();
                };
                let (a, b) = (Dual::<S, 2>::variable(a, 0), Dual::<S, 2>::variable(b, 1));
                let r = match self {
                    Linalg::Atan2 => a.atan2(b),
                    _ => a / b,
                };
                Output::from([
                    ("value".to_string(), vec![r.v.into()]),
                    (names[0].to_string(), vec![r.d[0].into()]),
                    (names[1].to_string(), vec![r.d[1].into()]),
                ])
            }
            Linalg::RoundFromF64 => {
                // The input as stored, binary64 at both precisions: the rounding is the subject
                // (`corpus::converts`).
                let Some(&[x]) = record.input("x") else {
                    return Output::new();
                };
                let r = Dual::<S, 1>::round_from_f64(x);
                Output::from([
                    ("value".to_string(), vec![r.v.into()]),
                    ("d".to_string(), vec![r.d[0].into()]),
                ])
            }
        }
    }
}

/// The values a record holds under `key` at `S`: binary64 as stored, or at `f32` each exactly a
/// binary32 (`0016`), else nothing.
/// The id named `fn_id` in a family's `ALL` table.
fn lookup<T: Copy>(all: &[(&str, T)], fn_id: &str) -> Option<T> {
    all.iter()
        .find(|(name, _)| *name == fn_id)
        .map(|&(_, id)| id)
}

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

/// The `N x N` matrix a record holds under `key`, column-major (`PHASE1.md` §4.3).
fn matrix<S: Real, const N: usize>(record: &Record, key: &str) -> Option<Matrix<S, N, N>> {
    let m = scalars::<S>(record, key).filter(|m| m.len() == N * N)?;
    Some(Matrix::from_cols(core::array::from_fn(|c| {
        Vector(core::array::from_fn(|r| m[c * N + r]))
    })))
}

/// A square matrix column-major, as the corpus holds one.
fn cols_out<S: Real + Into<f64>, const N: usize>(m: &Matrix<S, N, N>) -> Vec<f64> {
    (0..N).flat_map(|c| m.col(c).0).map(Into::into).collect()
}

/// A symmetric eigendecomposition: `eig3` or `eig_sym`.
type Eigen<S, const N: usize> = fn(&Matrix<S, N, N>) -> (Vector<S, N>, Matrix<S, N, N>);

/// `{lambda, V}` of the symmetric `A`: `eig3`'s record and `eig_sym`'s, one shape.
fn eigen_answer<S: Real + Into<f64>, const N: usize>(record: &Record, eig: Eigen<S, N>) -> Output {
    let Some(a) = matrix::<S, N>(record, "A") else {
        return Output::new();
    };
    let (lambda, v) = eig(&a);
    Output::from([
        (
            "lambda".to_string(),
            lambda.0.iter().map(|&x| x.into()).collect(),
        ),
        ("V".to_string(), cols_out(&v)),
    ])
}

fn chol_answer<S: Real<Mask = bool> + Into<f64>, const N: usize>(record: &Record) -> Output {
    let Some(a) = matrix::<S, N>(record, "A") else {
        return Output::new();
    };
    let (l, ok) = chol(&a);
    Output::from([
        ("L".to_string(), cols_out(&l)),
        ("valid".to_string(), vec![if ok { 1.0 } else { 0.0 }]),
    ])
}

/// `chol` then `chol_solve`, the composition a consumer runs (`NUMERICS.md` §14).
fn chol_solve_answer<S: Real<Mask = bool> + Into<f64>, const N: usize>(record: &Record) -> Output {
    let (Some(a), Some(b)) = (
        matrix::<S, N>(record, "A"),
        scalars::<S>(record, "b").filter(|b| b.len() == N),
    ) else {
        return Output::new();
    };
    let x = chol_solve(&chol(&a).0, Vector(core::array::from_fn(|i| b[i])));
    Output::from([("x".to_string(), x.0.map(Into::into).to_vec())])
}

/// A `Gaussian` id of `0065` this subject answers, at both precisions: `mahalanobis_sq` of a
/// right or a left Gaussian on SE(3) or SE_2(3), as a consumer's gate calls it.
///
/// An enum with an exhaustive `answer`, for the reason the [`So3`] note gives. `Helicoid` and
/// `HostStd` both dispatch through it.
#[derive(Clone, Copy)]
enum GaussianId {
    Se3,
    Se23,
}

impl GaussianId {
    const ALL: [(&'static str, GaussianId); 2] = [
        ("gaussian_mahalanobis_se3", GaussianId::Se3),
        ("gaussian_mahalanobis_se23", GaussianId::Se23),
    ];

    fn of_fn(fn_id: &str) -> Option<Self> {
        lookup(&Self::ALL, fn_id)
    }

    /// The shipped answer at `S`; nothing when the record holds no usable input (an `@f32` record
    /// whose input is not exactly a binary32 included).
    fn answer<S: Real<Mask = bool> + Into<f64>>(self, record: &Record) -> Output {
        match self {
            GaussianId::Se3 => mahalanobis_answer::<S, 1, 6>(record),
            GaussianId::Se23 => mahalanobis_answer::<S, 2, 9>(record),
        }
    }
}

/// The pose `(q, x)` a record holds, exactly at `S`, through `from_quat_unchecked` as
/// [`sen3_of`]'s is.
fn sen3_exact<S: Real, const N: usize>(record: &Record, qk: &str, xk: &str) -> Option<SEn3<S, N>> {
    let &[w, x, y, z] = scalars::<S>(record, qk)?.first_chunk::<4>()?;
    let t = scalars::<S>(record, xk).filter(|t| t.len() == 3 * N)?;
    let cols = core::array::from_fn(|i| Vector(core::array::from_fn(|r| t[3 * i + r])));
    Some(SEn3::from_parts(
        SO3::from_quat_unchecked(Quat { w, x, y, z }),
        cols,
    ))
}

fn mahalanobis_answer<S: Real<Mask = bool> + Into<f64>, const N: usize, const D: usize>(
    record: &Record,
) -> Output {
    let (Some(mean), Some(x), Some(cov), Some(&[side])) = (
        sen3_exact::<S, N>(record, "q0", "x0"),
        sen3_exact::<S, N>(record, "q1", "x1"),
        matrix::<S, D>(record, "Sigma"),
        record.input("side"),
    ) else {
        return Output::new();
    };
    let (d2, ok) = if side == 0.0 {
        Gaussian::<S, SEn3<S, N>, Right, D>::new(mean, cov).mahalanobis_sq(&x)
    } else {
        Gaussian::<S, SEn3<S, N>, Left, D>::new(mean, cov).mahalanobis_sq(&x)
    };
    Output::from([
        ("d2".to_string(), vec![d2.into()]),
        ("valid".to_string(), vec![if ok { 1.0 } else { 0.0 }]),
    ])
}

pub(crate) struct Helicoid;

impl Subject for Helicoid {
    fn name(&self) -> &str {
        "helicoid"
    }

    fn supports(&self, fn_id: &str) -> bool {
        Swept::of_fn(fn_id).is_some()
            || Unswept::of_fn(fn_id).is_some()
            || Gamma::of_fn(fn_id).is_some()
            || Sphere::of_fn(fn_id).is_some()
            || Sim3Id::of_fn(fn_id).is_some()
            || So3::of_fn(fn_id).is_some()
            || Sen3::of_fn(fn_id).is_some()
            || Geodesic::of_fn(fn_id).is_some()
            || ChartId::of_fn(fn_id).is_some()
            || Linalg::of_fn(fn_id).is_some()
            || GaussianId::of_fn(fn_id).is_some()
            || InvActId::of_fn(fn_id).is_some()
            || SplineId::of_fn(fn_id).is_some()
            || fn_id == chordal::ID
            || frame::IDS.contains(&fn_id)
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
    D: Real<Mask = bool> + Into<f64> + From<f64>,
    F: Real<Mask = bool> + Into<f64>,
{
    if let Some(id) = Linalg::of_fn(fn_id) {
        return match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => id.answer::<F>(record),
        };
    }
    if let Some(id) = Gamma::of_fn(fn_id) {
        return match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => id.answer::<F>(record),
        };
    }
    if let Some(id) = Sphere::of_fn(fn_id) {
        return match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => id.answer::<F>(record),
        };
    }
    if let Some(id) = Sim3Id::of_fn(fn_id) {
        return match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => id.answer::<F>(record),
        };
    }
    if let Some(id) = GaussianId::of_fn(fn_id) {
        return match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => id.answer::<F>(record),
        };
    }
    if let Some(id) = SplineId::of_fn(fn_id) {
        return match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => id.answer::<F>(record),
        };
    }
    if let Some(id) = InvActId::of_fn(fn_id) {
        return match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => id.answer::<F>(record),
        };
    }
    if fn_id == chordal::ID {
        return match precision {
            Precision::F64 => chordal::answer::<D>(record),
            Precision::F32 => chordal::answer::<F>(record),
        };
    }
    if frame::IDS.contains(&fn_id) {
        return match precision {
            Precision::F64 => frame::answer::<D>(fn_id, record),
            Precision::F32 => frame::answer::<F>(fn_id, record),
        };
    }
    if let Some(id) = So3::of_fn(fn_id) {
        // A plain `f32` run skips every `so3_*` id but `so3_from_matrix`; asking for another
        // by name at `f32` is the harness's error, not this subject's (`So3::answer`).
        return match (precision, id) {
            (Precision::F64, _) => id.answer::<D>(record),
            (Precision::F32, So3::FromMatrix) => from_matrix::<F>(record),
            (Precision::F32, _) => Output::new(),
        };
    }
    if let Some(id) = Geodesic::of_fn(fn_id) {
        // `f64` as for the other vector ids: the geodesic strata have no `@f32` twin.
        return match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => Output::new(),
        };
    }
    if let Some(id) = ChartId::of_fn(fn_id) {
        // `f64`, as `0060` decision 8 states: no vector id has an `@f32` stratum.
        return match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => Output::new(),
        };
    }
    if let Some((op, n)) = Sen3::of_fn(fn_id) {
        // `f32` as for the `so3_*` ids: no vector id has an `@f32` stratum until a record
        // extends `0016`.
        return match precision {
            Precision::F64 => sen3_at::<D>(op, n, record),
            Precision::F32 => Output::new(),
        };
    }
    if let Some(id) = Unswept::of_fn(fn_id) {
        return match precision {
            Precision::F64 => id.answer::<D>(record),
            Precision::F32 => id.answer::<F>(record),
        };
    }
    let Some(id) = Swept::of_fn(fn_id) else {
        return Output::new();
    };
    match precision {
        Precision::F64 => answer::<D>(id, record),
        Precision::F32 => answer::<F>(id, record),
    }
}

/// A coefficient id answered outside [`Swept`] (`0062`): no switch of its own, so the sweep must not
/// see it, and its answer is a public function's.
///
/// An enum with an exhaustive `answer`, for the reason the [`So3`] note gives. `Helicoid` and
/// `HostStd` both dispatch through it, so what a subject `supports` and what it answers cannot
/// part: they once did, and `just conformance-twin` stopped on `coeff_alpha`'s first record.
#[derive(Clone, Copy)]
enum Unswept {
    Alpha,
}

impl Unswept {
    const ALL: [(&'static str, Unswept); 1] = [("coeff_alpha", Unswept::Alpha)];

    fn of_fn(fn_id: &str) -> Option<Self> {
        lookup(&Self::ALL, fn_id)
    }

    /// `z = fl(θ·θ)` at `S`, as the swept coefficients form it; `sinc` returns `d/dz`, the
    /// `d_branch` the corpus holds.
    fn answer<S: Real + Into<f64>>(self, record: &Record) -> Output {
        let Some(theta) = exact_input::<S>(record, "theta") else {
            return Output::new();
        };
        let z = theta * theta;
        let (value, d) = match self {
            Unswept::Alpha => helicoid::sinc(z),
        };
        Output::from([
            ("value".to_string(), vec![value.into()]),
            ("d_branch".to_string(), vec![d.into()]),
        ])
    }
}

/// `so3_gamma2` (`0064`): the one vector id with `@f32` strata, so answered at both precisions,
/// apart from [`So3`], whose `From<f64>` bound keeps it at binary64.
///
/// An enum with an exhaustive `answer`, for the reason the [`So3`] note gives; `Helicoid` and
/// `HostStd` both dispatch through it (the [`Unswept`] note says why both).
#[derive(Clone, Copy)]
enum Gamma {
    Two,
}

impl Gamma {
    const ALL: [(&'static str, Gamma); 1] = [("so3_gamma2", Gamma::Two)];

    fn of_fn(fn_id: &str) -> Option<Self> {
        lookup(&Self::ALL, fn_id)
    }

    /// `Γ₂(φ)` column-major as `G`, `φ` read exactly at `S` (an `@f32` record holds binary32s).
    fn answer<S: Real + Into<f64>>(self, record: &Record) -> Output {
        let Some(phi) = scalars::<S>(record, "phi").filter(|p| p.len() == 3) else {
            return Output::new();
        };
        let phi = <SO3<S> as LieGroup<S>>::Tangent::read_dense(&phi);
        let g = match self {
            Gamma::Two => helicoid::so3::gamma2(&phi),
        };
        let mut buf = [S::zero(); 9];
        Jac::<S, <SO3<S> as LieGroup<S>>::Tangent>::write_dense(
            &g,
            &mut StridedMut::col_major(&mut buf, 3, 3),
        );
        Output::from([("G".to_string(), buf.map(Into::into).to_vec())])
    }
}

/// `s2_retract` and `s2_local` (`0063`, `0067`), with `@f32` strata, so answered at both
/// precisions: the chart at `n`, then `retract(δ)` as `m` or `local(m)` as `delta`, every input
/// read exactly at `S`.
///
/// An enum with an exhaustive `answer`, for the reason the [`So3`] note gives; `Helicoid` and
/// `HostStd` both dispatch through it (the [`Unswept`] note says why both).
#[derive(Clone, Copy)]
pub(crate) enum Sphere {
    Retract,
    Local,
}

impl Sphere {
    const ALL: [(&'static str, Sphere); 2] =
        [("s2_retract", Sphere::Retract), ("s2_local", Sphere::Local)];

    pub(crate) fn of_fn(fn_id: &str) -> Option<Self> {
        lookup(&Self::ALL, fn_id)
    }

    fn answer<S: Real + Into<f64>>(self, record: &Record) -> Output {
        let Some(chart) = s2_of::<S>(record, "n").map(|n| S2Chart::at(&n)) else {
            return Output::new();
        };
        self.answer_with(&chart, record)
    }

    /// The answer in a given chart, which `selftest_s2`'s sign-bit planting supplies: one parser
    /// and one output shape for the clean and the planted subjects.
    pub(crate) fn answer_with<S: Real + Into<f64>>(
        self,
        chart: &S2Chart<S>,
        record: &Record,
    ) -> Output {
        match self {
            Sphere::Retract => {
                let Some(d) = scalars::<S>(record, "delta").filter(|d| d.len() == 2) else {
                    return Output::new();
                };
                let m = chart.retract(&RnTangent::read_dense(&d));
                Output::from([("m".to_string(), m.vec().0.map(Into::into).to_vec())])
            }
            Sphere::Local => {
                let Some(m) = s2_of::<S>(record, "m") else {
                    return Output::new();
                };
                let d = chart.local(&m).rho.0;
                Output::from([("delta".to_string(), d.map(Into::into).to_vec())])
            }
        }
    }
}

/// The point `key` of a record, exactly at `S`: a corpus point is a rounded unit vector, inside
/// what `S2::from_vec_unchecked` vouches for at either precision.
pub(crate) fn s2_of<S: Real>(record: &Record, key: &str) -> Option<S2<S>> {
    let v = scalars::<S>(record, key)?;
    let v: [S; 3] = v.try_into().ok()?;
    Some(S2::from_vec_unchecked(Vector(v)))
}

/// The Sim(3) ids (`0070`), with `@f32` strata, so answered at both precisions: a tangent `tau`
/// (`exp` and the four Jacobians) or an element `(q, x, sigma)` (`log`, `ad`, and `act` with a
/// point `p`), every input read exactly at `S`.
///
/// An enum with an exhaustive `answer`, for the reason the [`So3`] note gives; `Helicoid` and
/// `HostStd` both dispatch through it (the [`Unswept`] note says why both).
#[derive(Clone, Copy)]
pub(crate) enum Sim3Id {
    Exp,
    Log,
    Jr,
    Jl,
    JrInv,
    JlInv,
    Ad,
    Act,
}

impl Sim3Id {
    const ALL: [(&'static str, Sim3Id); 8] = [
        ("sim3_exp", Sim3Id::Exp),
        ("sim3_log", Sim3Id::Log),
        ("sim3_jr", Sim3Id::Jr),
        ("sim3_jl", Sim3Id::Jl),
        ("sim3_jr_inv", Sim3Id::JrInv),
        ("sim3_jl_inv", Sim3Id::JlInv),
        ("sim3_ad", Sim3Id::Ad),
        ("sim3_act", Sim3Id::Act),
    ];

    pub(crate) fn of_fn(fn_id: &str) -> Option<Self> {
        lookup(&Self::ALL, fn_id)
    }

    fn answer<S: Real + Into<f64>>(self, record: &Record) -> Output {
        let tau = || {
            scalars::<S>(record, "tau")
                .filter(|t| t.len() == 7)
                .map(|t| Sim3Tangent::read_dense(&t))
        };
        let jac = |j: <Sim3<S> as LieGroup<S>>::Jac, field: &str| {
            let mut buf = [S::zero(); 49];
            j.write_dense(&mut StridedMut::col_major(&mut buf, 7, 7));
            Output::from([(field.to_string(), buf.map(Into::into).to_vec())])
        };
        match self {
            Sim3Id::Exp => tau().map_or_else(Output::new, |t| sim3_out(&Sim3::<S>::exp(&t))),
            Sim3Id::Jr => tau().map_or_else(Output::new, |t| jac(Sim3::<S>::jr(&t), "J")),
            Sim3Id::Jl => tau().map_or_else(Output::new, |t| jac(Sim3::<S>::jl(&t), "J")),
            Sim3Id::JrInv => tau().map_or_else(Output::new, |t| jac(Sim3::<S>::jr_inv(&t), "J")),
            Sim3Id::JlInv => tau().map_or_else(Output::new, |t| jac(Sim3::<S>::jl_inv(&t), "J")),
            Sim3Id::Log | Sim3Id::Ad | Sim3Id::Act => {
                let Some(x) = sim3_of::<S>(record) else {
                    return Output::new();
                };
                match self {
                    Sim3Id::Log => {
                        let mut buf = [S::zero(); 7];
                        x.log().write_dense(&mut buf);
                        Output::from([("tau".to_string(), buf.map(Into::into).to_vec())])
                    }
                    Sim3Id::Ad => jac(x.adjoint(), "Ad"),
                    _ => {
                        let Some(p) = scalars::<S>(record, "p").filter(|p| p.len() == 3) else {
                            return Output::new();
                        };
                        let xp = x * helicoid_linalg::Point([p[0], p[1], p[2]]);
                        Output::from([("Xp".to_string(), xp.0.map(Into::into).to_vec())])
                    }
                }
            }
        }
    }
}

/// `(q, x, sigma)` of a record, exactly at `S`. The quaternion is a rounded unit one: a struct
/// literal, as the other subjects move a corpus quaternion in.
fn sim3_of<S: Real>(record: &Record) -> Option<Sim3<S>> {
    let q = scalars::<S>(record, "q").filter(|q| q.len() == 4)?;
    let x = scalars::<S>(record, "x").filter(|x| x.len() == 3)?;
    let sigma = *scalars::<S>(record, "sigma")?.first()?;
    let r = SO3::from_quat_unchecked(Quat {
        w: q[0],
        x: q[1],
        y: q[2],
        z: q[3],
    });
    Some(Sim3::from_parts(r, Vector([x[0], x[1], x[2]]), sigma))
}

fn sim3_out<S: Real + Into<f64>>(x: &Sim3<S>) -> Output {
    let (r, t, sigma) = x.parts();
    let q = r.quat();
    Output::from([
        (
            "q".to_string(),
            [q.w, q.x, q.y, q.z].map(Into::into).to_vec(),
        ),
        ("x".to_string(), t.0.map(Into::into).to_vec()),
        ("sigma".to_string(), vec![sigma.into()]),
    ])
}

/// An inverse-action id of `0103` this subject answers, at both precisions: `SO3::inv_act` and
/// `SE3::inv_act` with their right and left `inv_act_jacobians`.
///
/// An enum with an exhaustive `answer`, for the reason the [`So3`] note gives. `Helicoid` and
/// `HostStd` both dispatch through it.
#[derive(Clone, Copy)]
pub(crate) enum InvActId {
    So3,
    Se3,
}

impl InvActId {
    const ALL: [(&'static str, InvActId); 2] = [
        ("so3_inv_act", InvActId::So3),
        ("se3_inv_act", InvActId::Se3),
    ];

    pub(crate) fn of_fn(fn_id: &str) -> Option<Self> {
        lookup(&Self::ALL, fn_id)
    }

    /// The field the moved point is written under.
    pub(crate) fn value_field(self) -> &'static str {
        match self {
            InvActId::So3 => "Rinv_p",
            InvActId::Se3 => "Xinv_p",
        }
    }

    fn answer<S: Real + Into<f64>>(self, record: &Record) -> Output {
        let Some((r, t, p)) = inv_act_inputs::<S>(self, record) else {
            return Output::new();
        };
        match self {
            InvActId::So3 => {
                let (jr, dp) = r.inv_act_jacobians::<Right>(p);
                let jl = r.inv_act_jacobians::<Left>(p).0;
                inv_act_out(self, r.inv_act(p), &jr, &jl, &dp)
            }
            InvActId::Se3 => {
                let x = SE3::from_rt(r, t);
                let pt = helicoid_linalg::Point(p.0);
                let (jr, dp) = x.inv_act_jacobians::<Right>(pt);
                let jl = x.inv_act_jacobians::<Left>(pt).0;
                inv_act_out(self, Vector(x.inv_act(pt).0), &jr, &jl, &dp)
            }
        }
    }
}

/// `(R, t, p)` of an inverse-action record, exactly at `S`; `t` is `0` for `so3_inv_act`, whose
/// records hold none. The quaternion is moved in as a struct literal, as `so3_act`'s is.
pub(crate) fn inv_act_inputs<S: Real>(
    id: InvActId,
    record: &Record,
) -> Option<(SO3<S>, Vec3<S>, Vec3<S>)> {
    let q = scalars::<S>(record, "q").filter(|q| q.len() == 4)?;
    let p = scalars::<S>(record, "p").filter(|p| p.len() == 3)?;
    let t = match id {
        InvActId::So3 => vec![S::zero(); 3],
        InvActId::Se3 => scalars::<S>(record, "x").filter(|x| x.len() == 3)?,
    };
    let r = SO3::from_quat_unchecked(Quat {
        w: q[0],
        x: q[1],
        y: q[2],
        z: q[3],
    });
    Some((r, Vector([t[0], t[1], t[2]]), Vector([p[0], p[1], p[2]])))
}

/// An inverse-action answer as the corpus holds it: the point, then `Jr`, `Jl` (`3 x 3` for
/// SO(3), `3 x 6` for SE(3)) and `Jp`, column-major.
pub(crate) fn inv_act_out<S: Real + Into<f64>, const C: usize>(
    id: InvActId,
    x: Vec3<S>,
    jr: &Matrix<S, 3, C>,
    jl: &Matrix<S, 3, C>,
    dp: &Mat3<S>,
) -> Output {
    let flat = |m: &Matrix<S, 3, C>| -> Vec<f64> {
        (0..C).flat_map(|c| m.col(c).0).map(Into::into).collect()
    };
    Output::from([
        (id.value_field().to_string(), x.0.map(Into::into).to_vec()),
        ("Jr".to_string(), flat(jr)),
        ("Jl".to_string(), flat(jl)),
        ("Jp".to_string(), cols_out(dp)),
    ])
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
        for (id, _) in Unswept::ALL {
            assert!(twin.supports(id), "{id}");
        }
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
