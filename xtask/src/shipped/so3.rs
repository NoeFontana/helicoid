//! SO(3) ids (`so3_exp`, `so3_log`, `so3_act`, `so3_from_matrix`, `so3_j{r,l}{,_inv}`, and
//! `so3_gamma2`).

use helicoid::{Jac, LieGroup, Tangent, SO3};
use helicoid_linalg::{Mat3, Real, StridedMut};

use super::linalg::matrix;
use super::{lookup, quat_of, quat_out, scalars, vec3_of};
use crate::conformance::corpus::Record;
use crate::conformance::subject::Output;

/// An `so3_*` id this subject answers.
///
/// An enum with an exhaustive `answer`, not a `&str` match with a `_` arm. The `&str` form had two
/// levels of catch-all: an id added to the supported list without its own arm fell through `eval`
/// into the Jacobian helper and through *that* into `jl_inv`, so the harness would write a scored,
/// committed conformance row labelled with the new id and holding `J_l⁻¹` — no error, no empty
/// output, nothing to notice. Here the same mistake is a non-exhaustive `match`.
#[derive(Clone, Copy)]
pub(super) enum So3 {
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
    pub(super) const ALL: [(&'static str, So3); 8] = [
        ("so3_exp", So3::Exp),
        ("so3_log", So3::Log),
        ("so3_act", So3::Act),
        ("so3_from_matrix", So3::FromMatrix),
        ("so3_jr", So3::Jr),
        ("so3_jl", So3::Jl),
        ("so3_jr_inv", So3::JrInv),
        ("so3_jl_inv", So3::JlInv),
    ];

    pub(super) fn of_fn(fn_id: &str) -> Option<Self> {
        lookup(&Self::ALL, fn_id)
    }

    /// The shipped answer at `S`; nothing when the record holds no usable input.
    ///
    /// Of these ids only `so3_from_matrix` has `@f32` strata (`0085`), and [`from_matrix`] answers
    /// it at both precisions.
    pub(super) fn answer<S: Real + Into<f64>>(self, record: &Record) -> Output {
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
pub(super) fn from_matrix<S: Real + Into<f64>>(record: &Record) -> Output {
    let Some(m) = matrix::<S, 3>(record, "R") else {
        return Output::new();
    };
    quat_out(&SO3::<S>::from_matrix(&m).quat())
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

/// `so3_gamma2` (`0064`): the one vector id with `@f32` strata, so answered at both precisions.
#[derive(Clone, Copy)]
pub(super) enum Gamma {
    Two,
}

impl Gamma {
    const ALL: [(&'static str, Gamma); 1] = [("so3_gamma2", Gamma::Two)];

    pub(super) fn of_fn(fn_id: &str) -> Option<Self> {
        lookup(&Self::ALL, fn_id)
    }

    /// `Γ₂(φ)` column-major as `G`, `φ` read exactly at `S` (an `@f32` record holds binary32s).
    pub(super) fn answer<S: Real + Into<f64>>(self, record: &Record) -> Output {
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
