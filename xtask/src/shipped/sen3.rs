//! SE_N(3) ids (`sen3_{exp,log,ad,jr,jl,jr_inv,jl_inv}_n{1,2,3}`).

use helicoid::{Jac, LieGroup, SEn3, SEn3Jac, SEn3Tangent, Tangent, SO3};
use helicoid_linalg::{Real, StridedMut, Vec3, Vector};

use super::{quat_of, quat_out, scalars};
use crate::conformance::corpus::Record;
use crate::conformance::subject::Output;

/// What a `sen3_*` id computes (`docs/PHASE3.md` §5).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Sen3 {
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
    pub(crate) fn of_fn(fn_id: &str) -> Option<(Self, usize)> {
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
pub(crate) fn sen3_of<S: Real, const N: usize>(
    record: &Record,
    qk: &str,
    xk: &str,
) -> Option<SEn3<S, N>> {
    let q = quat_of::<S>(record, qk)?;
    let x = scalars::<S>(record, xk).filter(|x| x.len() == 3 * N)?;
    let cols = core::array::from_fn(|i| Vector(core::array::from_fn(|r| x[3 * i + r])));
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
/// harness would score a committed row holding no numbers -- the silent-mislabel failure `So3`
/// notes.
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
fn answer<S: Real + Into<f64>, const N: usize>(op: Sen3, record: &Record) -> Output {
    let flat = |v: Vec<Vec3<S>>| {
        v.into_iter()
            .flat_map(|c| c.0)
            .map(Into::into)
            .collect::<Vec<f64>>()
    };
    match op {
        Sen3::Exp => {
            let Some(tau) = scalars::<S>(record, "tau").filter(|t| t.len() == 3 + 3 * N) else {
                return Output::new();
            };
            // Through `read_dense`, so the dense order is §1's and not this file's reading of it.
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
            let Some(tau) = scalars::<S>(record, "tau").filter(|t| t.len() == 3 + 3 * N) else {
                return Output::new();
            };
            let tau = SEn3Tangent::<S, N>::read_dense(&tau);
            // Every arm spelled, no `_`: a variant added to the outer pattern without its own arm
            // here would otherwise be answered with `J_l⁻¹` under its own name, which is the
            // mislabel `So3` describes. A non-exhaustive match is a build error.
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

/// `answer` at the `N` the id names: `N` is a const parameter, so the three widths the
/// corpus holds are three instantiations and the dispatch is this match.
pub(super) fn at<S: Real + Into<f64>>(op: Sen3, n: usize, record: &Record) -> Output {
    match n {
        1 => answer::<S, 1>(op, record),
        2 => answer::<S, 2>(op, record),
        3 => answer::<S, 3>(op, record),
        _ => Output::new(),
    }
}
