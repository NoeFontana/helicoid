//! The forward error of `docs/NUMERICS.md` §11, per record, in units of `u`, formed exactly.
//!
//! For each output field, `F = ‖ŷ − y‖ / (max(‖y‖, floor) · u)`, the norm over the whole field
//! (vectors: 2-norm, matrices: Frobenius, which is the same sum of squares). A record's score is
//! the largest `F` over its fields. `ŷ` is the subject's binary64 output, `y` the 30-digit
//! reference: every entry is scaled to an integer over one `2^p · 5^q`, the sums of squares are
//! integers, and only the root of their ratio is rounded, once, to binary64
//! (`number::sqrt_ratio`). Parsing `y` to `f64` first would quantize `F` to an ulp
//! (`docs/maths/error-analysis.md` EA.19(b)).
//!
//! Readings where `NUMERICS.md` §11 is silent, each in [`TABLE`]; 0014 (draft) proposes them and
//! settles none:
//!
//! - **Floor.** §11 names 1 for rotations and Jacobians and the ρ-scale for translations, and none
//!   for a tangent output or a coefficient. Those get the smallest normal, `2^-1022`: a relative
//!   error, except that an exact zero is not divided by and a subnormal output is judged by its
//!   quantization (a half-spacing rounding reads at most 1 per entry). A floor of 1 would make
//!   `theta:1e-k` measure absolute error, `EA.4(b)`. The ρ-scale is the 2-norm of the translation
//!   entries of the input tangent.
//! - **Sign.** A quaternion output is compared after sign alignment, which is the smaller of
//!   `‖ŷ − y‖` and `‖ŷ + y‖`. `so3_log`'s tangent uses the same form when the input quaternion has
//!   `w = +0` (bit pattern zero), and only there. The SE_N(3) tangent does not: `−τ` is not the
//!   logarithm the input's sign selects, its translation block differs.
//! - **Fields.** No aggregate says which field of a record scored; the maximum is taken.
//! - **Tangents** are one vector, rotation block and translation block together, as §11 says: at
//!   `rho:1e4` the translation block dominates `‖y‖` and a rotation error that is many `u` of `φ`
//!   can read under 1.
//! - **Overflow.** An `F` that does not fit in binary64 (a gross error against a zero or tiny
//!   reference) is [`Score::NonFinite`]: a finite output that wrong fails the run like a NaN.
//! - **`f32`** (`docs/decisions/0016` item 2) is scored in units of `u = 2^-24` on the `@f32` strata,
//!   whose inputs are exactly binary32 and whose references are the function at those inputs
//!   (`real_round_from_f64`'s are binary64 and its reference their binary32, `0087`). The
//!   smallest-normal floor is `2^-126`, `EA.4(b)`'s; an output that is not exactly a binary32 is an
//!   error, not a score: a subject that computed in binary64 has not been measured at `f32`.

use helicoid_linalg::Precision;
use num_bigint::{BigInt, BigUint, Sign};

use super::corpus::{exact_f32, Record, Tensor};
use super::number::{ratio_to_f32, ratio_to_f64, sqrt_ratio, Decimal, Dyadic};
use super::subject::Output;

/// The scale `‖y‖` is floored at.
pub(crate) enum Floor {
    /// 1: rotations, quaternions, Jacobians, adjoints, rotated points.
    Unit,
    /// `2^-1022`: tangents and coefficients, whose scale is their own.
    Tiny,
    /// The 2-norm of `input[skip..]`: the translation scale of an `Exp` (rotation-first tangent).
    Scale { input: &'static str, skip: usize },
}

/// How the sign of the output enters the error.
pub(crate) enum SignRule {
    Fixed,
    /// `min(‖ŷ − y‖, ‖ŷ + y‖)`.
    Align,
    /// `Align` when the input `q` has `w = +0`, `Fixed` otherwise.
    AlignAtW0,
}

pub(crate) struct FieldRule {
    pub(crate) field: &'static str,
    floor: Floor,
    sign: SignRule,
}

pub(crate) enum Rule {
    Forward(&'static [FieldRule]),
    /// `eig3` (`0056` decision 3): `lambda` by forward error, `V` column by column, sign-aligned and
    /// weighted by the reference gap, [`eigen`].
    Eigen,
    /// `eig_sym_n*` (`0111`): [`Rule::Eigen`] and, where the reference's `kappa` says the matrix is
    /// positive definite, the relative reading of `NUMERICS.md` §11, [`relative`].
    EigenRelative,
    /// `svd3` (`0101` decision 8): `sigma` by forward error, the vector pairs gap-weighted
    /// with one sign per column, the backward error, both factors' orthogonality, and `1/u` for an
    /// ordering or a determinant out of the contract, [`svd`].
    Svd,
    /// `nearest_rotation` (`0102` decision 8): the forward error weighted by the
    /// projection's conditioning, the orthogonality, and `1/u` for `det R̂ ≤ 0`, [`polar`].
    Polar,
    /// `so3_chordal_mean` (`0122` decision 6): [`Rule::Polar`]'s reading on the rotation of the
    /// quaternion, its weight from the reference's `λ`, and `λ`'s forward error, [`chordal`].
    Chordal,
    /// `so3_from_x_z` (`0123` decision 6): the quaternion's direction weighted by the reference
    /// `sin ψ`, the exact axis, the quaternion's norm, the sine and the mask, [`frame`].
    Frame,
    /// `so3_from_x_z_jac` (`0123` decision 6): the four blocks weighted by `sin²ψ`, [`frame_jac`].
    FrameJac,
    /// `rq3` (`0117` decision 9): the rowwise backward error, the orthogonality, the forward errors
    /// over the reference's `kappa_U` and `kappa_R`, and `1/u` for a structure, a sign or a mask out
    /// of the contract, [`rq`].
    Rq,
    /// `solve_cubic`: the distance between the valid slots and the reference roots, [`roots`].
    Roots,
    /// `chol`: the reported `mask` must be the reference's; `fields` are scored where it is set,
    /// [`masked`].
    Masked {
        mask: &'static str,
        fields: &'static [FieldRule],
    },
    /// `mat2_inverse_adj` (`0061` decision 3): forward error on `inv` and `det`, except where the
    /// reference `det` is exactly 0, [`adjugate`].
    Adjugate,
    /// A unit-vector output (`0063` decision 5): the angle to the reference and the drift off the
    /// sphere, [`direction`].
    Direction(&'static str),
    /// A unit quaternion read as its rotation (`0085`): [`Rule::Direction`] in ℝ⁴ with `q` and `−q`
    /// one point, [`direction`].
    Axis(&'static str),
    /// An output whose correct answer is its reference rounded once (`rn_spline_gram`, `0115`): the
    /// largest distance in ulps from that rounding, so the bar is 0, [`rounded`].
    Rounded(&'static str),
}

impl Rule {
    /// The score of `out` against the reference of `rec` under this rule.
    pub(crate) fn score(
        &self,
        rec: &Record,
        out: &Output,
        precision: Precision,
    ) -> Result<Score, String> {
        match self {
            Rule::Forward(fields) => score(fields, rec, out, precision),
            Rule::Eigen => eigen(rec, out, precision, false),
            Rule::EigenRelative => eigen(rec, out, precision, true),
            Rule::Svd => svd(rec, out, precision),
            Rule::Polar => polar(rec, out, precision),
            Rule::Chordal => chordal(rec, out, precision),
            Rule::Frame => frame(rec, out, precision),
            Rule::FrameJac => frame_jac(rec, out, precision),
            Rule::Rq => rq(rec, out, precision),
            Rule::Roots => roots(rec, out, precision),
            Rule::Masked { mask, fields } => masked(mask, fields, rec, out, precision),
            Rule::Adjugate => adjugate(rec, out, precision),
            Rule::Direction(field) => direction(field, 3, false, rec, out, precision),
            Rule::Axis(field) => direction(field, 4, true, rec, out, precision),
            Rule::Rounded(field) => rounded(field, rec, out, precision),
        }
    }

    /// The reference fields the rule reads, sorted.
    #[cfg(test)]
    pub(crate) fn reference_fields(&self) -> Vec<&'static str> {
        let mut fields = match self {
            Rule::Forward(fields) => fields.iter().map(|f| f.field).collect(),
            Rule::Eigen => vec!["lambda", "V"],
            Rule::EigenRelative => vec!["lambda", "V", "kappa"],
            Rule::Svd => vec!["U", "sigma", "V"],
            Rule::Polar => vec!["R"],
            Rule::Chordal => vec!["q", "lambda"],
            Rule::Frame => vec!["q", "sin", "valid"],
            Rule::FrameJac => vec!["Jx_l", "Jx_r", "Jz_l", "Jz_r", "sin", "valid"],
            Rule::Rq => vec!["U", "R", "kappa_U", "kappa_R"],
            Rule::Roots => vec!["re", "im"],
            Rule::Adjugate => ADJUGATE.iter().map(|f| f.field).collect(),
            Rule::Direction(field) | Rule::Axis(field) | Rule::Rounded(field) => vec![*field],
            Rule::Masked { mask, fields } => {
                let mut v: Vec<&str> = fields.iter().map(|f| f.field).collect();
                v.push(mask);
                v
            }
        };
        fields.sort_unstable();
        fields
    }
}

const fn field(field: &'static str, floor: Floor, sign: SignRule) -> FieldRule {
    FieldRule { field, floor, sign }
}

const COEFF: &[FieldRule] = &[
    field("value", Floor::Tiny, SignRule::Fixed),
    field("d_branch", Floor::Tiny, SignRule::Fixed),
];
/// One output of a coefficient on its own: the curve of a defect is a field's, not the record's
/// maximum. `b`'s value errs by `θ^-2` and its derivative through `Dual` by `θ^-4`
/// (`docs/maths/coefficients.md` CO.6, CO.14).
pub(crate) static COEFF_VALUE: Rule = Forward(&[field("value", Floor::Tiny, SignRule::Fixed)]);
pub(crate) static COEFF_D_BRANCH: Rule =
    Forward(&[field("d_branch", Floor::Tiny, SignRule::Fixed)]);
const JAC: &[FieldRule] = &[field("J", Floor::Unit, SignRule::Fixed)];
/// `so3_gamma2` (`0064`): a `Γ` matrix is scored as a Jacobian is, against a floor of 1.
const GAMMA: &[FieldRule] = &[field("G", Floor::Unit, SignRule::Fixed)];
const AD: &[FieldRule] = &[field("Ad", Floor::Unit, SignRule::Fixed)];
const TANGENT: &[FieldRule] = &[field("tau", Floor::Tiny, SignRule::Fixed)];
const SO3_EXP: &[FieldRule] = &[field("q", Floor::Unit, SignRule::Align)];
const SO3_LOG: &[FieldRule] = &[field("phi", Floor::Tiny, SignRule::AlignAtW0)];
const SO3_ACT: &[FieldRule] = &[field("Rp", Floor::Unit, SignRule::Fixed)];
const SEN3_EXP: &[FieldRule] = &[
    field("q", Floor::Unit, SignRule::Align),
    field(
        "x",
        Floor::Scale {
            input: "tau",
            skip: 3,
        },
        SignRule::Fixed,
    ),
];
/// The geodesic's pose (`PHASE4.md` §4). Its quaternion is `Align`, as `so3_exp`'s and
/// `sen3_exp`'s are: the output is a **pose**, and `−q` is the same rotation, where `sen3_log`'s
/// tangent is `Fixed` because `−τ` is a different logarithm.
///
/// The translation's floor is `‖x₀‖`, the scale of the problem rather than of the answer: §11
/// names "the ρ-scale" for a translation and this id has no input tangent to read it from. It
/// binds only where the answer cancels against the poses — between two nearby poses the answer is
/// their own size either way — which is the reading `0014` (draft) question 1 leaves open and the
/// one `sen3_exp`'s `Scale` already takes.
const SO3_GEODESIC: &[FieldRule] = &[field("q", Floor::Unit, SignRule::Align)];
const SE3_GEODESIC: &[FieldRule] = &[
    field("q", Floor::Unit, SignRule::Align),
    field(
        "x",
        Floor::Scale {
            input: "x0",
            skip: 0,
        },
        SignRule::Fixed,
    ),
];
/// A chart's `local` (`0060` decision 8): two absolute poses in, so a nearby pair cancels and the
/// answer's own size is the wrong denominator, the reason [`SE3_GEODESIC`] floors at `‖x₀‖`. The
/// rotation part floors at 1, the translation part at the base's `‖x₀‖`.
const SE3_LOCAL: &[FieldRule] = &[
    field("phi", Floor::Unit, SignRule::Fixed),
    field(
        "rho",
        Floor::Scale {
            input: "x0",
            skip: 0,
        },
        SignRule::Fixed,
    ),
];
/// `s2_local` (`0063` decision 5): a tangent in `ℝ²`, the 2-norm forward error, floored at 1 as
/// [`SE3_LOCAL`]'s rotation is: two absolute unit vectors in, so a nearby pair cancels to a `δ` whose
/// own size is the wrong denominator.
const S2_LOCAL: &[FieldRule] = &[field("delta", Floor::Unit, SignRule::Fixed)];
/// `sim3_exp` (`0070`): the quaternion as `so3_exp`'s, the translation floored at the input's
/// `‖[ρ; σ]‖` as `sen3_exp`'s is at `‖ρ‖`, and `σ`, which `Exp` passes through, on a floor of 1.
const SIM3_EXP: &[FieldRule] = &[
    field("q", Floor::Unit, SignRule::Align),
    field(
        "x",
        Floor::Scale {
            input: "tau",
            skip: 3,
        },
        SignRule::Fixed,
    ),
    field("sigma", Floor::Unit, SignRule::Fixed),
];
/// `sim3_act`: the moved point, as `so3_act`'s.
const SIM3_ACT: &[FieldRule] = &[field("Xp", Floor::Unit, SignRule::Fixed)];
/// `so3_inv_act`, `se3_inv_act` (`0103`): the point and the three Jacobians, each relative to
/// itself. Not `Floor::Scale` on the translation: dividing by `‖t‖` would excuse the composition
/// `X.inverse() * p` the `u‖t‖/‖x‖` the record measures it losing.
const SO3_INV_ACT: &[FieldRule] = &[
    field("Rinv_p", Floor::Unit, SignRule::Fixed),
    field("Jr", Floor::Unit, SignRule::Fixed),
    field("Jl", Floor::Unit, SignRule::Fixed),
    field("Jp", Floor::Unit, SignRule::Fixed),
];
const SE3_INV_ACT: &[FieldRule] = &[
    field("Xinv_p", Floor::Unit, SignRule::Fixed),
    field("Jr", Floor::Unit, SignRule::Fixed),
    field("Jl", Floor::Unit, SignRule::Fixed),
    field("Jp", Floor::Unit, SignRule::Fixed),
];
const SO2_EXP: &[FieldRule] = &[field("z", Floor::Unit, SignRule::Fixed)];
const SO2_LOG: &[FieldRule] = &[field("theta", Floor::Tiny, SignRule::Fixed)];
const SE2_EXP: &[FieldRule] = &[
    field("z", Floor::Unit, SignRule::Fixed),
    field(
        "t",
        Floor::Scale {
            input: "tau",
            skip: 1,
        },
        SignRule::Fixed,
    ),
];

/// `0056` decision 3: relative, as a tangent's is (`Floor::Tiny`), for the factor, the solution,
/// the projected quaternion and every value and derivative of `Dual`.
const CHOL: &[FieldRule] = &[field("L", Floor::Tiny, SignRule::Fixed)];
const ADJUGATE: &[FieldRule] = &[
    field("inv", Floor::Tiny, SignRule::Fixed),
    field("det", Floor::Tiny, SignRule::Fixed),
];
const CHOL_SOLVE: &[FieldRule] = &[field("x", Floor::Tiny, SignRule::Fixed)];
/// `0065`: `d²` relative, a squared norm being its own scale.
const MAHALANOBIS: &[FieldRule] = &[field("d2", Floor::Tiny, SignRule::Fixed)];
const RENORMALIZE: &[FieldRule] = &[field("q", Floor::Tiny, SignRule::Fixed)];
const REAL_UNARY: &[FieldRule] = &[
    field("value", Floor::Tiny, SignRule::Fixed),
    field("d", Floor::Tiny, SignRule::Fixed),
];
const REAL_SIN_COS: &[FieldRule] = &[
    field("sin", Floor::Tiny, SignRule::Fixed),
    field("cos", Floor::Tiny, SignRule::Fixed),
    field("d_sin", Floor::Tiny, SignRule::Fixed),
    field("d_cos", Floor::Tiny, SignRule::Fixed),
];
const REAL_ATAN2: &[FieldRule] = &[
    field("value", Floor::Tiny, SignRule::Fixed),
    field("d_y", Floor::Tiny, SignRule::Fixed),
    field("d_x", Floor::Tiny, SignRule::Fixed),
];
const REAL_DIV: &[FieldRule] = &[
    field("value", Floor::Tiny, SignRule::Fixed),
    field("d_n", Floor::Tiny, SignRule::Fixed),
    field("d_d", Floor::Tiny, SignRule::Fixed),
];
/// `0116` decision 1: a spline's value is scored as its group's (`so3_exp`'s quaternion, a
/// translation on a floor of 1, the controls being at unit scale), and every derivative and
/// Jacobian, each scaled by `h`, `h²` or (`0120`) `h³` to unit scale, on a floor of 1.
const SO3_SPLINE_VALUE: &[FieldRule] = &[field("q", Floor::Unit, SignRule::Align)];
const SO3_SPLINE_VEL: &[FieldRule] = &[field("omega", Floor::Unit, SignRule::Fixed)];
const SO3_SPLINE_ACC: &[FieldRule] = &[field("alpha", Floor::Unit, SignRule::Fixed)];
const SO3_SPLINE_JERK: &[FieldRule] = &[field("jerk", Floor::Unit, SignRule::Fixed)];
const SO3_SPLINE_JAC: &[FieldRule] = &[field("jac", Floor::Unit, SignRule::Fixed)];
const RN_SPLINE_VALUE: &[FieldRule] = &[field("p", Floor::Unit, SignRule::Fixed)];
const RN_SPLINE_VEL: &[FieldRule] = &[field("v", Floor::Unit, SignRule::Fixed)];
const RN_SPLINE_ACC: &[FieldRule] = &[field("a", Floor::Unit, SignRule::Fixed)];
const RN_SPLINE_JERK: &[FieldRule] = &[field("j", Floor::Unit, SignRule::Fixed)];
/// The scalar `k` of each control's `RnJac = k I`, one vector over the controls.
const RN_SPLINE_JAC: &[FieldRule] = &[field("k", Floor::Unit, SignRule::Fixed)];
const SE3_SPLINE_VALUE: &[FieldRule] = &[
    field("q", Floor::Unit, SignRule::Align),
    field("x", Floor::Unit, SignRule::Fixed),
];
/// The body twist `[ω; v]` and its derivatives, one rotation-first vector, as a tangent is.
const SE3_SPLINE_TWIST: &[FieldRule] = &[field("twist", Floor::Unit, SignRule::Fixed)];

use Rule::Forward;

/// The rule of every corpus family; `sen3_*` share one row over `_n1`, `_n2`, `_n3`.
const TABLE: &[(&str, Rule)] = &[
    ("coeff_k", Forward(COEFF)),
    ("coeff_a", Forward(COEFF)),
    ("coeff_b", Forward(COEFF)),
    ("coeff_c", Forward(COEFF)),
    ("coeff_d", Forward(COEFF)),
    ("coeff_e", Forward(COEFF)),
    ("coeff_cos_half", Forward(COEFF)),
    ("coeff_alpha", Forward(COEFF)),
    ("coeff_r", Forward(COEFF)),
    ("so3_exp", Forward(SO3_EXP)),
    ("so3_log", Forward(SO3_LOG)),
    ("so3_act", Forward(SO3_ACT)),
    ("so3_inv_act", Forward(SO3_INV_ACT)),
    ("se3_inv_act", Forward(SE3_INV_ACT)),
    // `0085`: forward, against the polar factor's quaternion, sign-free.
    ("so3_from_matrix", Rule::Axis("q")),
    ("so3_jr", Forward(JAC)),
    ("so3_jl", Forward(JAC)),
    ("so3_jr_inv", Forward(JAC)),
    ("so3_jl_inv", Forward(JAC)),
    ("so3_gamma2", Forward(GAMMA)),
    ("so3_geodesic", Forward(SO3_GEODESIC)),
    ("se3_geodesic", Forward(SE3_GEODESIC)),
    // `0060` decision 8: a `retract` is a pose, scored as the geodesic's is (the translation's
    // floor `‖x₀‖`, the base's); a `local` is [`SE3_LOCAL`].
    ("se3_screw_retract", Forward(SE3_GEODESIC)),
    ("se3_decoupled_retract", Forward(SE3_GEODESIC)),
    ("se3_world_retract", Forward(SE3_GEODESIC)),
    ("se3_screw_local", Forward(SE3_LOCAL)),
    ("se3_decoupled_local", Forward(SE3_LOCAL)),
    ("se3_world_local", Forward(SE3_LOCAL)),
    // `0063` decision 5: a point of S² is a direction; its chart coordinates are a tangent.
    ("s2_retract", Rule::Direction("m")),
    ("s2_local", Forward(S2_LOCAL)),
    // `0070`: Sim(3); its tangent and Jacobians scored as SE_N(3)'s are.
    ("sim3_exp", Forward(SIM3_EXP)),
    ("sim3_log", Forward(TANGENT)),
    ("sim3_jr", Forward(JAC)),
    ("sim3_jl", Forward(JAC)),
    ("sim3_jr_inv", Forward(JAC)),
    ("sim3_jl_inv", Forward(JAC)),
    ("sim3_ad", Forward(AD)),
    ("sim3_act", Forward(SIM3_ACT)),
    ("sen3_exp", Forward(SEN3_EXP)),
    ("sen3_log", Forward(TANGENT)),
    ("sen3_ad", Forward(AD)),
    ("sen3_jr", Forward(JAC)),
    ("sen3_jl", Forward(JAC)),
    ("sen3_jr_inv", Forward(JAC)),
    ("sen3_jl_inv", Forward(JAC)),
    ("so2_exp", Forward(SO2_EXP)),
    ("so2_log", Forward(SO2_LOG)),
    ("se2_exp", Forward(SE2_EXP)),
    ("se2_log", Forward(TANGENT)),
    ("se2_ad", Forward(AD)),
    ("se2_jr", Forward(JAC)),
    ("se2_jl", Forward(JAC)),
    ("se2_jr_inv", Forward(JAC)),
    ("se2_jl_inv", Forward(JAC)),
    ("solve_cubic", Rule::Roots),
    ("eig3", Rule::Eigen),
    ("eig_sym", Rule::EigenRelative),
    ("svd3", Rule::Svd),
    ("nearest_rotation", Rule::Polar),
    ("so3_chordal_mean", Rule::Chordal),
    ("so3_from_x_z", Rule::Frame),
    ("so3_from_x_z_jac", Rule::FrameJac),
    ("rq3", Rule::Rq),
    (
        "chol",
        Rule::Masked {
            mask: "valid",
            fields: CHOL,
        },
    ),
    ("chol_solve", Forward(CHOL_SOLVE)),
    // `0065`: `chol`'s mask must be the reference's, and `d²` is relative where it is set.
    (
        "gaussian_mahalanobis_se3",
        Rule::Masked {
            mask: "valid",
            fields: MAHALANOBIS,
        },
    ),
    (
        "gaussian_mahalanobis_se23",
        Rule::Masked {
            mask: "valid",
            fields: MAHALANOBIS,
        },
    ),
    ("mat2_inverse_adj", Rule::Adjugate),
    ("quat_renormalize", Forward(RENORMALIZE)),
    ("real_sqrt", Forward(REAL_UNARY)),
    ("real_cbrt", Forward(REAL_UNARY)),
    ("real_acos", Forward(REAL_UNARY)),
    ("real_exp", Forward(REAL_UNARY)),
    ("real_expm1", Forward(REAL_UNARY)),
    ("real_sin_cos", Forward(REAL_SIN_COS)),
    ("real_atan2", Forward(REAL_ATAN2)),
    ("real_div", Forward(REAL_DIV)),
    ("real_round_from_f64", Forward(REAL_UNARY)),
    // `0116` decision 1.
    ("so3_spline_value", Forward(SO3_SPLINE_VALUE)),
    ("so3_spline_vel", Forward(SO3_SPLINE_VEL)),
    ("so3_spline_acc", Forward(SO3_SPLINE_ACC)),
    ("so3_spline_value_jac", Forward(SO3_SPLINE_JAC)),
    ("so3_spline_vel_jac", Forward(SO3_SPLINE_JAC)),
    ("so3_spline_acc_jac", Forward(SO3_SPLINE_JAC)),
    ("rn_spline_value", Forward(RN_SPLINE_VALUE)),
    ("rn_spline_vel", Forward(RN_SPLINE_VEL)),
    ("rn_spline_acc", Forward(RN_SPLINE_ACC)),
    ("rn_spline_value_jac", Forward(RN_SPLINE_JAC)),
    ("rn_spline_vel_jac", Forward(RN_SPLINE_JAC)),
    ("rn_spline_acc_jac", Forward(RN_SPLINE_JAC)),
    ("se3_spline_value", Forward(SE3_SPLINE_VALUE)),
    ("se3_spline_vel", Forward(SE3_SPLINE_TWIST)),
    ("se3_spline_acc", Forward(SE3_SPLINE_TWIST)),
    // `0120` decision 7.
    ("so3_spline_jerk", Forward(SO3_SPLINE_JERK)),
    ("rn_spline_jerk", Forward(RN_SPLINE_JERK)),
    ("se3_spline_jerk", Forward(SE3_SPLINE_TWIST)),
    ("rn_spline_gram", Rule::Rounded("g")),
];

/// The rule of function id `fn_id`, if the table has one.
pub(crate) fn rule(fn_id: &str) -> Option<&'static Rule> {
    let family = match fn_id.rsplit_once("_n") {
        Some((f, n)) if f.starts_with("sen3_") && matches!(n, "1" | "2" | "3") => f,
        Some((f, n)) if matches!(f, "chol" | "chol_solve") && matches!(n, "3" | "6") => f,
        Some((f, n)) if f == "eig_sym" && matches!(n, "4" | "9" | "16" | "24" | "40" | "64") => f,
        _ => fn_id,
    };
    TABLE.iter().find(|(f, _)| *f == family).map(|(_, r)| r)
}

/// The score of one record.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Score {
    /// The record's error, in units of `u`.
    Finite(f64),
    /// Some output entry is NaN or infinite, or the error of a finite output overflows binary64;
    /// no error is reported.
    NonFinite,
}

/// `log2(1/u)`.
pub(crate) fn unit_bits(precision: Precision) -> usize {
    match precision {
        Precision::F64 => 53,
        Precision::F32 => 24,
    }
}

/// The exponent of the smallest normal number.
fn min_exp(precision: Precision) -> i32 {
    match precision {
        Precision::F64 => -1022,
        Precision::F32 => -126,
    }
}

/// The reference tensor of `field` and the subject's values for it, of the same length.
fn pair<'a>(
    rec: &'a Record,
    out: &'a Output,
    field: &str,
) -> Result<(&'a Tensor<Decimal>, &'a [f64]), String> {
    let y = rec
        .reference
        .get(field)
        .ok_or_else(|| format!("the reference has no `{field}`"))?;
    let yh = out
        .get(field)
        .ok_or_else(|| format!("the subject returned no `{field}`"))?;
    if yh.len() != y.data.len() {
        return Err(format!(
            "`{field}`: the subject returned {} values, the reference has {} (shape {:?})",
            yh.len(),
            y.data.len(),
            y.shape
        ));
    }
    Ok((y, yh))
}

/// Scores `out` against the reference of `rec` under `rules`.
pub(crate) fn score(
    rules: &[FieldRule],
    rec: &Record,
    out: &Output,
    precision: Precision,
) -> Result<Score, String> {
    let bits = unit_bits(precision);
    let mut worst = 0.0f64;
    for r in rules {
        let (y, yh) = pair(rec, out, r.field)?;
        if !yh.iter().all(|x| x.is_finite()) {
            return Ok(Score::NonFinite);
        }
        if precision == Precision::F32 && yh.iter().any(|&x| exact_f32(x).is_none()) {
            return Err(format!("`{}` is not exactly binary32", r.field));
        }
        let floor = match r.floor {
            Floor::Unit => vec![Dyadic {
                neg: false,
                mant: 1,
                exp: 0,
            }],
            Floor::Tiny => vec![Dyadic {
                neg: false,
                mant: 1,
                exp: min_exp(precision),
            }],
            Floor::Scale { input, skip } => rec
                .input(input)
                .and_then(|v| v.get(skip..))
                .ok_or_else(|| format!("the record has no input `{input}[{skip}..]`"))?
                .iter()
                .map(|&x| Dyadic::of(x))
                .collect(),
        };
        let aligned = match r.sign {
            SignRule::Fixed => false,
            SignRule::Align => true,
            SignRule::AlignAtW0 => rec
                .input("q")
                .and_then(<[f64]>::first)
                .is_some_and(|w| w.to_bits() == 0),
        };
        worst = worst.max(forward_u(&y.data, yh, &floor, aligned, bits));
    }
    Ok(if worst.is_finite() {
        Score::Finite(worst)
    } else {
        Score::NonFinite
    })
}

/// Every value of one score over one denominator `S = 2^p · 5^q`: times `S`, a decimal `A·10^c` is
/// `A·5^(c+q)·2^(c+p)` and a dyadic `m·2^k` is `m·2^(k+p)·5^q`, both integers. A zero has no
/// exponent to speak of and is 0.
struct Exact {
    p: i64,
    q: i64,
    s5: BigUint,
}

impl Exact {
    fn of<'a>(
        decimals: impl IntoIterator<Item = &'a Decimal>,
        dyadics: impl IntoIterator<Item = &'a Dyadic>,
    ) -> Self {
        let q = decimals
            .into_iter()
            .filter(|d| d.mant != 0)
            .map(|d| -i64::from(d.exp10))
            .fold(0, i64::max);
        let p = dyadics
            .into_iter()
            .filter(|d| d.mant != 0)
            .map(|d| -i64::from(d.exp))
            .fold(q, i64::max);
        Self { p, q, s5: five(q) }
    }

    fn dyadic(&self, d: &Dyadic) -> BigInt {
        if d.mant == 0 {
            return BigInt::default();
        }
        signed(
            d.neg,
            (BigUint::from(d.mant) << nonneg(i64::from(d.exp) + self.p)) * &self.s5,
        )
    }

    fn decimal(&self, d: &Decimal) -> BigInt {
        if d.mant == 0 {
            return BigInt::default();
        }
        let c = i64::from(d.exp10);
        signed(
            d.neg,
            (BigUint::from(d.mant) * five(c + self.q)) << nonneg(c + self.p),
        )
    }

    /// `S`.
    fn scale(&self) -> BigUint {
        &self.s5 << nonneg(self.p)
    }

    /// `S²`.
    fn square(&self) -> BigUint {
        (&self.s5 * &self.s5) << nonneg(2 * self.p)
    }
}

fn five(n: i64) -> BigUint {
    const MAX_CACHED: usize = 1200;
    static TABLE: std::sync::OnceLock<Vec<BigUint>> = std::sync::OnceLock::new();
    let exp = nonneg(n);
    let table = TABLE.get_or_init(|| {
        let mut v = Vec::with_capacity(MAX_CACHED + 1);
        let mut cur = BigUint::from(1u32);
        let base = BigUint::from(5u32);
        for _ in 0..=MAX_CACHED {
            v.push(cur.clone());
            cur *= &base;
        }
        v
    });
    if let Some(val) = table.get(exp) {
        val.clone()
    } else {
        BigUint::from(5u32).pow(exp as u32)
    }
}

fn signed(neg: bool, mag: BigUint) -> BigInt {
    BigInt::from_biguint(if neg { Sign::Minus } else { Sign::Plus }, mag)
}

fn square(b: &BigInt) -> BigUint {
    b.magnitude() * b.magnitude()
}

/// `sqrt(num / den)` in `u`, given `num` before its `2^(2·bits)`: `0/0` is 0, `x/0` is infinite.
fn ratio_u(num: &BigUint, den: &BigUint, bits: usize) -> f64 {
    if den.bits() == 0 {
        return if num.bits() == 0 { 0.0 } else { f64::INFINITY };
    }
    sqrt_ratio(&(num << (2 * bits)), den)
}

/// `‖ŷ − y‖ / (max(‖y‖, ‖floor‖) · 2^-bits)`, all of `y`, `ŷ` and `floor` exact; `aligned` takes
/// the smaller of `‖ŷ − y‖` and `‖ŷ + y‖`. `0/0` is 0, `x/0` is infinite, and so is an `F` past binary64.
fn forward_u(y: &[Decimal], yh: &[f64], floor: &[Dyadic], aligned: bool, bits: usize) -> f64 {
    let yh: Vec<Dyadic> = yh.iter().map(|&x| Dyadic::of(x)).collect();
    let ex = Exact::of(y, yh.iter().chain(floor));
    let sy: Vec<BigInt> = y.iter().map(|d| ex.decimal(d)).collect();
    let (mut minus, mut plus) = (BigUint::default(), BigUint::default());
    for (h, b) in yh.iter().map(|d| ex.dyadic(d)).zip(&sy) {
        minus += square(&(&h - b));
        if aligned {
            plus += square(&(&h + b));
        }
    }
    let err = if aligned { minus.min(plus) } else { minus };
    let sum_y: BigUint = sy.iter().map(square).sum();
    let sum_floor: BigUint = floor.iter().map(|d| square(&ex.dyadic(d))).sum();
    ratio_u(&err, &sum_y.max(sum_floor), bits)
}

/// The subject's values of `field`, `n` of them, finite and of the precision: `Ok(None)` when one
/// is not finite.
fn values<'a>(
    out: &'a Output,
    field: &str,
    n: usize,
    precision: Precision,
) -> Result<Option<&'a [f64]>, String> {
    let v = out
        .get(field)
        .ok_or_else(|| format!("the subject returned no `{field}`"))?;
    if v.len() != n {
        return Err(format!(
            "`{field}`: the subject returned {} values, not {n}",
            v.len()
        ));
    }
    if !v.iter().all(|x| x.is_finite()) {
        return Ok(None);
    }
    if precision == Precision::F32 && v.iter().any(|&x| exact_f32(x).is_none()) {
        return Err(format!("`{field}` is not exactly binary32"));
    }
    Ok(Some(v))
}

/// The reference values of `field`, `n` of them.
fn reference<'a>(rec: &'a Record, field: &str, n: usize) -> Result<&'a [Decimal], String> {
    let y = rec
        .reference
        .get(field)
        .ok_or_else(|| format!("the reference has no `{field}`"))?;
    if y.data.len() != n {
        return Err(format!(
            "the reference's `{field}` has {} values, not {n}",
            y.data.len()
        ));
    }
    Ok(&y.data)
}

/// A mask the subject reports as numbers: 1 set, 0 clear, anything else an error.
fn mask(values: &[f64], field: &str) -> Result<Vec<bool>, String> {
    values
        .iter()
        .map(|&v| match v {
            1.0 => Ok(true),
            0.0 => Ok(false),
            _ => Err(format!("`{field}` holds {v}, not a mask")),
        })
        .collect()
}

/// `field` against its reference rounded once to nearest at the precision: the largest distance in
/// ulps, `0` exactly when every value is that rounding. The 30-digit reference rounds as the exact
/// value does wherever the exact value is no nearer a midpoint than `10⁻³⁰` relative, which a
/// ratio of small integers is not (`gen/check_spline.py` checks every Gram entry).
fn rounded(field: &str, rec: &Record, out: &Output, precision: Precision) -> Result<Score, String> {
    let y = rec
        .reference
        .get(field)
        .ok_or_else(|| format!("the reference has no `{field}`"))?;
    let Some(yh) = values(out, field, y.data.len(), precision)? else {
        return Ok(Score::NonFinite);
    };
    let mut worst = 0u64;
    for (d, &x) in y.data.iter().zip(yh) {
        let ten = BigUint::from(10u32).pow(d.exp10.unsigned_abs());
        let (num, den) = match d.exp10 >= 0 {
            true => (BigUint::from(d.mant) * &ten, BigUint::from(1u32)),
            false => (BigUint::from(d.mant), ten),
        };
        let steps = match precision {
            Precision::F64 => {
                let want = ratio_to_f64(&num, &den);
                ulps_f64(x, if d.neg { -want } else { want })
            }
            Precision::F32 => {
                let want = ratio_to_f32(&num, &den);
                let got = exact_f32(x).ok_or("not binary32")?;
                ulps_f32(got, if d.neg { -want } else { want })
            }
        };
        worst = worst.max(steps);
    }
    Ok(Score::Finite(worst as f64))
}

/// The number of binary64 values from `a` to `b`, `+0` and `−0` one value.
fn ulps_f64(a: f64, b: f64) -> u64 {
    let key = |x: f64| {
        let bits = x.to_bits() as i128;
        if x.is_sign_negative() {
            -(bits & 0x7fff_ffff_ffff_ffff)
        } else {
            bits
        }
    };
    key(a).abs_diff(key(b)) as u64
}

/// [`ulps_f64`] for binary32.
fn ulps_f32(a: f32, b: f32) -> u64 {
    let key = |x: f32| {
        let bits = i64::from(x.to_bits());
        if x.is_sign_negative() {
            -(bits & 0x7fff_ffff)
        } else {
            bits
        }
    };
    key(a).abs_diff(key(b))
}

fn finite_or_nonfinite(worst: f64) -> Score {
    if worst.is_finite() {
        Score::Finite(worst)
    } else {
        Score::NonFinite
    }
}

/// `NUMERICS.md` §11's eigenvector error (`0056` decision 3), with `lambda`'s forward error beside
/// it: column `i` of `V` scores `min(‖v̂ᵢ − vᵢ‖, ‖v̂ᵢ + vᵢ‖) · gapᵢ / (‖λ‖₂ u)`, `gapᵢ` the
/// reference's `min_{j≠i} |λᵢ − λⱼ|`, so a repeated eigenvalue's column weighs 0. `n` is the
/// reference's: 3 for `eig3`, the id's for `eig_sym_n*`. With `relative_reading` (`eig_sym`,
/// `0111`), the
/// reference's `kappa` is read and [`relative`]'s reading counts too.
fn eigen(
    rec: &Record,
    out: &Output,
    precision: Precision,
    relative_reading: bool,
) -> Result<Score, String> {
    let bits = unit_bits(precision);
    let n = rec
        .reference
        .get("lambda")
        .map(|y| y.data.len())
        .ok_or("the reference has no `lambda`")?;
    let (lambda, v) = (reference(rec, "lambda", n)?, reference(rec, "V", n * n)?);
    let (Some(lh), Some(vh)) = (
        values(out, "lambda", n, precision)?,
        values(out, "V", n * n, precision)?,
    ) else {
        return Ok(Score::NonFinite);
    };
    let tiny = [Dyadic {
        neg: false,
        mant: 1,
        exp: min_exp(precision),
    }];
    let mut worst = forward_u(lambda, lh, &tiny, false, bits);
    let kappa = if relative_reading {
        reference(rec, "kappa", 1)?
    } else {
        &[]
    };
    let lh: Vec<Dyadic> = lh.iter().map(|&x| Dyadic::of(x)).collect();
    let vh: Vec<Dyadic> = vh.iter().map(|&x| Dyadic::of(x)).collect();
    let ex = Exact::of(lambda.iter().chain(v).chain(kappa), lh.iter().chain(&vh));
    let l: Vec<BigInt> = lambda.iter().map(|d| ex.decimal(d)).collect();
    let norm: BigUint = l.iter().map(square).sum();
    // `dᵢ²`, each column's aligned distance, over `S²`.
    let d: Vec<BigUint> = (0..n)
        .map(|i| {
            let (mut minus, mut plus) = (BigUint::default(), BigUint::default());
            for r in 0..n {
                let (h, y) = (ex.dyadic(&vh[n * i + r]), ex.decimal(&v[n * i + r]));
                minus += square(&(&h - &y));
                plus += square(&(&h + &y));
            }
            minus.min(plus)
        })
        .collect();
    for (i, di) in d.iter().enumerate() {
        let gap = (0..n)
            .filter(|&j| j != i)
            .map(|j| square(&(&l[i] - &l[j])))
            .min()
            .unwrap_or_default();
        // (d S)² (gap S)² / ((‖λ‖ S)² S²): every factor scaled by the one `S`.
        let num = di * gap;
        worst = worst.max(ratio_u(&num, &(&norm * ex.square()), bits));
    }
    if let [k] = kappa {
        let lh: Vec<BigInt> = lh.iter().map(|x| ex.dyadic(x)).collect();
        worst = worst.max(relative(&ex, &ex.decimal(k), &l, &lh, &d, bits));
    }
    Ok(finite_or_nonfinite(worst))
}

/// `NUMERICS.md` §11's relative reading of a positive definite `A` (`0111`): over the columns, the
/// larger of `|λ̂ᵢ − λᵢ| / (κ λᵢ u)` and `dᵢ · min(relgapᵢ, 1) / (κ u)`, `relgapᵢ = min_{j≠i}
/// |λᵢ − λⱼ| / sqrt(λᵢ λⱼ)`, `κ` the reference's condition number of the equilibrated `A`
/// (Demmel and Veselić's scale). It applies where `κ > 0` (the generator writes 0 off the
/// positive definite cone) and `κ u ≤ 2^-10`, inside the bound's hypothesis; elsewhere it is 0.
/// `kappa`, `l`, `lh` are times `S`, `d` times `S²`, as in [`eigen`].
fn relative(
    ex: &Exact,
    kappa: &BigInt,
    l: &[BigInt],
    lh: &[BigInt],
    d: &[BigUint],
    bits: usize,
) -> f64 {
    let k2 = square(kappa);
    let s2 = ex.square();
    // `κ² S² ≤ 2^(2(bits − 10)) S²`.
    if kappa.sign() != Sign::Plus || k2 > (&s2 << (2 * (bits - 10))) {
        return 0.0;
    }
    let mut worst = 0.0_f64;
    for i in 0..l.len() {
        let li2 = square(&l[i]);
        if l[i].sign() != Sign::Plus {
            return 0.0;
        }
        // (λ̂ − λ)² S² / (κ² λ²) with every factor times `S`: `S²` back in the numerator.
        let ev = ratio_u(&(square(&(&lh[i] - &l[i])) * &s2), &(&k2 * &li2), bits);
        // `relgapᵢ²` as the smallest of `(λᵢ − λⱼ)² / (λᵢ λⱼ)`, compared by cross products, capped
        // at 1.
        let (mut num, mut den) = (BigUint::from(1u32), BigUint::from(1u32));
        for j in (0..l.len()).filter(|&j| j != i) {
            let (a, b) = (
                square(&(&l[i] - &l[j])),
                (&l[i] * &l[j]).magnitude().clone(),
            );
            if &a * &den < &num * &b {
                (num, den) = (a, b);
            }
        }
        // d² relgap² / κ²: `d` and `κ²` are both times `S²`, which cancels.
        let vec = ratio_u(&(&d[i] * &num), &(&den * &k2), bits);
        worst = worst.max(ev).max(vec);
    }
    worst
}

/// `0101` decision 8's metric, the largest of:
///
/// - `sigma`'s forward error in `u‖σ‖₂`, floored as `eig3`'s `lambda` is;
/// - each column pair, `min_{s=±1} max(‖ûᵢ − s uᵢ‖, ‖v̂ᵢ − s vᵢ‖) · gapᵢ / (‖σ‖₂ u)`, one sign for
///   both factors, `gapᵢ = min_{j≠i} min(||σᵢ| − |σⱼ||, |σᵢ| + |σⱼ|)` from the reference, so a
///   repeated singular value's pair weighs 0;
/// - the backward error `‖A − ÛΣ̂V̂ᵀ‖_F / (‖A‖_F u)` against the record's own input `A`;
/// - the orthogonality `‖XᵀX − I‖_F / u` of each of `Û`, `V̂`;
/// - `1/u` where `σ̂₁ ≥ σ̂₂ ≥ |σ̂₃|` fails or `det Û` or `det V̂` is below zero.
///
/// Every value is an integer over one scale `S`, each term's ratio rounded once.
fn svd(rec: &Record, out: &Output, precision: Precision) -> Result<Score, String> {
    let bits = unit_bits(precision);
    let (sigma, u, v) = (
        reference(rec, "sigma", 3)?,
        reference(rec, "U", 9)?,
        reference(rec, "V", 9)?,
    );
    let a = rec
        .input("A")
        .filter(|a| a.len() == 9)
        .ok_or("the record has no 3x3 input `A`")?;
    let (Some(sh), Some(uh), Some(vh)) = (
        values(out, "sigma", 3, precision)?,
        values(out, "U", 9, precision)?,
        values(out, "V", 9, precision)?,
    ) else {
        return Ok(Score::NonFinite);
    };
    let tiny = [Dyadic {
        neg: false,
        mant: 1,
        exp: min_exp(precision),
    }];
    let mut worst = forward_u(sigma, sh, &tiny, false, bits);
    let ordered = sh[0] >= sh[1] && sh[1] >= sh[2].abs();

    let dyadics = |x: &[f64]| -> Vec<Dyadic> { x.iter().map(|&x| Dyadic::of(x)).collect() };
    let (shd, uhd, vhd, ad) = (dyadics(sh), dyadics(uh), dyadics(vh), dyadics(a));
    let ex = Exact::of(
        sigma.iter().chain(u).chain(v),
        shd.iter().chain(&uhd).chain(&vhd).chain(&ad),
    );
    let exact = |d: &[Dyadic]| -> Vec<BigInt> { d.iter().map(|d| ex.dyadic(d)).collect() };
    let (sh, uh, vh, a) = (exact(&shd), exact(&uhd), exact(&vhd), exact(&ad));
    let decimal = |d: &[Decimal]| -> Vec<BigInt> { d.iter().map(|d| ex.decimal(d)).collect() };
    let (s, u, v) = (decimal(sigma), decimal(u), decimal(v));
    let s2 = ex.square();
    let s4 = &s2 * &s2;

    // (d S)² (gap S)² / ((‖σ‖ S)² S²), as `eigen`'s.
    let norm: BigUint = s.iter().map(square).sum();
    let m: Vec<&BigUint> = s.iter().map(BigInt::magnitude).collect();
    for i in 0..3 {
        let gap = (0..3)
            .filter(|&j| j != i)
            .map(|j| {
                let apart = if m[i] >= m[j] {
                    m[i] - m[j]
                } else {
                    m[j] - m[i]
                };
                apart.min(m[i] + m[j])
            })
            .min()
            .unwrap_or_default();
        let column = |xh: &[BigInt], x: &[BigInt], flip: bool| -> BigUint {
            (3 * i..3 * i + 3)
                .map(|k| square(&if flip { &xh[k] + &x[k] } else { &xh[k] - &x[k] }))
                .sum()
        };
        let pair = |flip| column(&uh, &u, flip).max(column(&vh, &v, flip));
        let num = pair(false).min(pair(true)) * &gap * &gap;
        worst = worst.max(ratio_u(&num, &(&norm * &s2), bits));
    }

    // (A S) S² − Σₖ (Û S)(σ̂ S)(V̂ S), over ‖A S‖ S².
    let scale = BigInt::from(s2);
    let mut residual = BigUint::default();
    for c in 0..3 {
        for r in 0..3 {
            let usv: BigInt = (0..3)
                .map(|k| &uh[3 * k + r] * &sh[k] * &vh[3 * k + c])
                .sum();
            residual += square(&(&a[3 * c + r] * &scale - usv));
        }
    }
    let size: BigUint = a.iter().map(square).sum();
    worst = worst.max(ratio_u(&residual, &(&size * &s4), bits));

    // (X S)ᵀ(X S) − S² I over S², and the sign of det (X S) = x₀ · (x₁ × x₂).
    let mut inverted = false;
    for x in [&uh, &vh] {
        let dot =
            |i: usize, j: usize| -> BigInt { (0..3).map(|r| &x[3 * i + r] * &x[3 * j + r]).sum() };
        let mut off = BigUint::default();
        for i in 0..3 {
            for j in 0..3 {
                let g = dot(i, j);
                off += square(&if i == j { g - &scale } else { g });
            }
        }
        worst = worst.max(ratio_u(&off, &s4, bits));
        let at = |c: usize, r: usize| &x[3 * c + r];
        let det: BigInt = (0..3)
            .map(|r| {
                let (r1, r2) = ((r + 1) % 3, (r + 2) % 3);
                at(0, r) * (at(1, r1) * at(2, r2) - at(1, r2) * at(2, r1))
            })
            .sum();
        inverted |= det.sign() == Sign::Minus;
    }
    // `sign σ̂₃ = sign det A` has no test of its own: a dropped sign reads `2 |σ₃| / ‖A‖` in σ's
    // signed forward error and the backward error, and where `|σ₃|` is at rounding a backward
    // stable answer carries either sign, `A + 2σ₃ u₃v₃ᵀ` being as near as `A`.
    if !ordered || inverted {
        worst = worst.max(2f64.powi(bits as i32));
    }
    Ok(finite_or_nonfinite(worst))
}

/// `0102` decision 8's metric, the largest of:
///
/// - the forward error weighted by the projection's conditioning,
///   `‖R̂ − R‖_F · w / (2‖M‖_F u)`, `w = σ₂ + dσ₃` of the record's input `M` ([`polar_weight`]),
///   weight 0 where `w ≤ 0`, where the reference is one of several nearest rotations;
/// - the orthogonality `‖R̂ᵀR̂ − I‖_F / u`;
/// - `1/u` where `det R̂ ≤ 0`.
///
/// `w` is a weight, rounded to binary64 once; every other value is an integer over one scale `S`.
fn polar(rec: &Record, out: &Output, precision: Precision) -> Result<Score, String> {
    let bits = unit_bits(precision);
    let r = reference(rec, "R", 9)?;
    let m = rec
        .input("M")
        .filter(|m| m.len() == 9)
        .ok_or("the record has no 3x3 input `M`")?;
    let Some(rh) = values(out, "R", 9, precision)? else {
        return Ok(Score::NonFinite);
    };
    let w = polar_weight(r, m);
    let w = [Dyadic::of(if w > 0.0 { w } else { 0.0 })];

    let dyadics = |x: &[f64]| -> Vec<Dyadic> { x.iter().map(|&x| Dyadic::of(x)).collect() };
    let (rhd, md) = (dyadics(rh), dyadics(m));
    let ex = Exact::of(r, rhd.iter().chain(&md).chain(&w));
    let exact = |d: &[Dyadic]| -> Vec<BigInt> { d.iter().map(|d| ex.dyadic(d)).collect() };
    let (rh, m, w) = (exact(&rhd), exact(&md), ex.dyadic(&w[0]));
    let r: Vec<BigInt> = r.iter().map(|d| ex.decimal(d)).collect();
    let s2 = ex.square();

    // (‖R̂ − R‖ S)² (w S)² / (4 (‖M‖ S)² S²).
    let size: BigUint = m.iter().map(square).sum();
    let diff: BigUint = rh.iter().zip(&r).map(|(h, y)| square(&(h - y))).sum();
    let mut worst = if w.sign() == Sign::NoSign || size.bits() == 0 {
        0.0
    } else {
        ratio_u(&(diff * square(&w)), &((size * &s2) << 2), bits)
    };

    // (R̂ S)ᵀ(R̂ S) − S² I over S², and the sign of det (R̂ S) = r̂₀ · (r̂₁ × r̂₂).
    let scale = BigInt::from(s2.clone());
    let dot =
        |i: usize, j: usize| -> BigInt { (0..3).map(|k| &rh[3 * i + k] * &rh[3 * j + k]).sum() };
    let mut off = BigUint::default();
    for i in 0..3 {
        for j in 0..3 {
            let g = dot(i, j);
            off += square(&if i == j { g - &scale } else { g });
        }
    }
    worst = worst.max(ratio_u(&off, &(&s2 * &s2), bits));
    let at = |c: usize, k: usize| &rh[3 * c + k];
    let det: BigInt = (0..3)
        .map(|k| {
            let (k1, k2) = ((k + 1) % 3, (k + 2) % 3);
            at(0, k) * (at(1, k1) * at(2, k2) - at(1, k2) * at(2, k1))
        })
        .sum();
    if det.sign() != Sign::Plus {
        worst = worst.max(2f64.powi(bits as i32));
    }
    Ok(finite_or_nonfinite(worst))
}

/// `0117` decision 9's metric, the largest of:
///
/// - the rowwise backward error `maxᵢ ‖mᵢ − (ÛR̂)ᵢ‖ / (‖mᵢ‖ u)`; a zero row reads 0 where it is
///   reproduced exactly, else `1/u`;
/// - the orthogonality `‖R̂ᵀR̂ − I‖_F / u`;
/// - the forward errors `‖R̂ − R‖_F / (κ_R u)` and `‖Û − U‖_F / (κ_U ‖M‖_F u)`, the record's
///   `kappa_R` and `kappa_U`, each weighing 0 where its κ is 0 (the reference not unique);
/// - `1/u` where `det R̂ ≤ 0`, an entry below `Û`'s diagonal is not zero, `û₂₂ < 0` or `û₃₃ < 0`,
///   or `valid` is not `û₁₁ > 0 ∧ û₂₂ > 0 ∧ û₃₃ > 0`.
///
/// The κ are read rounded from the record; every other value is an integer over one scale `S`.
fn rq(rec: &Record, out: &Output, precision: Precision) -> Result<Score, String> {
    let bits = unit_bits(precision);
    let (u, r) = (reference(rec, "U", 9)?, reference(rec, "R", 9)?);
    let (ku, kr) = (reference(rec, "kappa_U", 1)?, reference(rec, "kappa_R", 1)?);
    let m = rec
        .input("M")
        .filter(|m| m.len() == 9)
        .ok_or("the record has no 3x3 input `M`")?;
    let (Some(uh), Some(rh), Some(valid)) = (
        values(out, "U", 9, precision)?,
        values(out, "R", 9, precision)?,
        values(out, "valid", 1, precision)?,
    ) else {
        return Ok(Score::NonFinite);
    };
    let valid = mask(valid, "valid")?[0];
    let one_over_u = 2f64.powi(bits as i32);
    // Column-major: `(r, c)` at `3c + r`; below the diagonal `(1, 0)`, `(2, 0)`, `(2, 1)`.
    let lower = [1, 2, 5].iter().any(|&k| uh[k] != 0.0);
    let diagonal = uh[0] > 0.0 && uh[4] > 0.0 && uh[8] > 0.0;
    let mut worst = if lower || uh[4] < 0.0 || uh[8] < 0.0 || valid != diagonal {
        one_over_u
    } else {
        0.0
    };

    let dyadics = |x: &[f64]| -> Vec<Dyadic> { x.iter().map(|&x| Dyadic::of(x)).collect() };
    let (uhd, rhd, md) = (dyadics(uh), dyadics(rh), dyadics(m));
    let ex = Exact::of(
        u.iter().chain(r).chain(ku).chain(kr),
        uhd.iter().chain(&rhd).chain(&md),
    );
    let exact = |d: &[Dyadic]| -> Vec<BigInt> { d.iter().map(|d| ex.dyadic(d)).collect() };
    let (uh, rh, m) = (exact(&uhd), exact(&rhd), exact(&md));
    let decimal = |d: &[Decimal]| -> Vec<BigInt> { d.iter().map(|d| ex.decimal(d)).collect() };
    let (u, r, ku, kr) = (decimal(u), decimal(r), decimal(ku), decimal(kr));
    let s2 = ex.square();
    let scale = BigInt::from(s2.clone());
    let s1 = BigInt::from(ex.scale());

    // Row i: Σ_c ((M S) S² − Σₖ (Û S)(R̂ S) S)² over (‖mᵢ S‖ S²)².
    for i in 0..3 {
        let residual: BigUint = (0..3)
            .map(|c| {
                let ur: BigInt = (0..3).map(|k| &uh[3 * k + i] * &rh[3 * c + k]).sum();
                square(&(&m[3 * c + i] * &scale - ur * &s1))
            })
            .sum();
        let size: BigUint = (0..3).map(|c| square(&m[3 * c + i])).sum();
        worst = worst.max(if size.bits() == 0 {
            if residual.bits() == 0 {
                0.0
            } else {
                one_over_u
            }
        } else {
            ratio_u(&residual, &(size * &s2 * &s2), bits)
        });
    }

    // (R̂ S)(R̂ S)ᵀ − S² I over S²: R̂ by rows, column-major storage.
    let dot =
        |i: usize, j: usize| -> BigInt { (0..3).map(|k| &rh[3 * k + i] * &rh[3 * k + j]).sum() };
    let mut off = BigUint::default();
    for i in 0..3 {
        for j in 0..3 {
            let g = dot(i, j);
            off += square(&if i == j { g - &scale } else { g });
        }
    }
    worst = worst.max(ratio_u(&off, &(&s2 * &s2), bits));
    let at = |row: usize, col: usize| &rh[3 * col + row];
    let det: BigInt = (0..3)
        .map(|k| {
            let (k1, k2) = ((k + 1) % 3, (k + 2) % 3);
            at(0, k) * (at(1, k1) * at(2, k2) - at(1, k2) * at(2, k1))
        })
        .sum();
    if det.sign() != Sign::Plus {
        worst = worst.max(one_over_u);
    }

    // ‖ΔR S‖² / (κ_R S)², and ‖ΔU S‖² S² / ((κ_U S)² ‖M S‖²).
    let diff = |xh: &[BigInt], x: &[BigInt]| -> BigUint {
        xh.iter().zip(x).map(|(h, y)| square(&(h - y))).sum()
    };
    if kr[0].sign() != Sign::NoSign {
        worst = worst.max(ratio_u(&diff(&rh, &r), &square(&kr[0]), bits));
    }
    let size: BigUint = m.iter().map(square).sum();
    if ku[0].sign() != Sign::NoSign && size.bits() != 0 {
        worst = worst.max(ratio_u(
            &(diff(&uh, &u) * &s2),
            &(square(&ku[0]) * size),
            bits,
        ));
    }
    Ok(finite_or_nonfinite(worst))
}

/// `σ₂ + dσ₃` of `M`, `d = sign det M`, from the reference `R`: for the nearest rotation,
/// `H = RᵀM` is symmetric with the eigenvalues `(σ₁, σ₂, dσ₃)`, so the sum of its two smallest,
/// `tr H − λ_max`. `N = 2S² sym(RᵀM)` is an integer matrix, exact from the 30-digit `R`, and
/// `λ_max(N)` is Newton's on its characteristic polynomial in integers from Gershgorin's bound:
/// above the largest root of a real-rooted cubic every step is short of the root, so the iterate
/// stays above it and stops within 3 of it. The weight is rounded once. A binary64 eigenvalue
/// carries `u‖M‖` absolute, all of the weight where the nearest rotation is not unique.
fn polar_weight(r: &[Decimal], m: &[f64]) -> f64 {
    let md: Vec<Dyadic> = m.iter().map(|&x| Dyadic::of(x)).collect();
    let ex = Exact::of(r, &md);
    let r: Vec<BigInt> = r.iter().map(|d| ex.decimal(d)).collect();
    let m: Vec<BigInt> = md.iter().map(|d| ex.dyadic(d)).collect();
    // (RᵀM)ᵢⱼ S² = Σₖ (R S)ₖᵢ (M S)ₖⱼ, column-major.
    let rtm =
        |i: usize, j: usize| -> BigInt { (0..3).map(|k| &r[3 * i + k] * &m[3 * j + k]).sum() };
    let n: [[BigInt; 3]; 3] =
        std::array::from_fn(|i| std::array::from_fn(|j| rtm(i, j) + rtm(j, i)));
    // det(λI − N) = λ³ − c₂λ² + c₁λ − c₀.
    let minor = |i: usize, j: usize| &n[i][i] * &n[j][j] - &n[i][j] * &n[j][i];
    let c2: BigInt = (0..3).map(|i| &n[i][i]).sum();
    let c1 = minor(0, 1) + minor(0, 2) + minor(1, 2);
    let c0: BigInt = (0..3)
        .map(|k| {
            let (k1, k2) = ((k + 1) % 3, (k + 2) % 3);
            &n[0][k] * (&n[1][k1] * &n[2][k2] - &n[1][k2] * &n[2][k1])
        })
        .sum();
    let mut x = (0..3)
        .map(|i| {
            &n[i][i]
                + (0..3)
                    .filter(|&j| j != i)
                    .map(|j| BigInt::from(n[i][j].magnitude().clone()))
                    .sum::<BigInt>()
        })
        .max()
        .unwrap_or_default();
    loop {
        let p = ((&x - &c2) * &x + &c1) * &x - &c0;
        let dp: BigInt = (&x * 3u32 - (&c2 << 1u32)) * &x + &c1;
        if p.sign() != Sign::Plus || dp.sign() != Sign::Plus {
            break;
        }
        let step = p / dp;
        if step.sign() == Sign::NoSign {
            break;
        }
        x -= step;
    }
    let w = c2 - x;
    let mag = ratio_to_f64(w.magnitude(), &(ex.square() << 1));
    if w.sign() == Sign::Minus {
        -mag
    } else {
        mag
    }
}

/// `0122` decision 6's metric, the largest of:
///
/// - `NUMERICS.md` §11's nearest-rotation metric on `R̂ = R_h(q̂)` against `R = R_h(q̄)`:
///   `‖R̂ − R‖_F · w / (2‖M‖_F u)`, `w = σ₂ + dσ₃` of `M = Σ wᵢ R(qᵢ)`, the exact sum of the stored
///   samples, which the reference reads as `w / ‖M‖_F = (λ₁ + λ₂) / ‖λ‖₂` (`λ = (dσ₃, σ₂, σ₁)/W`,
///   `‖M‖_F = W‖λ‖₂`); weight 0 where `λ₁ + λ₂ ≤ 0`, where the reference stores no rotation
///   (`q̄ = 0`, the mean not unique); `‖R̂ᵀR̂ − I‖_F / u`; and `1/u` where `det R̂ ≤ 0`. `R_h` is the
///   homogeneous form, `‖q‖² R(q/‖q‖)`, exact in integers, so a quaternion off the unit sphere by
///   `η` reads `2√3 |η| / u` in the orthogonality;
/// - `λ`'s forward error on a floor of 1 (each `λₖ ∈ [−1, 1]`), where the subject returns one. An
///   oracle with no `λ` (nalgebra's `UnitQuaternion::mean_of`) is scored on `q̂` alone.
///
/// Every value is an integer over one scale, the weight included: only the root is rounded.
fn chordal(rec: &Record, out: &Output, precision: Precision) -> Result<Score, String> {
    let bits = unit_bits(precision);
    let (q, lambda) = (reference(rec, "q", 4)?, reference(rec, "lambda", 3)?);
    let Some(qh) = values(out, "q", 4, precision)? else {
        return Ok(Score::NonFinite);
    };
    let mut worst = 0.0f64;
    if out.contains_key("lambda") {
        let Some(lh) = values(out, "lambda", 3, precision)? else {
            return Ok(Score::NonFinite);
        };
        worst = forward_u(lambda, lh, &[Dyadic::of(1.0)], false, bits);
    }

    let qhd: Vec<Dyadic> = qh.iter().map(|&x| Dyadic::of(x)).collect();
    let ex = Exact::of(q, &qhd);
    let rh = rot_h(&qhd.iter().map(|d| ex.dyadic(d)).collect::<Vec<_>>());
    let r = rot_h(&q.iter().map(|d| ex.decimal(d)).collect::<Vec<_>>());
    let s2 = ex.square();
    let s4 = &s2 * &s2;

    // (λ₁ + λ₂)² / (4 ‖λ‖²) over one scale of its own, which cancels.
    let el = Exact::of(lambda, &[] as &[Dyadic]);
    let l: Vec<BigInt> = lambda.iter().map(|d| el.decimal(d)).collect();
    let sum12 = &l[0] + &l[1];
    if sum12.sign() == Sign::Plus {
        // (‖R̂ − R‖ S²)² (λ₁ + λ₂)² / (S⁴ · 4 ‖λ‖²).
        let diff: BigUint = rh.iter().zip(&r).map(|(h, y)| square(&(h - y))).sum();
        let size: BigUint = l.iter().map(square).sum();
        worst = worst.max(ratio_u(
            &(diff * square(&sum12)),
            &((&s4 * size) << 2),
            bits,
        ));
    }

    // (R̂ S²)ᵀ(R̂ S²) − S⁴ I over S⁴, and the sign of det (R̂ S²), column-major.
    let scale = BigInt::from(s4.clone());
    let dot =
        |i: usize, j: usize| -> BigInt { (0..3).map(|k| &rh[3 * i + k] * &rh[3 * j + k]).sum() };
    let mut off = BigUint::default();
    for i in 0..3 {
        for j in 0..3 {
            let g = dot(i, j);
            off += square(&if i == j { g - &scale } else { g });
        }
    }
    worst = worst.max(ratio_u(&off, &(&s4 * &s4), bits));
    let at = |c: usize, k: usize| &rh[3 * c + k];
    let det: BigInt = (0..3)
        .map(|k| {
            let (k1, k2) = ((k + 1) % 3, (k + 2) % 3);
            at(0, k) * (at(1, k1) * at(2, k2) - at(1, k2) * at(2, k1))
        })
        .sum();
    if det.sign() != Sign::Plus {
        worst = worst.max(2f64.powi(bits as i32));
    }
    Ok(finite_or_nonfinite(worst))
}

/// `R_h(q) = ‖q‖² R(q/‖q‖)` of the integers `q = [w, x, y, z]` (`NUMERICS.md` §1's `R(q)` with
/// `w² − ‖v‖²` on the diagonal), column-major.
fn rot_h(q: &[BigInt]) -> Vec<BigInt> {
    let (w, x, y, z) = (&q[0], &q[1], &q[2], &q[3]);
    let (ww, xx, yy, zz) = (w * w, x * x, y * y, z * z);
    let two = |a: BigInt| a << 1u32;
    vec![
        &ww + &xx - &yy - &zz,
        two(x * y + w * z),
        two(x * z - w * y),
        two(x * y - w * z),
        &ww - &xx + &yy - &zz,
        two(y * z + w * x),
        two(x * z + w * y),
        two(y * z - w * x),
        &ww - &xx - &yy + &zz,
    ]
}

/// `NUMERICS.md` §11's root-set distance (`0056` decision 3): the Hausdorff distance between the
/// valid slots and the three reference roots `re + i·im`, each real root to its nearest valid slot
/// and each valid slot to its nearest root, over `max(‖Z‖₂, smallest normal) · u`. Every distance
/// is capped at `‖Z‖₂`, a total loss, and with no valid slot at all each real root is at the cap:
/// the worst answer reads `1/u` and no-regress orders "no root" below "a root far off".
fn roots(rec: &Record, out: &Output, precision: Precision) -> Result<Score, String> {
    let bits = unit_bits(precision);
    let (re, im) = (reference(rec, "re", 3)?, reference(rec, "im", 3)?);
    let valid = mask(
        out.get("valid").ok_or("the subject returned no `valid`")?,
        "valid",
    )?;
    let slots = out.get("roots").ok_or("the subject returned no `roots`")?;
    if valid.len() != 3 || slots.len() != 3 {
        return Err("`roots` and `valid` hold three slots each".into());
    }
    let answered: Vec<f64> = slots
        .iter()
        .zip(&valid)
        .filter_map(|(&r, &ok)| ok.then_some(r))
        .collect();
    if !answered.iter().all(|x| x.is_finite()) {
        return Ok(Score::NonFinite);
    }
    if precision == Precision::F32 && answered.iter().any(|&x| exact_f32(x).is_none()) {
        return Err("`roots` is not exactly binary32".into());
    }
    let rh: Vec<Dyadic> = answered.iter().map(|&x| Dyadic::of(x)).collect();
    let tiny = Dyadic {
        neg: false,
        mant: 1,
        exp: min_exp(precision),
    };
    let ex = Exact::of(re.iter().chain(im), rh.iter().chain([&tiny]));
    let z: Vec<(BigInt, BigInt)> = re
        .iter()
        .zip(im)
        .map(|(a, b)| (ex.decimal(a), ex.decimal(b)))
        .collect();
    let rh: Vec<BigInt> = rh.iter().map(|d| ex.dyadic(d)).collect();
    let norm: BigUint = z.iter().map(|(a, b)| square(a) + square(b)).sum();
    let dist = |r: &BigInt, (a, b): &(BigInt, BigInt)| square(&(r - a)) + square(b);
    let mut far = BigUint::default();
    for zi in z.iter().filter(|(_, b)| b.sign() == Sign::NoSign) {
        let near = rh.iter().map(|r| dist(r, zi)).min();
        far = far.max(near.unwrap_or_else(|| norm.clone()));
    }
    for r in &rh {
        far = far.max(z.iter().map(|zi| dist(r, zi)).min().unwrap_or_default());
    }
    let far = far.min(norm.clone());
    let floor = square(&ex.dyadic(&tiny));
    Ok(finite_or_nonfinite(ratio_u(&far, &norm.max(floor), bits)))
}

/// `NUMERICS.md` §11's mask rule (`0056` decision 3): a reported mask that is not the reference's
/// reads `1/u`; where both are clear the values beside it are not scored, where both are set they
/// are, under `fields`.
fn masked(
    field: &str,
    fields: &[FieldRule],
    rec: &Record,
    out: &Output,
    precision: Precision,
) -> Result<Score, String> {
    let want = reference(rec, field, 1)?[0].mant != 0;
    let got = mask(
        out.get(field)
            .ok_or_else(|| format!("the subject returned no `{field}`"))?,
        field,
    )?;
    let &[got] = got.as_slice() else {
        return Err(format!("`{field}` holds one mask"));
    };
    if got != want {
        return Ok(Score::Finite(2f64.powi(unit_bits(precision) as i32)));
    }
    if !want {
        return Ok(Score::Finite(0.0));
    }
    score(fields, rec, out, precision)
}

/// `NUMERICS.md` §11's expected non-finite rule (`0061` decision 3). Where the reference `det` is
/// exactly 0 the inverse does not exist: a non-finite `inv` (every entry) is the answer and a
/// finite entry reads `1/u`, and `det` is scored absolutely, `|det̂| / (‖A‖_F² u)`. Elsewhere `inv`
/// and `det` are scored by forward error.
fn adjugate(rec: &Record, out: &Output, precision: Precision) -> Result<Score, String> {
    if reference(rec, "det", 1)?[0].mant != 0 {
        return score(ADJUGATE, rec, out, precision);
    }
    let (_, inv) = pair(rec, out, "inv")?;
    let (_, det) = pair(rec, out, "det")?;
    let bits = unit_bits(precision);
    if inv.iter().any(|x| x.is_finite()) {
        return Ok(Score::Finite(2f64.powi(bits as i32)));
    }
    let &[d] = det else {
        return Err("`det` holds one value".to_string());
    };
    if precision == Precision::F32 && exact_f32(d).is_none() {
        return Err("`det` is not exactly binary32".to_string());
    }
    if d.to_bits() << 1 == 0 {
        return Ok(Score::Finite(0.0));
    }
    let a = rec
        .input("A")
        .ok_or_else(|| "the record has no input `A`".to_string())?;
    let size: f64 = a.iter().map(|x| x * x).sum();
    Ok(finite_or_nonfinite(d.abs() / size * 2f64.powi(bits as i32)))
}

/// `NUMERICS.md` §11's direction metric (`0063` decision 5) on the `n`-vector `field`:
/// `max(atan2(‖ŷ ∧ y‖, ŷ·y)/u, |‖ŷ‖² - 1|/(2u))`, the angle to the reference and the drift off the
/// sphere, which the angle cannot see. `sign_free` (`0085`) reads `|ŷ·y|`: `ŷ` and `−ŷ` are one
/// point, as `q` and `−q` are one rotation.
///
/// Formed exactly as [`forward_u`] is: `‖ŷ ∧ y‖² = ‖ŷ‖²‖y‖² − (ŷ·y)²` (Lagrange; `‖ŷ × y‖²` in ℝ³),
/// `ŷ·y` and `‖ŷ‖²` are integers over one scale, so the tangent `‖ŷ ∧ y‖/(ŷ·y)` and the drift are
/// each rounded once. The angle is the tangent itself below `2^-26`, where `atan x = x(1 - x²/3 +
/// …)` is `x` to the bit; above it the error is gross and `f64::atan` of the rounded tangent reads
/// it.
fn direction(
    field: &str,
    n: usize,
    sign_free: bool,
    rec: &Record,
    out: &Output,
    precision: Precision,
) -> Result<Score, String> {
    let bits = unit_bits(precision);
    let y = reference(rec, field, n)?;
    let Some(yh) = values(out, field, n, precision)? else {
        return Ok(Score::NonFinite);
    };
    let yh: Vec<Dyadic> = yh.iter().map(|&x| Dyadic::of(x)).collect();
    let ex = Exact::of(y, &yh);
    let a: Vec<BigInt> = yh.iter().map(|d| ex.dyadic(d)).collect();
    let b: Vec<BigInt> = y.iter().map(|d| ex.decimal(d)).collect();
    let n2: BigUint = a.iter().map(square).sum();
    let angle = angle_u(&a, &b, sign_free, bits);
    let s2 = ex.square();
    let excess = if n2 >= s2 { &n2 - &s2 } else { &s2 - &n2 };
    let excess = excess << (bits - 1);
    let drift = sqrt_ratio(&(&excess * &excess), &(&s2 * &s2));
    Ok(finite_or_nonfinite(angle.max(drift)))
}

/// The angle between the integer vectors `a` and `b` in `u`, [`direction`]'s: the tangent
/// `‖a ∧ b‖/(a·b)` rounded once, itself below `2^-26` and `atan` of it above; at or past a right
/// angle `π/2 + atan(|a·b|/‖a ∧ b‖)`. `sign_free` reads `|a·b|`.
fn angle_u(a: &[BigInt], b: &[BigInt], sign_free: bool, bits: usize) -> f64 {
    let n2: BigUint = a.iter().map(square).sum();
    let m2: BigUint = b.iter().map(square).sum();
    let mut dot: BigInt = a.iter().zip(b).map(|(p, q)| p * q).sum();
    if sign_free && dot.sign() == Sign::Minus {
        dot = -dot;
    }
    // Cauchy–Schwarz: never negative, and exactly 0 for parallel vectors.
    let wedge2 = &n2 * &m2 - square(&dot);
    let unit = (-(bits as f64)).exp2();
    if dot.sign() == Sign::Plus {
        let t = ratio_u(&wedge2, &square(&dot), bits);
        if t * unit < (-26.0f64).exp2() {
            t
        } else {
            (t * unit).atan() / unit
        }
    } else {
        // At or past a right angle, a total loss, read as the angle it is: `π/2 + atan(|ŷ·y| /
        // ‖ŷ ∧ y‖)`, with an exactly antipodal `ŷ` (`ŷ ∧ y = 0`) at `π`.
        let t = sqrt_ratio(&square(&dot), &wedge2.max(BigUint::from(1u32)));
        (core::f64::consts::FRAC_PI_2 + t.atan()) / unit
    }
}

/// `x` and `z` of a frame record (`0123`), three values each, as stored: possibly non-finite.
fn frame_inputs(rec: &Record) -> Result<(&[f64], &[f64]), String> {
    let get = |k: &str| {
        rec.input(k)
            .filter(|v| v.len() == 3)
            .ok_or_else(|| format!("the record has no 3-vector input `{k}`"))
    };
    Ok((get("x")?, get("z")?))
}

/// `0123` decision 6's expected non-finite reading: a record with a non-finite input is answered
/// non-finite, every entry of every field in `fields` the subject returns, with a clear `valid`
/// where it returns one; anything else reads `1/u`.
fn expected_nonfinite(out: &Output, fields: &[&str], bits: usize) -> Result<Score, String> {
    let one_over_u = 2f64.powi(bits as i32);
    for key in fields {
        if out
            .get(*key)
            .is_some_and(|v| v.iter().any(|x| x.is_finite()))
        {
            return Ok(Score::Finite(one_over_u));
        }
    }
    if let Some(v) = out.get("valid") {
        if mask(v, "valid")?.iter().any(|&m| m) {
            return Ok(Score::Finite(one_over_u));
        }
    }
    Ok(Score::Finite(0.0))
}

/// `0123` decision 6's metric on `so3_from_x_z`, the largest of:
///
/// - the angle between `q̂` and the reference `q`, sign-free (`so3_from_matrix`'s direction
///   metric), times the reference `sin ψ`, the map's conditioning; weight 0 where the reference has
///   no frame (`valid` 0, `q` stored 0);
/// - the angle between `R(q̂) e_x` and `x`, unweighted: `x` is the exact axis, conditioned at 1 for
///   every `ψ`, and a frame that is not orthonormal before `SO3::from_matrix` reads here, since
///   Shepperd's quotients then tilt every axis by its error (where `x ≠ 0`);
/// - the orthonormality of `R(q̂)`, read on the quaternion as `|‖q̂‖² − 1|/u`: `R(q̂)` is a rotation
///   times `‖q̂‖²`, and forming the matrix would add its own rounding, about `20 u`;
/// - `|sin ψ̂ − sin ψ|/u`, where the subject returns a sine;
/// - `1/u` where `valid` is set on an exactly degenerate input or clear where the reference
///   `sin ψ > 4u`, where the subject returns a mask.
///
/// A record with a non-finite input is [`expected_nonfinite`]. An oracle with no sine or mask
/// (nalgebra's `face_towards`) is scored on `q̂` alone.
fn frame(rec: &Record, out: &Output, precision: Precision) -> Result<Score, String> {
    let bits = unit_bits(precision);
    let one_over_u = 2f64.powi(bits as i32);
    let (x, z) = frame_inputs(rec)?;
    let (q, sin, valid) = (
        reference(rec, "q", 4)?,
        reference(rec, "sin", 1)?,
        reference(rec, "valid", 1)?,
    );
    if !out.contains_key("q") {
        return Err("the subject returned no `q`".to_string());
    }
    if !x.iter().chain(z).all(|v| v.is_finite()) {
        return expected_nonfinite(out, &["q", "sin"], bits);
    }
    let Some(qh) = values(out, "q", 4, precision)? else {
        return Ok(Score::NonFinite);
    };
    let has_frame = valid[0].mant != 0;
    // `sin ψ ≥ 0`, rounded once: a weight.
    let es = Exact::of(sin, core::iter::empty::<&Dyadic>());
    let s = ratio_to_f64(es.decimal(&sin[0]).magnitude(), &es.scale());
    let mut worst = 0.0f64;
    if out.contains_key("valid") {
        let Some(v) = values(out, "valid", 1, precision)? else {
            return Ok(Score::NonFinite);
        };
        let set = mask(v, "valid")?[0];
        if (set && !has_frame) || (!set && s > 4.0 / one_over_u) {
            worst = one_over_u;
        }
    }
    if out.contains_key("sin") {
        let Some(sh) = values(out, "sin", 1, precision)? else {
            return Ok(Score::NonFinite);
        };
        worst = worst.max(forward_u(sin, sh, &[Dyadic::of(1.0)], false, bits));
    }
    let qhd: Vec<Dyadic> = qh.iter().map(|&v| Dyadic::of(v)).collect();
    let xd: Vec<Dyadic> = x.iter().map(|&v| Dyadic::of(v)).collect();
    let ex = Exact::of(q, qhd.iter());
    let a: Vec<BigInt> = qhd.iter().map(|d| ex.dyadic(d)).collect();
    let s2 = ex.square();
    let n2: BigUint = a.iter().map(square).sum();
    let excess = if n2 >= s2 { &n2 - &s2 } else { &s2 - &n2 };
    worst = worst.max(ratio_u(&square(&BigInt::from(excess)), &(&s2 * &s2), bits));
    if has_frame {
        let b: Vec<BigInt> = q.iter().map(|d| ex.decimal(d)).collect();
        worst = worst.max(angle_u(&a, &b, true, bits) * s);
    }
    if xd.iter().any(|d| d.mant != 0) {
        // R_h(q̂) e_x = (w² + x² − y² − z², 2(xy + wz), 2(xz − wy)), a direction; `x` exactly.
        let (w, i, j, k) = (&a[0], &a[1], &a[2], &a[3]);
        let col = [
            w * w + i * i - j * j - k * k,
            (i * j + w * k) << 1u32,
            (i * k - w * j) << 1u32,
        ];
        let ex = Exact::of(core::iter::empty::<&Decimal>(), xd.iter());
        let xi: Vec<BigInt> = xd.iter().map(|d| ex.dyadic(d)).collect();
        worst = worst.max(angle_u(&col, &xi, false, bits));
    }
    Ok(finite_or_nonfinite(worst))
}

/// `0123` decision 6's metric on `so3_from_x_z_jac`: each block's forward error weighted by
/// `sin²ψ` of the reference in the block's own units, `‖Ĵ − J‖_F ‖v‖ sin²ψ / u`, `v` the input it
/// differentiates by (`x` for `Jx_*`, `z` for `Jz_*`): the block is `1/(‖v‖ sin ψ)` in size and
/// its conditioning `1/sin ψ` again (the `cot ψ` entry's derivative is `1/sin²ψ`), so a block at
/// its conditioning reads `O(1)` at every `ψ`. Where the reference has no frame the blocks are
/// zero, scored absolutely, `‖Ĵ‖_F/u`. A record with a non-finite input is
/// [`expected_nonfinite`].
fn frame_jac(rec: &Record, out: &Output, precision: Precision) -> Result<Score, String> {
    let bits = unit_bits(precision);
    let (x, z) = frame_inputs(rec)?;
    let (sin, valid) = (reference(rec, "sin", 1)?, reference(rec, "valid", 1)?);
    for key in FRAME_BLOCKS {
        if !out.contains_key(key) {
            return Err(format!("the subject returned no `{key}`"));
        }
    }
    if !x.iter().chain(z).all(|v| v.is_finite()) {
        return expected_nonfinite(out, &FRAME_BLOCKS, bits);
    }
    let mut worst = 0.0f64;
    for key in FRAME_BLOCKS {
        let j = reference(rec, key, 9)?;
        let Some(jh) = values(out, key, 9, precision)? else {
            return Ok(Score::NonFinite);
        };
        if valid[0].mant == 0 {
            worst = worst.max(forward_u(j, jh, &[Dyadic::of(1.0)], false, bits));
            continue;
        }
        let v = if key.starts_with("Jx") { x } else { z };
        let (jhd, vd): (Vec<Dyadic>, Vec<Dyadic>) = (
            jh.iter().map(|&e| Dyadic::of(e)).collect(),
            v.iter().map(|&e| Dyadic::of(e)).collect(),
        );
        let ex = Exact::of(j.iter().chain(sin), jhd.iter().chain(&vd));
        let diff: BigUint = jhd
            .iter()
            .zip(j)
            .map(|(h, y)| square(&(ex.dyadic(h) - ex.decimal(y))))
            .sum();
        let vv: BigUint = vd.iter().map(|d| square(&ex.dyadic(d))).sum();
        let s2 = square(&ex.decimal(&sin[0]));
        // (ΔJ S)² (v S)² (sin S)⁴ over S⁸.
        let sc = ex.square();
        let den = &sc * &sc * &sc * &sc;
        worst = worst.max(ratio_u(&(diff * vv * &s2 * &s2), &den, bits));
    }
    Ok(finite_or_nonfinite(worst))
}

/// `so3_from_x_z_jac`'s blocks: `∂δ/∂x` and `∂δ/∂z` on the right, then on the left.
const FRAME_BLOCKS: [&str; 4] = ["Jx_r", "Jz_r", "Jx_l", "Jz_l"];

/// A shift or power that is non-negative by construction.
fn nonneg(n: i64) -> usize {
    debug_assert!(n >= 0);
    usize::try_from(n).unwrap_or(0)
}

#[cfg(test)]
#[allow(clippy::float_cmp)]
mod tests {
    use super::*;
    use crate::conformance::testkit::record;

    const U: f64 = 1.0 / (1u64 << 53) as f64;

    fn field_score(
        y: &[&str],
        yh: &[f64],
        floor: Floor,
        sign: SignRule,
        inputs: &[(&str, &[f64])],
    ) -> Result<f64, String> {
        let rec = record(inputs, &[("v", y)])?;
        let out = Output::from([("v".to_string(), yh.to_vec())]);
        finite(score(
            &[field("v", floor, sign)],
            &rec,
            &out,
            Precision::F64,
        )?)
    }

    fn finite(score: Score) -> Result<f64, String> {
        match score {
            Score::Finite(f) => Ok(f),
            other => Err(format!("{other:?}")),
        }
    }

    fn plain(y: &[&str], yh: &[f64]) -> Result<f64, String> {
        field_score(y, yh, Floor::Unit, SignRule::Fixed, &[])
    }

    fn near(a: f64, b: f64) {
        assert!((a - b).abs() <= 1e-15 * b.abs(), "{a} vs {b}");
    }

    #[test]
    fn one_ulp_above_one_is_two_u() -> Result<(), String> {
        assert_eq!(plain(&["1e0"], &[1.0 + f64::EPSILON])?, 2.0);
        assert_eq!(plain(&["1e0"], &[1.0 - f64::EPSILON / 2.0])?, 1.0);
        assert_eq!(plain(&["1e0"], &[1.0])?, 0.0);
        Ok(())
    }

    #[test]
    fn the_error_is_norm_wise_over_the_whole_field() -> Result<(), String> {
        // ulp(3) = 2^-51, ulp(4) = 2^-50 (4 sits on a binade edge, so the step up is 2^-50).
        near(
            plain(&["3e0", "4e0"], &[3.0 + 2.0 * f64::EPSILON, 4.0])?,
            0.8,
        );
        let both = plain(
            &["3e0", "4e0"],
            &[3.0 + 2.0 * f64::EPSILON, 4.0 + 4.0 * f64::EPSILON],
        )?;
        near(both, 4.0 * 5.0f64.sqrt() / 5.0);
        Ok(())
    }

    #[test]
    fn the_reference_is_never_rounded_first() -> Result<(), String> {
        // 0.1f64 = 3602879701896397 / 2^55; minus 1/10 is 2^-55 / 5, and (2^-55 / 5) / (0.1 u) = 1/2.
        let relative = |y: &str, yh| field_score(&[y], &[yh], Floor::Tiny, SignRule::Fixed, &[]);
        assert_eq!(relative("1e-1", 0.1)?, 0.5);
        // 5e2 has a positive decimal exponent; ulp(500) = 2^-44: 2^-44 / (500 u) = 1.024.
        near(plain(&["5e2"], &[500.0 + 2.0f64.powi(-44)])?, 1.024);
        // A reference off every double by 1e-30 relative still resolves 1e-14 of u.
        let f = plain(&["1.00000000000000000000000000001e0"], &[1.0])?;
        assert!((f * U - 1e-29).abs() < 1e-40, "{f}");
        Ok(())
    }

    #[test]
    fn the_floor_keeps_a_zero_reference_finite_and_sets_the_scale() -> Result<(), String> {
        let unit = |y: &str, yh: f64| plain(&[y], &[yh]);
        assert_eq!(unit("0e0", 0.0)?, 0.0);
        assert_eq!(unit("0e0", -0.0)?, 0.0);
        assert_eq!(unit("0e0", U)?, 1.0);
        let tiny = |y: &str, yh: f64| field_score(&[y], &[yh], Floor::Tiny, SignRule::Fixed, &[]);
        assert_eq!(tiny("0e0", 0.0)?, 0.0);
        assert_eq!(tiny("0e0", f64::from_bits(1))?, 2.0);
        // A total loss of 1e-20: absolute under floor 1, the full 1/u under the smallest normal.
        near(unit("1e-20", 0.0)?, 1e-20 / U);
        assert_eq!(tiny("1e-20", 0.0)?, 9_007_199_254_740_992.0);
        Ok(())
    }

    #[test]
    fn the_translation_floor_is_the_norm_of_the_inputs_translation_entries() -> Result<(), String> {
        let scale = Floor::Scale {
            input: "tau",
            skip: 1,
        };
        let tau: &[(&str, &[f64])] = &[("tau", &[0.5, 3000.0, 4000.0])];
        // ‖y‖ = 10 sits under the scale ‖ρ‖ = 5000; ulp(10) = 2^-49: 2^-49 / (5000 u) = 16 / 5000.
        let f = field_score(
            &["10e0", "0e0"],
            &[10.0 + 2.0f64.powi(-49), 0.0],
            scale,
            SignRule::Fixed,
            tau,
        )?;
        near(f, 16.0 / 5000.0);
        let scale = Floor::Scale {
            input: "tau",
            skip: 1,
        };
        assert!(field_score(&["1e0"], &[1.0], scale, SignRule::Fixed, &[]).is_err());
        Ok(())
    }

    #[test]
    fn signs_align_for_quaternions_and_at_w_plus_zero_only() -> Result<(), String> {
        let q = ["1e0", "0e0", "0e0", "0e0"];
        let flipped = [-1.0, 0.0, 0.0, 0.0];
        let f = |sign, w: f64| {
            field_score(
                &q,
                &flipped,
                Floor::Unit,
                sign,
                &[("q", &[w, 0.0, 0.0, 0.0])],
            )
        };
        assert_eq!(f(SignRule::Fixed, 1.0)?, 2.0 / U);
        assert_eq!(f(SignRule::Align, 1.0)?, 0.0);
        assert_eq!(f(SignRule::AlignAtW0, 0.0)?, 0.0);
        assert_eq!(f(SignRule::AlignAtW0, -0.0)?, 2.0 / U);
        assert_eq!(f(SignRule::AlignAtW0, 1e-3)?, 2.0 / U);
        // Alignment picks the nearer sign, not always the flip: one ulp off after flipping is 2 u.
        let off = [-(1.0 + f64::EPSILON), 0.0, 0.0, 0.0];
        assert_eq!(
            field_score(&q, &off, Floor::Unit, SignRule::Align, &[])?,
            2.0
        );
        Ok(())
    }

    #[test]
    fn non_finite_outputs_are_not_scored() -> Result<(), String> {
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let rec = record(&[], &[("v", &["1e0", "2e0"])])?;
            let out = Output::from([("v".to_string(), vec![1.0, bad])]);
            let s = score(
                &[field("v", Floor::Unit, SignRule::Fixed)],
                &rec,
                &out,
                Precision::F64,
            )?;
            assert_eq!(s, Score::NonFinite);
        }
        Ok(())
    }

    #[test]
    fn subnormals_are_judged_by_their_quantization() -> Result<(), String> {
        let tiny = |y: &str, yh: f64| field_score(&[y], &[yh], Floor::Tiny, SignRule::Fixed, &[]);
        let y = "1e-311";
        let rounded = y.parse::<Decimal>()?.to_f64();
        assert!(rounded > 0.0 && rounded < f64::MIN_POSITIVE);
        assert!(tiny(y, rounded)? <= 1.0);
        let up = tiny(y, rounded.next_up())?;
        assert!((1.0..=3.0).contains(&up), "{up}");
        // 2^-1074 to 30 digits, met by the smallest subnormal: the reference's own rounding only.
        let f = tiny("4.94065645841246544176568792868e-324", f64::from_bits(1))?;
        assert!(f > 0.0 && f < 1e-29, "{f}");
        // Under a floor of 1 the same total loss is invisible, which is why tangents do not use it.
        assert!(plain(&[y], &[0.0])? < 1e-290);
        Ok(())
    }

    #[test]
    fn a_record_scores_its_worst_field() -> Result<(), String> {
        let rec = record(&[], &[("a", &["1e0"]), ("b", &["1e0"])])?;
        let out = Output::from([
            ("a".to_string(), vec![1.0 + f64::EPSILON]),
            ("b".to_string(), vec![1.0]),
        ]);
        let rules = [
            field("a", Floor::Unit, SignRule::Fixed),
            field("b", Floor::Unit, SignRule::Fixed),
        ];
        assert_eq!(
            score(&rules, &rec, &out, Precision::F64)?,
            Score::Finite(2.0)
        );
        let short = Output::from([("a".to_string(), vec![1.0])]);
        assert!(score(&rules, &rec, &short, Precision::F64).is_err());
        let long = Output::from([
            ("a".to_string(), vec![1.0, 2.0]),
            ("b".to_string(), vec![1.0]),
        ]);
        assert!(score(&rules, &rec, &long, Precision::F64).is_err());
        Ok(())
    }

    fn direction_u(y: &[&str], yh: &[f64], precision: Precision) -> Result<f64, String> {
        let rec = record(&[], &[("m", y)])?;
        let out = Output::from([("m".to_string(), yh.to_vec())]);
        finite(Rule::Direction("m").score(&rec, &out, precision)?)
    }

    fn axis_u(y: &[&str], yh: &[f64]) -> Result<f64, String> {
        let rec = record(&[], &[("q", y)])?;
        let out = Output::from([("q".to_string(), yh.to_vec())]);
        finite(Rule::Axis("q").score(&rec, &out, Precision::F64)?)
    }

    #[test]
    fn a_direction_scores_its_angle_and_its_drift() -> Result<(), String> {
        let e = ["0e0", "0e0", "1e0"];
        assert_eq!(direction_u(&e, &[0.0, 0.0, 1.0], Precision::F64)?, 0.0);
        // Rotated by 2^-40 about x: the angle is the tangent to the bit, 2^13 u.
        let t = 2f64.powi(-40);
        let s = direction_u(&e, &[0.0, t, 1.0], Precision::F64)?;
        near(s, t / U);
        // Along the reference, one ulp below 1: no angle, a drift of (1 - (1 - u)²)/2u ≈ 1.
        let d = direction_u(&e, &[0.0, 0.0, 1.0 - U], Precision::F64)?;
        near(d, 1.0 - U / 2.0);
        // Scaled by 2: the angle cannot see it, the drift reads (4 - 1)/2u.
        assert_eq!(direction_u(&e, &[0.0, 0.0, 2.0], Precision::F64)?, 1.5 / U);
        // A right angle and the antipode, total losses read as angles.
        near(
            direction_u(&e, &[1.0, 0.0, 0.0], Precision::F64)?,
            core::f64::consts::FRAC_PI_2 / U,
        );
        near(
            direction_u(&e, &[0.0, 0.0, -1.0], Precision::F64)?,
            core::f64::consts::PI / U,
        );
        // At f32, in units of 2^-24: a tangent of 2^-23 is past the cut, so the angle is atan's,
        // 2 - 9.5e-15 and not 2.
        let x = f64::from(f32::EPSILON);
        let s = direction_u(&e, &[0.0, x, 1.0], Precision::F32)?;
        near(s, x.atan() / (x / 2.0));
        assert!(s < 2.0);
        Ok(())
    }

    #[test]
    fn a_direction_scores_against_the_exact_reference() -> Result<(), String> {
        // (0.6, 0.8, 0): the doubles differ from 3/5 and 4/5 by under u/2 each, so the angle and the
        // drift are both below 1 u, and the reference is never rounded first.
        let y = ["6e-1", "8e-1", "0e0"];
        let f = direction_u(&y, &[0.6, 0.8, 0.0], Precision::F64)?;
        assert!(f > 0.0 && f < 1.0, "{f}");
        let rec = record(&[], &[("m", &y)])?;
        let nan = Output::from([("m".to_string(), vec![f64::NAN, 0.8, 0.0])]);
        let direction = Rule::Direction("m");
        assert_eq!(
            direction.score(&rec, &nan, Precision::F64)?,
            Score::NonFinite
        );
        let short = Output::from([("m".to_string(), vec![0.6, 0.8])]);
        assert!(direction.score(&rec, &short, Precision::F64).is_err());
        Ok(())
    }

    #[test]
    fn an_axis_is_a_direction_in_four_dimensions_that_forgives_the_sign() -> Result<(), String> {
        let q = ["5e-1", "-5e-1", "5e-1", "5e-1"];
        assert_eq!(axis_u(&q, &[0.5, -0.5, 0.5, 0.5])?, 0.0);
        assert_eq!(axis_u(&q, &[-0.5, 0.5, -0.5, -0.5])?, 0.0);
        // `Direction` reads the same answer as a total loss.
        let rec = record(&[], &[("m", &q[..3])])?;
        let flipped = Output::from([("m".to_string(), vec![-0.5, 0.5, -0.5])]);
        let pi = finite(Rule::Direction("m").score(&rec, &flipped, Precision::F64)?)?;
        near(pi, core::f64::consts::PI / U);
        // (1, t, 0, 0) against e₀, either sign: the angle is the tangent t to the bit, 2^13 u.
        let e = ["1e0", "0e0", "0e0", "0e0"];
        let t = 2f64.powi(-40);
        near(axis_u(&e, &[1.0, t, 0.0, 0.0])?, t / U);
        near(axis_u(&e, &[-1.0, -t, 0.0, 0.0])?, t / U);
        // The quarter turn about z, its two √½ one ulp below the nearest double each: no angle, a
        // drift of (1 - ‖q̂‖²)/2u, formed exactly.
        let h = ["7.07106781186547524400844362105e-1"];
        let qz = ["7.07106781186547524400844362105e-1", "0e0", "0e0", h[0]];
        let low = core::f64::consts::FRAC_1_SQRT_2.next_down();
        // low = m 2^-53, so (1 - 2 low²)/2u = (2^105 - m²)/2^53, in integers.
        let m = (low * 2f64.powi(53)) as u128;
        let drift = ((1u128 << 105) - m * m) as f64 / 2f64.powi(53);
        near(axis_u(&qz, &[low, 0.0, 0.0, low])?, drift);
        assert!(drift > 0.79 && drift < 0.81, "{drift}");
        // The reference is never rounded: √½ rounded to nearest scores its own rounding, under 1.
        let nearest = core::f64::consts::FRAC_1_SQRT_2;
        let f = axis_u(&qz, &[nearest, 0.0, 0.0, nearest])?;
        assert!(f > 0.0 && f < 1.0, "{f}");
        // A right angle in ℝ⁴ (a half turn apart as rotations) is a total loss, π/2.
        near(
            axis_u(&e, &[0.0, 1.0, 0.0, 0.0])?,
            core::f64::consts::FRAC_PI_2 / U,
        );
        Ok(())
    }

    /// `field_score` at `f32`, with the floor of a coefficient.
    fn f32_score(y: &str, yh: f64) -> Result<Score, String> {
        let rec = record(&[], &[("v", &[y])])?;
        let out = Output::from([("v".to_string(), vec![yh])]);
        let rule = [field("v", Floor::Tiny, SignRule::Fixed)];
        score(&rule, &rec, &out, Precision::F32)
    }

    #[test]
    fn f32_is_scored_in_units_of_two_to_the_minus_24() -> Result<(), String> {
        let bits = (unit_bits(Precision::F64), unit_bits(Precision::F32));
        assert_eq!(bits, (53, 24));
        // One binary32 ulp above 1 is 2^-23 = 2 u.
        let up = f64::from(1.0f32 + f32::EPSILON);
        assert_eq!(f32_score("1e0", up)?, Score::Finite(2.0));
        assert_eq!(f32_score("1e0", 1.0)?, Score::Finite(0.0));
        // 0.1f32 is 0.100000001490116119384765625: its own reference scores 0, and against 1e-1
        // (never rounded first) the difference 2^-26/10 is a quarter of 0.1 u.
        let tenth = "1.00000001490116119384765625e-1";
        assert_eq!(f32_score(tenth, f64::from(0.1f32))?, Score::Finite(0.0));
        assert_eq!(f32_score("1e-1", f64::from(0.1f32))?, Score::Finite(0.25));
        Ok(())
    }

    /// Every value of every field is a binary32, not the first of each.
    #[test]
    fn every_value_of_every_output_field_must_be_a_binary32_at_f32() -> Result<(), String> {
        let rec = record(&[], &[("a", &["1e0", "2e0"]), ("b", &["1e0"])])?;
        let rules = [
            field("a", Floor::Tiny, SignRule::Fixed),
            field("b", Floor::Tiny, SignRule::Fixed),
        ];
        let out = |a: [f64; 2], b: f64| {
            Output::from([("a".to_string(), a.to_vec()), ("b".to_string(), vec![b])])
        };
        let at = |o: Output| score(&rules, &rec, &o, Precision::F32);
        assert_eq!(at(out([1.0, 2.0], 1.0))?, Score::Finite(0.0));
        let second_value = out([1.0, 2.0 + 2.0 * f64::EPSILON], 1.0);
        let second_field = out([1.0, 2.0], 1.0 + f64::EPSILON);
        for (bad, field) in [(second_value, "`a`"), (second_field, "`b`")] {
            let e = at(bad).err().unwrap_or_default();
            assert!(
                e.starts_with(field) && e.contains("not exactly binary32"),
                "{e}"
            );
        }
        Ok(())
    }

    #[test]
    fn an_f32_output_is_a_binary32_and_the_floor_is_the_smallest_normal_of_binary32(
    ) -> Result<(), String> {
        let e = f32_score("1e0", 1.0 + f64::EPSILON)
            .err()
            .unwrap_or_default();
        assert!(e.contains("not exactly binary32"), "{e}");
        assert_eq!(f32_score("1e0", f64::NAN)?, Score::NonFinite);
        // The smallest binary32 subnormal against 0 is 2^-149 over 2^-126 u: 2 (a half-spacing
        // rounding reads 1); the floor 2^-1022 of binary64 would read 2^897.
        let tiny = f64::from(f32::from_bits(1));
        assert_eq!(f32_score("0e0", tiny)?, Score::Finite(2.0));
        Ok(())
    }

    #[test]
    fn the_table_finds_a_family_through_its_n_suffix() {
        let fields = |id| match rule(id) {
            Some(Rule::Forward(f)) => f.len(),
            _ => 0,
        };
        assert_eq!(
            (fields("sen3_exp_n3"), fields("sen3_exp"), fields("se2_exp")),
            (2, 2, 2)
        );
        assert!(matches!(rule("so3_from_matrix"), Some(Rule::Axis("q"))));
        assert!(rule("sen3_exp_n4").is_none() && rule("nope").is_none());
    }

    /// The score of `id`'s rule on a record whose every rule field is the one value `y`, answered
    /// by its correct rounding everywhere but `field`, which is answered `yh`.
    fn probe(
        id: &str,
        field: &str,
        y: &str,
        yh: f64,
        inputs: &[(&str, &[f64])],
    ) -> Result<Score, String> {
        let Some(Rule::Forward(rules)) = rule(id) else {
            return Err(format!("`{id}` has no forward rule"));
        };
        let exact = y.parse::<Decimal>()?.to_f64();
        let one = [y];
        let reference: Vec<(&str, &[&str])> = rules.iter().map(|r| (r.field, &one[..])).collect();
        let out: Output = rules
            .iter()
            .map(|r| {
                (
                    r.field.to_string(),
                    vec![if r.field == field { yh } else { exact }],
                )
            })
            .collect();
        score(rules, &record(inputs, &reference)?, &out, Precision::F64)
    }

    /// The floor a row of `TABLE` has, as the tests below state it and `TABLE` does not.
    #[derive(Clone, Copy)]
    enum Want {
        Tiny,
        Unit,
        /// The 2-norm of the id's scale input: the translation entries of `tau`, or the whole of
        /// `x0` for the geodesic. [`SCALE_X0`] and [`tau_of`] both make that norm 5, so one
        /// expectation covers either reading.
        Scale,
    }

    /// An `x0` of norm 5, the geodesic's scale input (`Floor::Scale { input: "x0", skip: 0 }`).
    const SCALE_X0: [f64; 3] = [3.0, 4.0, 0.0];

    /// Every scored field of every forward id: `(id, field, floor, quaternion sign alignment)`.
    fn wanted() -> Vec<(String, &'static str, Want, bool)> {
        let mut rows = Vec::new();
        let mut add = |names: &[&str], field, want, aligned| {
            for name in names {
                let ids = if name.starts_with("sen3_") {
                    (1..=3).map(|n| format!("{name}_n{n}")).collect()
                } else {
                    vec![name.to_string()]
                };
                rows.extend(ids.into_iter().map(|id| (id, field, want, aligned)));
            }
        };
        let coeffs = [
            "coeff_k",
            "coeff_a",
            "coeff_b",
            "coeff_c",
            "coeff_d",
            "coeff_e",
            "coeff_cos_half",
            "coeff_r",
            "coeff_alpha",
        ];
        add(&coeffs, "value", Want::Tiny, false);
        add(&coeffs, "d_branch", Want::Tiny, false);
        add(&["so3_exp", "sen3_exp"], "q", Want::Unit, true);
        add(&["sen3_exp"], "x", Want::Scale, false);
        add(&["so3_log"], "phi", Want::Tiny, false);
        add(&["sen3_log", "se2_log"], "tau", Want::Tiny, false);
        add(&["so3_act"], "Rp", Want::Unit, false);
        let jac = ["jr", "jl", "jr_inv", "jl_inv"];
        for group in ["so3", "sen3", "se2"] {
            let names: Vec<String> = jac.iter().map(|j| format!("{group}_{j}")).collect();
            add(
                &names.iter().map(String::as_str).collect::<Vec<_>>(),
                "J",
                Want::Unit,
                false,
            );
        }
        add(&["so3_gamma2"], "G", Want::Unit, false);
        add(&["sen3_ad", "se2_ad"], "Ad", Want::Unit, false);
        add(&["so2_exp", "se2_exp"], "z", Want::Unit, false);
        add(&["so2_log"], "theta", Want::Tiny, false);
        add(&["se2_exp"], "t", Want::Scale, false);
        add(&["so3_geodesic", "se3_geodesic"], "q", Want::Unit, true);
        add(&["se3_geodesic"], "x", Want::Scale, false);
        let retracts = [
            "se3_screw_retract",
            "se3_decoupled_retract",
            "se3_world_retract",
        ];
        add(&retracts, "q", Want::Unit, true);
        add(&retracts, "x", Want::Scale, false);
        let locals = ["se3_screw_local", "se3_decoupled_local", "se3_world_local"];
        add(&locals, "phi", Want::Unit, false);
        add(&locals, "rho", Want::Scale, false);
        add(&["s2_local"], "delta", Want::Unit, false);
        let sim3_jac = ["sim3_jr", "sim3_jl", "sim3_jr_inv", "sim3_jl_inv"];
        add(&sim3_jac, "J", Want::Unit, false);
        add(&["sim3_ad"], "Ad", Want::Unit, false);
        add(&["sim3_exp"], "q", Want::Unit, true);
        add(&["sim3_exp"], "x", Want::Scale, false);
        add(&["sim3_exp"], "sigma", Want::Unit, false);
        add(&["sim3_log"], "tau", Want::Tiny, false);
        add(&["sim3_act"], "Xp", Want::Unit, false);
        add(&["so3_inv_act"], "Rinv_p", Want::Unit, false);
        add(&["se3_inv_act"], "Xinv_p", Want::Unit, false);
        for key in ["Jr", "Jl", "Jp"] {
            add(&["so3_inv_act", "se3_inv_act"], key, Want::Unit, false);
        }
        add(&["chol_solve_n3", "chol_solve_n6"], "x", Want::Tiny, false);
        add(&["quat_renormalize"], "q", Want::Tiny, false);
        for name in [
            "real_sqrt",
            "real_cbrt",
            "real_acos",
            "real_exp",
            "real_expm1",
            "real_round_from_f64",
        ] {
            add(&[name], "value", Want::Tiny, false);
            add(&[name], "d", Want::Tiny, false);
        }
        for f in ["sin", "cos", "d_sin", "d_cos"] {
            add(&["real_sin_cos"], f, Want::Tiny, false);
        }
        for f in ["value", "d_y", "d_x"] {
            add(&["real_atan2"], f, Want::Tiny, false);
        }
        for f in ["value", "d_n", "d_d"] {
            add(&["real_div"], f, Want::Tiny, false);
        }
        for order in ["value", "vel", "acc"] {
            let (so3, rn) = (
                format!("so3_spline_{order}_jac"),
                format!("rn_spline_{order}_jac"),
            );
            add(&[so3.as_str()], "jac", Want::Unit, false);
            add(&[rn.as_str()], "k", Want::Unit, false);
        }
        add(
            &["so3_spline_value", "se3_spline_value"],
            "q",
            Want::Unit,
            true,
        );
        add(&["se3_spline_value"], "x", Want::Unit, false);
        add(&["so3_spline_vel"], "omega", Want::Unit, false);
        add(&["so3_spline_acc"], "alpha", Want::Unit, false);
        add(&["so3_spline_jerk"], "jerk", Want::Unit, false);
        add(
            &["se3_spline_vel", "se3_spline_acc", "se3_spline_jerk"],
            "twist",
            Want::Unit,
            false,
        );
        add(&["rn_spline_value"], "p", Want::Unit, false);
        add(&["rn_spline_vel"], "v", Want::Unit, false);
        add(&["rn_spline_acc"], "a", Want::Unit, false);
        add(&["rn_spline_jerk"], "j", Want::Unit, false);
        rows
    }

    /// An input tangent whose translation entries have norm 5, the whole vector 13, and the
    /// entries after the first translation entry 4: a floor over the wrong slice reads otherwise.
    fn tau_of(id: &str) -> Vec<f64> {
        if id.starts_with("se2_") {
            return vec![12.0, 3.0, 4.0];
        }
        let n = id.chars().last().and_then(|c| c.to_digit(10)).unwrap_or(1) as usize;
        let mut tau = vec![0.0, 0.0, 12.0, 3.0, 4.0, 0.0];
        tau.resize(3 + 3 * n, 0.0);
        tau
    }

    #[test]
    fn the_table_scores_exactly_the_fields_this_test_lists() {
        let wanted = wanted();
        for (id, ..) in &wanted {
            let mut want: Vec<&str> = wanted.iter().filter(|w| w.0 == *id).map(|w| w.1).collect();
            let mut got: Vec<&str> = match rule(id) {
                Some(Rule::Forward(rules)) => rules.iter().map(|r| r.field).collect(),
                _ => Vec::new(),
            };
            want.sort_unstable();
            got.sort_unstable();
            assert_eq!(got, want, "{id}");
        }
        for (family, r) in TABLE {
            let listed = |w: &(String, &str, Want, bool)| {
                w.0 == *family || ["1", "3"].iter().any(|n| w.0 == format!("{family}_n{n}"))
            };
            let own_test = matches!(
                r,
                Rule::Eigen
                    | Rule::EigenRelative
                    | Rule::Svd
                    | Rule::Polar
                    | Rule::Chordal
                    | Rule::Frame
                    | Rule::FrameJac
                    | Rule::Rq
                    | Rule::Roots
                    | Rule::Masked { .. }
                    | Rule::Adjugate
                    | Rule::Direction(_)
                    | Rule::Axis(_)
                    | Rule::Rounded(_)
            );
            assert!(own_test || wanted.iter().any(listed), "{family}");
        }
    }

    #[test]
    fn each_row_has_the_floor_this_test_lists() -> Result<(), String> {
        // A total loss of a 1e-20 reference: 1/u under the smallest normal, 1e-20/u under a
        // floor of 1, 1e-20/(5 u) under the translation scale.
        let unit = 1e-20 * (1u64 << 53) as f64;
        for (id, field, want, _) in wanted() {
            let tau = tau_of(&id);
            let inputs: [(&str, &[f64]); 2] = [("tau", &tau), ("x0", &SCALE_X0)];
            let f = finite(probe(&id, field, "1e-20", 0.0, &inputs)?)?;
            match want {
                Want::Tiny => assert_eq!(f, 9_007_199_254_740_992.0, "{id} {field}"),
                Want::Unit => near(f, unit),
                Want::Scale => near(f, unit / 5.0),
            }
        }
        Ok(())
    }

    #[test]
    fn only_quaternions_align_and_so3_log_at_w_plus_zero() -> Result<(), String> {
        // A field answered with its own negative: 0 when aligned, else 2/u over the floor.
        let two_over_u = 2.0 * (1u64 << 53) as f64;
        for (id, field, want, aligned) in wanted() {
            let tau = tau_of(&id);
            let inputs: [(&str, &[f64]); 3] = [
                ("tau", &tau),
                ("q", &[0.5, 0.5, 0.5, 0.5]),
                ("x0", &SCALE_X0),
            ];
            let f = finite(probe(&id, field, "1e0", -1.0, &inputs)?)?;
            match (aligned, want) {
                (true, _) => assert_eq!(f, 0.0, "{id} {field}"),
                (false, Want::Scale) => near(f, two_over_u / 5.0),
                (false, _) => assert_eq!(f, two_over_u, "{id} {field}"),
            }
        }
        let at = |id, field, w: f64| {
            finite(probe(
                id,
                field,
                "1e0",
                -1.0,
                &[("q", &[w, 1.0, 0.0, 0.0])],
            )?)
        };
        assert_eq!(at("so3_log", "phi", 0.0)?, 0.0);
        assert_eq!(at("so3_log", "phi", -0.0)?, two_over_u);
        assert_eq!(at("so3_log", "phi", 0.5)?, two_over_u);
        assert_eq!(at("sen3_log_n1", "tau", 0.0)?, two_over_u);
        Ok(())
    }

    #[test]
    fn a_quaternion_aligns_as_a_whole_not_per_component() -> Result<(), String> {
        let Some(Rule::Forward(rules)) = rule("so3_exp") else {
            return Err("so3_exp has no forward rule".into());
        };
        let rec = record(&[], &[("q", &["5e-1", "5e-1", "5e-1", "5e-1"])])?;
        let f = |q: [f64; 4]| {
            let out = Output::from([("q".to_string(), q.to_vec())]);
            score(rules, &rec, &out, Precision::F64)
        };
        assert_eq!(f([-0.5; 4])?, Score::Finite(0.0));
        // One component flipped: 1/u either way, the whole-vector minimum is not per-component.
        assert_eq!(
            f([-0.5, 0.5, 0.5, 0.5])?,
            Score::Finite(9_007_199_254_740_992.0)
        );
        Ok(())
    }

    #[test]
    fn an_error_past_binary64_is_non_finite_not_infinite() -> Result<(), String> {
        // 1 against a zero reference under the smallest normal: 2^1075 in u.
        assert_eq!(probe("so3_log", "phi", "0e0", 1.0, &[])?, Score::NonFinite);
        // A zero reference under a zero translation scale.
        let tau: &[(&str, &[f64])] = &[("tau", &[0.0, 0.0, 0.0])];
        assert_eq!(probe("se2_exp", "t", "0e0", 1e-300, tau)?, Score::NonFinite);
        assert_eq!(probe("se2_exp", "t", "0e0", 0.0, tau)?, Score::Finite(0.0));
        Ok(())
    }

    /// `rule`'s score of `out` against a record of `reference`.
    fn rule_score(
        r: &Rule,
        reference: &[(&str, &[&str])],
        out: &[(&str, &[f64])],
    ) -> Result<Score, String> {
        let out: Output = out
            .iter()
            .map(|(k, v)| (k.to_string(), v.to_vec()))
            .collect();
        r.score(&record(&[], reference)?, &out, Precision::F64)
    }

    const LAMBDA: [&str; 3] = ["1e0", "2e0", "4e0"];
    const IDENTITY: [&str; 9] = [
        "1e0", "0e0", "0e0", "0e0", "1e0", "0e0", "0e0", "0e0", "1e0",
    ];
    const EYE: [f64; 9] = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];

    fn eig(lambda: [&str; 3], v: [f64; 9]) -> Result<Score, String> {
        let l: Vec<f64> = lambda
            .iter()
            .map(|s| s.parse::<Decimal>().map(|d| d.to_f64()))
            .collect::<Result<_, _>>()?;
        rule_score(
            &Rule::Eigen,
            &[("lambda", &lambda), ("V", &IDENTITY)],
            &[("lambda", &l), ("V", &v)],
        )
    }

    #[test]
    fn an_eigenvector_scores_its_angle_times_its_gap_and_each_column_aligns_alone(
    ) -> Result<(), String> {
        assert_eq!(eig(LAMBDA, EYE)?, Score::Finite(0.0));
        let mut flipped = EYE;
        flipped[4] = -1.0;
        assert_eq!(eig(LAMBDA, flipped)?, Score::Finite(0.0));
        // Column 0 tilted by e = 2^-40 into axis 1: ‖v̂ − v‖ = e (to first order the length change
        // is e²/2, below the score's resolution here), gap₀ = 1, ‖λ‖ = √21.
        let e = 2f64.powi(-40);
        let mut tilted = EYE;
        tilted[1] = e;
        let want = e / (21f64.sqrt() * U);
        let Score::Finite(f) = eig(LAMBDA, tilted)? else {
            return Err("non-finite".into());
        };
        near(f, want);
        // The same tilt between two equal eigenvalues weighs nothing: their vectors are not unique.
        let Score::Finite(f) = eig(["1e0", "1e0", "4e0"], tilted)? else {
            return Err("non-finite".into());
        };
        assert_eq!(f, 0.0);
        Ok(())
    }

    /// `Rule::Eigen` at `n = 4`, positive definite: `λ = (2^-40, 2^-20, 1, 2)`, `V = I`, with the
    /// reference's `kappa` `k`.
    fn eig4(k: &str, lh: [f64; 4], v: [f64; 16]) -> Result<Score, String> {
        let lambda = [
            "9.094947017729282379150390625e-13",
            "9.5367431640625e-7",
            "1e0",
            "2e0",
        ];
        let eye: Vec<&str> = (0..16)
            .map(|i| if i % 5 == 0 { "1e0" } else { "0e0" })
            .collect();
        rule_score(
            &Rule::EigenRelative,
            &[("lambda", &lambda), ("V", &eye), ("kappa", &[k])],
            &[("lambda", &lh), ("V", &v)],
        )
    }

    /// The relative reading (`0111`): an error of `2u` on the smallest of a graded spectrum is
    /// under `1 u` to the absolute reading and `2^40 / κ` to the relative one; `κ = 0` (not positive
    /// definite) or `κ u` past `2^-10` turns the reading off; a vector's reading is capped at a
    /// relative gap of 1.
    #[test]
    fn the_relative_reading_sees_what_the_absolute_one_cannot() -> Result<(), String> {
        let eye: [f64; 16] = core::array::from_fn(|i| f64::from(u8::from(i % 5 == 0)));
        let exact = [2f64.powi(-40), 2f64.powi(-20), 1.0, 2.0];
        assert_eq!(eig4("2e0", exact, eye)?, Score::Finite(0.0));
        let mut off = exact;
        off[0] += 2.0 * U;
        let Score::Finite(f) = eig4("2e0", off, eye)? else {
            return Err("non-finite".into());
        };
        near(f, 2f64.powi(40));
        let Score::Finite(g) = eig4("0e0", off, eye)? else {
            return Err("non-finite".into());
        };
        assert!(g < 1.0, "{g}");
        let Score::Finite(g) = eig4("1e14", off, eye)? else {
            return Err("non-finite".into());
        };
        assert!(g < 1.0, "{g}");
        // Column 3 tilted by `e` into axis 2: relgap₃ = 1/sqrt(2) caps nothing, so the reading is
        // `e / (sqrt(2) κ u)`; the absolute one is `e · 1 / (|λ| u)`, the smaller.
        let e = 2f64.powi(-40);
        let mut tilted = eye;
        tilted[14] = e;
        let Score::Finite(f) = eig4("1e0", exact, tilted)? else {
            return Err("non-finite".into());
        };
        near(f, e / (2f64.sqrt() * U));
        // Column 0 tilted: relgap₀ = 1e3 is capped at 1, so `e / (κ u)`.
        let mut tilted = eye;
        tilted[1] = e;
        let Score::Finite(f) = eig4("1e0", exact, tilted)? else {
            return Err("non-finite".into());
        };
        near(f, e / U);
        Ok(())
    }

    /// `Rule::Svd`'s score of `(uh, sh, vh)` for the input `a` against the reference
    /// `(u, sigma, v)`.
    fn svd_u(
        a: [f64; 9],
        (u, sigma, v): ([&str; 9], [&str; 3], [&str; 9]),
        (uh, sh, vh): ([f64; 9], [f64; 3], [f64; 9]),
    ) -> Result<Score, String> {
        let rec = record(&[("A", &a)], &[("U", &u), ("sigma", &sigma), ("V", &v)])?;
        let out = Output::from([
            ("U".to_string(), uh.to_vec()),
            ("sigma".to_string(), sh.to_vec()),
            ("V".to_string(), vh.to_vec()),
        ]);
        Rule::Svd.score(&rec, &out, Precision::F64)
    }

    /// `diag(d)`, column-major.
    fn diag(d: [f64; 3]) -> [f64; 9] {
        [d[0], 0.0, 0.0, 0.0, d[1], 0.0, 0.0, 0.0, d[2]]
    }

    /// The quarter turn about `z`, column-major: `e₀ ↦ e₁`, `e₁ ↦ −e₀`.
    const QUARTER: [f64; 9] = [0.0, 1.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 1.0];
    const SIGMA: [&str; 3] = ["4e0", "2e0", "1e0"];

    #[test]
    fn a_singular_pair_scores_its_angle_times_its_gap_with_one_sign_per_column(
    ) -> Result<(), String> {
        let (a, s) = (diag([4.0, 2.0, 1.0]), [4.0, 2.0, 1.0]);
        let exact = (IDENTITY, SIGMA, IDENTITY);
        assert_eq!(svd_u(a, exact, (EYE, s, EYE))?, Score::Finite(0.0));
        // Both factors' columns 0 and 1 negated: `ÛΣ̂V̂ᵀ` and both determinants unchanged.
        let both = diag([-1.0, -1.0, 1.0]);
        assert_eq!(svd_u(a, exact, (both, s, both))?, Score::Finite(0.0));
        // `Û`'s alone: the sign is one per pair, so column 0 is 2 off whichever is taken, reading
        // 2 · 2/√21; the backward error, ‖diag(8, 4, 0)‖/‖A‖ = √(80/21), reads more.
        let Score::Finite(f) = svd_u(a, exact, (both, s, EYE))? else {
            return Err("non-finite".into());
        };
        near(f, (80.0f64 / 21.0).sqrt() / U);
        // The reference's column 0 tilted by e = 1e-12 into axis 1, against an exact answer:
        // ‖ûᵢ − uᵢ‖ = e, gap₀ = min(4 − 2, 4 − 1) = 2, ‖σ‖ = √21. One factor tilted or both, the
        // pair reads the larger.
        let mut tilted = IDENTITY;
        tilted[1] = "1e-12";
        let want = 1e-12 * 2.0 / (21f64.sqrt() * U);
        for reference in [
            (tilted, SIGMA, IDENTITY),
            (IDENTITY, SIGMA, tilted),
            (tilted, SIGMA, tilted),
        ] {
            let Score::Finite(f) = svd_u(a, reference, (EYE, s, EYE))? else {
                return Err("non-finite".into());
            };
            near(f, want);
        }
        // The same tilt between two equal singular values weighs nothing.
        let tie = ["2e0", "2e0", "1e0"];
        let a = diag([2.0, 2.0, 1.0]);
        let reference = (tilted, tie, tilted);
        let at_tie = svd_u(a, reference, (EYE, [2.0, 2.0, 1.0], EYE))?;
        assert_eq!(at_tie, Score::Finite(0.0));
        Ok(())
    }

    #[test]
    fn the_backward_error_reads_a_pair_the_vectors_cannot_at_a_tie() -> Result<(), String> {
        let (a, s) = (diag([2.0, 2.0, 1.0]), [2.0, 2.0, 1.0]);
        let reference = (IDENTITY, ["2e0", "2e0", "1e0"], IDENTITY);
        // `Û = V̂ = R` is another factorisation of `A`: 0.
        let turned = svd_u(a, reference, (QUARTER, s, QUARTER))?;
        assert_eq!(turned, Score::Finite(0.0));
        // `Û = I`, `V̂ = R`: every column is a valid singular vector on its own (weight 0 at the
        // tie), but `ÛΣ̂V̂ᵀ` is not `A`: ‖A − ÛΣ̂V̂ᵀ‖²_F = 16 against ‖A‖²_F = 9.
        let Score::Finite(f) = svd_u(a, reference, (EYE, s, QUARTER))? else {
            return Err("non-finite".into());
        };
        near(f, 4.0 / (3.0 * U));
        // σ̂₀ one ulp up: forward and backward both 2^-50 / (√21 u); `Û`'s column 0 one ulp long
        // instead: ‖ÛᵀÛ − I‖_F = 2ε + ε², ε = 2^-52, reads 4 and dominates the backward 8/√21.
        let (a, s) = (diag([4.0, 2.0, 1.0]), [4.0, 2.0, 1.0]);
        let exact = (IDENTITY, SIGMA, IDENTITY);
        let up = [4.0 + 4.0 * f64::EPSILON, 2.0, 1.0];
        let Score::Finite(f) = svd_u(a, exact, (EYE, up, EYE))? else {
            return Err("non-finite".into());
        };
        near(f, 8.0 / 21f64.sqrt());
        let mut long = EYE;
        long[0] = 1.0 + f64::EPSILON;
        let Score::Finite(f) = svd_u(a, exact, (long, s, EYE))? else {
            return Err("non-finite".into());
        };
        near(f, 4.0 + 2.0 * f64::EPSILON);
        Ok(())
    }

    #[test]
    fn a_dropped_sign_reads_twice_the_smallest_singular_value() -> Result<(), String> {
        // `A = diag(4, 2, -1)` answered `σ̂ = (4, 2, 1)`, `Û = V̂ = I`: σ's forward error and the
        // backward error both read `‖diag(0, 0, 2)‖ / √21`.
        let a = diag([4.0, 2.0, -1.0]);
        let reference = (IDENTITY, ["4e0", "2e0", "-1e0"], IDENTITY);
        assert_eq!(
            svd_u(a, reference, (EYE, [4.0, 2.0, -1.0], EYE))?,
            Score::Finite(0.0)
        );
        let Score::Finite(f) = svd_u(a, reference, (EYE, [4.0, 2.0, 1.0], EYE))? else {
            return Err("non-finite".into());
        };
        near(f, 2.0 / (21f64.sqrt() * U));
        Ok(())
    }

    #[test]
    fn an_ordering_or_a_determinant_out_of_the_contract_reads_one_over_u() -> Result<(), String> {
        // Each answer is its own reference and an exact factorisation: only the contract fails.
        let dec = |d: [f64; 9]| {
            d.map(|x| {
                if x == 0.0 {
                    "0e0"
                } else if x < 0.0 {
                    "-1e0"
                } else {
                    "1e0"
                }
            })
        };
        let mut cases = Vec::new();
        // σ̂₁ < σ̂₂, and σ̂₂ < |σ̂₃|.
        cases.push((EYE, [2.0, 4.0, 1.0], EYE, ["2e0", "4e0", "1e0"]));
        cases.push((EYE, [4.0, 1.0, -2.0], EYE, ["4e0", "1e0", "-2e0"]));
        // A reflection on both sides: `ÛΣ̂V̂ᵀ = A`, both determinants −1.
        let r = diag([1.0, 1.0, -1.0]);
        cases.push((r, [4.0, 2.0, 1.0], r, SIGMA));
        for (uh, sh, vh, sigma) in cases {
            let a: Vec<f64> = (0..9)
                .map(|e| {
                    let (r, c) = (e % 3, e / 3);
                    (0..3).map(|k| uh[3 * k + r] * sh[k] * vh[3 * k + c]).sum()
                })
                .collect();
            let a: [f64; 9] = a.try_into().map_err(|_| "nine")?;
            let score = svd_u(a, (dec(uh), sigma, dec(vh)), (uh, sh, vh))?;
            assert_eq!(score, Score::Finite(1.0 / U), "{sh:?}");
        }
        // A NaN anywhere is not scored.
        let (a, s) = (diag([4.0, 2.0, 1.0]), [4.0, 2.0, f64::NAN]);
        let nan = svd_u(a, (IDENTITY, SIGMA, IDENTITY), (EYE, s, EYE))?;
        assert_eq!(nan, Score::NonFinite);
        Ok(())
    }

    /// `Rule::Polar`'s score of `rh` for the input `m` against the reference `r`.
    fn polar_u(m: [f64; 9], r: [&str; 9], rh: [f64; 9]) -> Result<Score, String> {
        let rec = record(&[("M", &m)], &[("R", &r)])?;
        let out = Output::from([("R".to_string(), rh.to_vec())]);
        Rule::Polar.score(&rec, &out, Precision::F64)
    }

    #[test]
    fn the_weight_is_the_sum_of_the_two_smallest_eigenvalues_of_r_t_m() -> Result<(), String> {
        let decimals = |x: [f64; 9]| -> Result<Vec<Decimal>, String> {
            x.iter().map(|x| format!("{x:e}").parse()).collect()
        };
        // diag(4, 2, 1): σ₂ + σ₃ = 3. diag(4, 2, −1) has `d = −1`, `R = I`: σ₂ − σ₃ = 1.
        assert_eq!(polar_weight(&decimals(EYE)?, &diag([4.0, 2.0, 1.0])), 3.0);
        assert_eq!(polar_weight(&decimals(EYE)?, &diag([4.0, 2.0, -1.0])), 1.0);
        // `M = R S`, `R` the quarter turn, `S` symmetric with the eigenvalues (3, 1, 1/2): 3/2.
        let s = [2.0, 1.0, 0.0, 1.0, 2.0, 0.0, 0.0, 0.0, 0.5];
        let m: Vec<f64> = (0..9)
            .map(|e| {
                let (row, col) = (e % 3, e / 3);
                (0..3).map(|k| QUARTER[3 * k + row] * s[3 * col + k]).sum()
            })
            .collect();
        let m: [f64; 9] = m.try_into().map_err(|_| "nine")?;
        assert_eq!(polar_weight(&decimals(QUARTER)?, &m), 1.5);
        // The matrix of ones has the eigenvalues (3, 0, 0) and `R = I` among its nearest: exactly
        // zero, the weight of a non-unique nearest rotation.
        assert_eq!(polar_weight(&decimals(EYE)?, &[1.0; 9]), 0.0);
        Ok(())
    }

    #[test]
    fn a_rotation_scores_its_distance_weighted_by_the_conditioning() -> Result<(), String> {
        let m = diag([4.0, 2.0, 1.0]);
        assert_eq!(polar_u(m, IDENTITY, EYE)?, Score::Finite(0.0));
        // `Rz(e) I`, e = 1e-12: `cos e` rounds to 1, so ‖R̂ − I‖_F = √2 sin e exactly in the
        // answer's entries; w = 2 + 1, ‖M‖_F = √21. The orthogonality, sin² e √2 / u, is 1e-8.
        let s = 1e-12f64.sin();
        let turned = [1.0, s, 0.0, -s, 1.0, 0.0, 0.0, 0.0, 1.0];
        let Score::Finite(f) = polar_u(m, IDENTITY, turned)? else {
            return Err("non-finite".into());
        };
        near(f, s * 2f64.sqrt() * 3.0 / (2.0 * 21f64.sqrt() * U));
        // One column one ulp long: ‖R̂ᵀR̂ − I‖_F = 2ε + ε², ε = 2^-52, over the forward ε · 3/(2√21).
        let mut long = EYE;
        long[0] = 1.0 + f64::EPSILON;
        let Score::Finite(f) = polar_u(m, IDENTITY, long)? else {
            return Err("non-finite".into());
        };
        near(f, 4.0 + 2.0 * f64::EPSILON);
        Ok(())
    }

    #[test]
    fn a_non_unique_reference_weighs_the_distance_zero_and_scores_the_rest() -> Result<(), String> {
        // diag(2, 1, −1): `d = −1`, σ₂ − σ₃ = 0, and every rotation about e₀ is as near as `I`.
        let m = diag([2.0, 1.0, -1.0]);
        let about_e0 = [1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, -1.0, 0.0];
        assert_eq!(polar_u(m, IDENTITY, about_e0)?, Score::Finite(0.0));
        let mut long = about_e0;
        long[0] = 1.0 + f64::EPSILON;
        let Score::Finite(f) = polar_u(m, IDENTITY, long)? else {
            return Err("non-finite".into());
        };
        near(f, 4.0 + 2.0 * f64::EPSILON);
        // The zero matrix: every rotation is nearest.
        assert_eq!(polar_u([0.0; 9], IDENTITY, QUARTER)?, Score::Finite(0.0));
        Ok(())
    }

    #[test]
    fn a_reflection_reads_one_over_u_and_a_nan_is_not_scored() -> Result<(), String> {
        // diag(1, 1, −1) is its own nearest orthogonal matrix and a nearest rotation's distance
        // from `I` weighs 0 (σ₂ − σ₃ = 0): only `det R̂ = −1` reads.
        let m = diag([1.0, 1.0, -1.0]);
        assert_eq!(polar_u(m, IDENTITY, m)?, Score::Finite(1.0 / U));
        // Against a unique reference the determinant still dominates the distance, 3/√21 of 1/u.
        let m = diag([4.0, 2.0, 1.0]);
        let flipped = diag([1.0, 1.0, -1.0]);
        assert_eq!(polar_u(m, IDENTITY, flipped)?, Score::Finite(1.0 / U));
        let mut nan = EYE;
        nan[4] = f64::NAN;
        assert_eq!(polar_u(m, IDENTITY, nan)?, Score::NonFinite);
        Ok(())
    }

    /// `Rule::Chordal`'s score of `qh` (and `lh`, when given) against the reference `(q, λ)`.
    fn chordal_u(
        q: [&str; 4],
        l: [&str; 3],
        qh: [f64; 4],
        lh: Option<[f64; 3]>,
    ) -> Result<Score, String> {
        let rec = record(&[], &[("q", &q), ("lambda", &l)])?;
        let mut out = Output::from([("q".to_string(), qh.to_vec())]);
        if let Some(lh) = lh {
            out.insert("lambda".to_string(), lh.to_vec());
        }
        Rule::Chordal.score(&rec, &out, Precision::F64)
    }

    const ONE_Q: [&str; 4] = ["1e0", "0", "0", "0"];
    const HALVES: [&str; 3] = ["5e-1", "5e-1", "1e0"];

    #[test]
    fn a_mean_scores_its_rotation_weighted_by_lambda_and_lambda_forward() -> Result<(), String> {
        let exact = Some([0.5, 0.5, 1.0]);
        assert_eq!(
            chordal_u(ONE_Q, HALVES, [1.0, 0.0, 0.0, 0.0], exact)?,
            Score::Finite(0.0)
        );
        // `q̂ = (1, 0, 0, t)`: `R_h(q̂) − I` has `±2t` off the diagonal and `−t², −t², t²` on it,
        // weighted by `(λ₁ + λ₂)/(2‖λ‖₂) = 1/√6`; its orthogonality `√3(2t² + t⁴)` is far below.
        let t = 2f64.powi(-30);
        let Score::Finite(f) = chordal_u(ONE_Q, HALVES, [1.0, 0.0, 0.0, t], exact)? else {
            return Err("non-finite".into());
        };
        let want = ((8.0 * t * t + 3.0 * t.powi(4)) / 6.0).sqrt() / U;
        assert!((f - want).abs() <= 1e-12 * want, "{f} vs {want}");
        // The sign of `q̂` is not read; `λ` is, on a floor of 1, and only where it is returned.
        let neg = [-1.0, 0.0, 0.0, 0.0];
        assert_eq!(chordal_u(ONE_Q, HALVES, neg, exact)?, Score::Finite(0.0));
        let off = Some([0.5 + f64::EPSILON, 0.5, 1.0]);
        let Score::Finite(f) = chordal_u(ONE_Q, HALVES, neg, off)? else {
            return Err("non-finite".into());
        };
        near(f, f64::EPSILON / (1.5f64.sqrt() * U));
        assert_eq!(chordal_u(ONE_Q, HALVES, neg, None)?, Score::Finite(0.0));
        Ok(())
    }

    #[test]
    fn a_mean_that_is_not_unique_weighs_its_rotation_zero() -> Result<(), String> {
        // Three half turns: `λ = (−1, 1, 1)/3`, no reference rotation. Any unit quaternion reads
        // 0, a long one its orthogonality, `0` more than `1/u`, and `λ` without `d` 2/3 of `1/u`.
        let (zero, third) = (
            ["0"; 4],
            [
                "-3.33333333333333333333333333333e-1",
                "3.33333333333333333333333333333e-1",
                "3.33333333333333333333333333333e-1",
            ],
        );
        let l = [-1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0];
        assert_eq!(
            chordal_u(zero, third, [0.0, 1.0, 0.0, 0.0], None)?,
            Score::Finite(0.0)
        );
        let Score::Finite(f) = chordal_u(zero, third, [0.0, 1.0 + f64::EPSILON, 0.0, 0.0], None)?
        else {
            return Err("non-finite".into());
        };
        // `‖q̂‖² = 1 + η`, `η = 2ε + ε²`: `R̂ᵀR̂ = (1 + η)² I`.
        let eta = 2.0 * f64::EPSILON + f64::EPSILON * f64::EPSILON;
        near(f, 3f64.sqrt() * (2.0 * eta + eta * eta) / U);
        // `q̂ = 0`: `R̂ = 0`, whose orthogonality `√3/u` passes its determinant's `1/u`.
        let Score::Finite(f) = chordal_u(zero, third, [0.0; 4], Some(l))? else {
            return Err("non-finite".into());
        };
        near(f, 3f64.sqrt() / U);
        let Score::Finite(f) = chordal_u(
            zero,
            third,
            [1.0, 0.0, 0.0, 0.0],
            Some([1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0]),
        )?
        else {
            return Err("non-finite".into());
        };
        assert!(f > 0.66 / U && f < 0.67 / U, "{f}");
        let nan = chordal_u(zero, third, [f64::NAN, 1.0, 0.0, 0.0], None)?;
        assert_eq!(nan, Score::NonFinite);
        let nan = chordal_u(
            zero,
            third,
            [0.0, 1.0, 0.0, 0.0],
            Some([f64::NAN, 0.0, 0.0]),
        )?;
        assert_eq!(nan, Score::NonFinite);
        Ok(())
    }

    /// `Rule::Frame`'s score of `out` for the inputs `(x, z)` against `(q, sin, valid)`.
    fn frame_u(
        x: [f64; 3],
        z: [f64; 3],
        reference: ([&str; 4], &str, &str),
        out: &[(&str, &[f64])],
    ) -> Result<Score, String> {
        let (q, s, v) = reference;
        let rec = record(
            &[("x", &x), ("z", &z)],
            &[("q", &q), ("sin", &[s]), ("valid", &[v])],
        )?;
        let out: Output = out
            .iter()
            .map(|(k, v)| ((*k).to_string(), v.to_vec()))
            .collect();
        Rule::Frame.score(&rec, &out, Precision::F64)
    }

    const E1: [f64; 3] = [1.0, 0.0, 0.0];
    const E3: [f64; 3] = [0.0, 0.0, 2.0];
    const FRAME_ID: ([&str; 4], &str, &str) = (["1e0", "0", "0", "0"], "1e0", "1e0");

    #[test]
    fn a_frame_scores_its_rotation_its_axis_its_sine_and_its_mask() -> Result<(), String> {
        let id: [f64; 4] = [1.0, 0.0, 0.0, 0.0];
        let all = |q: &[f64]| -> Vec<(&str, Vec<f64>)> {
            vec![("q", q.to_vec()), ("sin", vec![1.0]), ("valid", vec![1.0])]
        };
        let score = |x, z, r, o: Vec<(&str, Vec<f64>)>| {
            let o: Vec<(&str, &[f64])> = o.iter().map(|(k, v)| (*k, v.as_slice())).collect();
            frame_u(x, z, r, &o)
        };
        assert_eq!(score(E1, E3, FRAME_ID, all(&id))?, Score::Finite(0.0));
        // `q̂ = (1, 0, 0, t)`: the rotation and the axis both off by `2 atan t`; the norm by `t²`.
        let t = 2f64.powi(-30);
        let Score::Finite(f) = score(E1, E3, FRAME_ID, all(&[1.0, 0.0, 0.0, t]))? else {
            return Err("non-finite".into());
        };
        assert!((f - 2.0 * t / U).abs() <= 1e-6 * f, "{f}");
        // The sine on a floor of 1; no sine and no mask: `q̂` alone, as nalgebra answers.
        let off = vec![
            ("q", id.to_vec()),
            ("sin", vec![1.0 - f64::EPSILON]),
            ("valid", vec![1.0]),
        ];
        assert_eq!(score(E1, E3, FRAME_ID, off)?, Score::Finite(2.0));
        assert_eq!(
            score(E1, E3, FRAME_ID, vec![("q", id.to_vec())])?,
            Score::Finite(0.0)
        );
        // A long quaternion reads its norm: `‖q̂‖² − 1 = 2ε + ε²`.
        let Score::Finite(f) = score(E1, E3, FRAME_ID, all(&[1.0 + f64::EPSILON, 0.0, 0.0, 0.0]))?
        else {
            return Err("non-finite".into());
        };
        near(f, (2.0 * f64::EPSILON + f64::EPSILON * f64::EPSILON) / U);
        Ok(())
    }

    #[test]
    fn a_mask_reads_one_over_u_where_it_contradicts_an_exact_degeneracy_or_a_clear_sine(
    ) -> Result<(), String> {
        let id: Vec<f64> = vec![1.0, 0.0, 0.0, 0.0];
        let at = |r: ([&str; 4], &str, &str), valid: f64, sin: f64| {
            frame_u(
                E1,
                E1,
                r,
                &[("q", &id), ("sin", &[sin]), ("valid", &[valid])],
            )
        };
        let none = (["0"; 4], "0", "0");
        // Degenerate: the mask clear reads 0 (`q` weighs 0, its axis is `x`); set, `1/u`.
        assert_eq!(at(none, 0.0, 0.0)?, Score::Finite(0.0));
        assert_eq!(at(none, 1.0, 0.0)?, Score::Finite(1.0 / U));
        // A frame at `sin ψ = 3u` may clear the mask; at `5u` it may not.
        let small = (
            ["1e0", "0", "0", "0"],
            "3.33066907387546962127232551574e-16",
            "1e0",
        );
        assert!(matches!(at(small, 0.0, 0.0)?, Score::Finite(f) if f < 4.0));
        let five = (
            ["1e0", "0", "0", "0"],
            "5.55111512312578270211815834045e-16",
            "1e0",
        );
        assert_eq!(at(five, 0.0, 0.0)?, Score::Finite(1.0 / U));
        Ok(())
    }

    #[test]
    fn a_non_finite_input_expects_a_non_finite_answer_and_a_clear_mask() -> Result<(), String> {
        let nan4 = [f64::NAN; 4];
        let x = [f64::INFINITY, 0.0, 0.0];
        let none = (["0"; 4], "0", "0");
        let ok = frame_u(
            x,
            E3,
            none,
            &[("q", &nan4), ("sin", &[f64::NAN]), ("valid", &[0.0])],
        )?;
        assert_eq!(ok, Score::Finite(0.0));
        let finite = frame_u(x, E3, none, &[("q", &[1.0, 0.0, 0.0, 0.0])])?;
        assert_eq!(finite, Score::Finite(1.0 / U));
        let set = frame_u(x, E3, none, &[("q", &nan4), ("valid", &[1.0])])?;
        assert_eq!(set, Score::Finite(1.0 / U));
        Ok(())
    }

    #[test]
    fn a_jacobian_block_is_weighted_by_sin_squared_in_its_units() -> Result<(), String> {
        // A reference of the record's shape, not this pair's frame: `Jx_r` off by `ε` in one entry,
        // `‖x‖ = 2`, `sin ψ = 1/2`: `ε · 2 · 1/4 / u = 1`.
        let zero9 = ["0"; 9];
        let ones = ["1e0", "0", "0", "0", "1e0", "0", "0", "0", "1e0"];
        let rec = record(
            &[("x", &[2.0, 0.0, 0.0]), ("z", &[1.0, 1.0, 0.0])],
            &[
                ("Jx_r", &ones),
                ("Jz_r", &zero9),
                ("Jx_l", &ones),
                ("Jz_l", &zero9),
                ("sin", &["5e-1"]),
                ("valid", &["1e0"]),
            ],
        )?;
        let eye = vec![1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0];
        let mut off = eye.clone();
        off[0] += f64::EPSILON;
        let out = |jx: &[f64]| -> Output {
            Output::from([
                ("Jx_r".to_string(), jx.to_vec()),
                ("Jz_r".to_string(), vec![0.0; 9]),
                ("Jx_l".to_string(), eye.clone()),
                ("Jz_l".to_string(), vec![0.0; 9]),
            ])
        };
        assert_eq!(
            Rule::FrameJac.score(&rec, &out(&eye), Precision::F64)?,
            Score::Finite(0.0)
        );
        let got = Rule::FrameJac.score(&rec, &out(&off), Precision::F64)?;
        assert_eq!(got, Score::Finite(1.0));
        // A non-finite input expects every block non-finite.
        let rec = record(
            &[("x", &[f64::NAN, 0.0, 0.0]), ("z", &[1.0, 1.0, 0.0])],
            &[
                ("Jx_r", &zero9),
                ("Jz_r", &zero9),
                ("Jx_l", &zero9),
                ("Jz_l", &zero9),
                ("sin", &["0"]),
                ("valid", &["0"]),
            ],
        )?;
        let nan = Output::from(FRAME_BLOCKS.map(|k| (k.to_string(), vec![f64::NAN; 9])));
        assert_eq!(
            Rule::FrameJac.score(&rec, &nan, Precision::F64)?,
            Score::Finite(0.0)
        );
        assert_eq!(
            Rule::FrameJac.score(&rec, &out(&eye), Precision::F64)?,
            Score::Finite(1.0 / U)
        );
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn rq_u(
        m: [f64; 9],
        u: [&str; 9],
        r: [&str; 9],
        kappa: [&str; 2],
        uh: [f64; 9],
        rh: [f64; 9],
        valid: f64,
    ) -> Result<Score, String> {
        let rec = record(
            &[("M", &m)],
            &[
                ("U", &u),
                ("R", &r),
                ("kappa_U", &[kappa[0]]),
                ("kappa_R", &[kappa[1]]),
            ],
        )?;
        let out = Output::from([
            ("U".to_string(), uh.to_vec()),
            ("R".to_string(), rh.to_vec()),
            ("valid".to_string(), vec![valid]),
        ]);
        Rule::Rq.score(&rec, &out, Precision::F64)
    }

    const DIAG421: [&str; 9] = ["4", "0", "0", "0", "2", "0", "0", "0", "1"];

    #[test]
    fn rq_scores_the_rowwise_backward_and_the_weighted_forward_error() -> Result<(), String> {
        let m = diag([4.0, 2.0, 1.0]);
        let ones = ["1", "1"];
        assert_eq!(
            rq_u(m, DIAG421, IDENTITY, ones, m, EYE, 1.0)?,
            Score::Finite(0.0)
        );
        // `Rz(e) I`, `U` kept, e = 1e-12: row 0 reads `4 sin e / 4`, the forward `√2 sin e / κ_R`.
        let s = 1e-12f64.sin();
        let turned = [1.0, s, 0.0, -s, 1.0, 0.0, 0.0, 0.0, 1.0];
        let Score::Finite(f) = rq_u(m, DIAG421, IDENTITY, ones, m, turned, 1.0)? else {
            return Err("non-finite".into());
        };
        near(f, s * 2f64.sqrt() / U);
        // κ_R = 0, the reference not unique: the backward error alone.
        let Score::Finite(f) = rq_u(m, DIAG421, IDENTITY, ["0", "0"], m, turned, 1.0)? else {
            return Err("non-finite".into());
        };
        near(f, s / U);
        // A zero row reproduced exactly reads 0.
        let z = diag([4.0, 2.0, 0.0]);
        let zu = ["4", "0", "0", "0", "2", "0", "0", "0", "0"];
        assert_eq!(
            rq_u(z, zu, IDENTITY, ["0", "0"], z, EYE, 0.0)?,
            Score::Finite(0.0)
        );
        Ok(())
    }

    #[test]
    fn rq_reads_one_over_u_out_of_the_contract() -> Result<(), String> {
        let m = diag([4.0, 2.0, 1.0]);
        let ones = ["1", "1"];
        // The gauge: rows 0 and 1 of `R̂`, columns 0 and 1 of `Û` negated; the product is `M`.
        // The forward error, `2√2 / u`, reads past the `1/u` of the signs.
        let (gu, gr) = (diag([-4.0, -2.0, 1.0]), diag([-1.0, -1.0, 1.0]));
        let at_least = |s: Score| matches!(s, Score::Finite(f) if f >= 1.0 / U);
        assert!(at_least(rq_u(m, DIAG421, IDENTITY, ones, gu, gr, 0.0)?));
        // A mask against the diagonal, an entry below it, a reflection.
        assert_eq!(
            rq_u(m, DIAG421, IDENTITY, ones, m, EYE, 0.0)?,
            Score::Finite(1.0 / U)
        );
        let mut below = m;
        below[1] = 1e-300;
        assert_eq!(
            rq_u(m, DIAG421, IDENTITY, ones, below, EYE, 1.0)?,
            Score::Finite(1.0 / U)
        );
        let flip = diag([1.0, 1.0, -1.0]);
        let fu = diag([4.0, 2.0, -1.0]);
        assert!(at_least(rq_u(m, DIAG421, IDENTITY, ones, fu, flip, 0.0)?));
        let mut nan = EYE;
        nan[4] = f64::NAN;
        assert_eq!(
            rq_u(m, DIAG421, IDENTITY, ones, m, nan, 1.0)?,
            Score::NonFinite
        );
        Ok(())
    }

    fn cubic(
        re: [&str; 3],
        im: [&str; 3],
        roots: [f64; 3],
        valid: [f64; 3],
    ) -> Result<Score, String> {
        rule_score(
            &Rule::Roots,
            &[("re", &re), ("im", &im)],
            &[("roots", &roots), ("valid", &valid)],
        )
    }

    #[test]
    fn the_root_set_distance_needs_no_order_and_reads_a_lost_root_as_one_over_u(
    ) -> Result<(), String> {
        let (re, im) = (["1e0", "2e0", "2e0"], ["0e0"; 3]);
        assert_eq!(
            cubic(re, im, [2.0, 1.0, 2.0], [1.0; 3])?,
            Score::Finite(0.0)
        );
        // A double root reported once is still every real root answered.
        assert_eq!(
            cubic(re, im, [2.0, 1.0, 7.0], [1.0, 1.0, 0.0])?,
            Score::Finite(0.0)
        );
        // The root 1 answered only by the slots at 2: 1 / (‖Z‖ u), ‖Z‖ = 3.
        let Score::Finite(f) = cubic(re, im, [2.0, 2.0, 2.0], [1.0; 3])? else {
            return Err("non-finite".into());
        };
        near(f, 1.0 / (3.0 * U));
        // No valid slot at all: every real root is unanswered, ‖Z‖ / (‖Z‖ u).
        assert_eq!(
            cubic(re, im, [2.0, 2.0, 2.0], [0.0; 3])?,
            Score::Finite(1.0 / U)
        );
        // A slot farther than ‖Z‖ from every root is a total loss too, never worse than none.
        assert_eq!(
            cubic(re, im, [1.0, 2.0, -9.0], [1.0; 3])?,
            Score::Finite(1.0 / U)
        );
        // A slot off by one ulp of 2: 2^-51 / (3 u) = 4/3.
        let Score::Finite(f) = cubic(re, im, [1.0, 2.0 + 4.0 * f64::EPSILON / 2.0, 2.0], [1.0; 3])?
        else {
            return Err("non-finite".into());
        };
        near(f, 4.0 / 3.0);
        Ok(())
    }

    #[test]
    fn a_complex_pair_reported_as_a_real_double_root_costs_its_imaginary_part() -> Result<(), String>
    {
        // Roots -1 and 1 ± 2^-30 i; the slots 1, 1 stand for the pair. ‖Z‖² = 3 + 2·2^-60.
        let (re, im) = (
            ["-1e0", "1e0", "1e0"],
            [
                "0e0",
                "-9.31322574615478515625e-10",
                "9.31322574615478515625e-10",
            ],
        );
        let Score::Finite(f) = cubic(re, im, [-1.0, 1.0, 1.0], [1.0; 3])? else {
            return Err("non-finite".into());
        };
        near(f, 2f64.powi(-30) / (3f64.sqrt() * U));
        // Clear slots are not read, whatever they hold.
        assert_eq!(
            cubic(re, im, [-1.0, f64::NAN, 9.0], [1.0, 0.0, 0.0])?,
            Score::Finite(0.0)
        );
        assert!(cubic(re, im, [-1.0, 0.0, 0.0], [1.0, 0.5, 0.0]).is_err());
        Ok(())
    }

    #[test]
    fn a_mask_that_disagrees_reads_one_over_u_and_a_clear_one_hides_its_values(
    ) -> Result<(), String> {
        let rule = Rule::Masked {
            mask: "valid",
            fields: CHOL,
        };
        let at = |want: &str, got: f64, l: f64| {
            rule_score(
                &rule,
                &[("valid", &[want]), ("L", &["2e0"])],
                &[("valid", &[got]), ("L", &[l])],
            )
        };
        assert_eq!(at("1e0", 1.0, 2.0)?, Score::Finite(0.0));
        assert_eq!(
            at("1e0", 1.0, 2.0 + 2.0 * f64::EPSILON)?,
            Score::Finite(2.0)
        );
        assert_eq!(at("1e0", 0.0, 2.0)?, Score::Finite(1.0 / U));
        assert_eq!(at("0e0", 1.0, 2.0)?, Score::Finite(1.0 / U));
        assert_eq!(at("0e0", 0.0, 99.0)?, Score::Finite(0.0));
        Ok(())
    }

    #[test]
    fn the_new_rules_read_the_fields_they_name() {
        let fields = |id| rule(id).map(Rule::reference_fields);
        assert_eq!(fields("eig3"), Some(vec!["V", "lambda"]));
        assert_eq!(fields("eig_sym_n16"), Some(vec!["V", "kappa", "lambda"]));
        assert!(rule("eig_sym_n5").is_none());
        assert_eq!(fields("svd3"), Some(vec!["U", "V", "sigma"]));
        assert_eq!(fields("nearest_rotation"), Some(vec!["R"]));
        assert_eq!(fields("rq3"), Some(vec!["R", "U", "kappa_R", "kappa_U"]));
        assert_eq!(fields("solve_cubic"), Some(vec!["im", "re"]));
        assert_eq!(fields("chol_n6"), Some(vec!["L", "valid"]));
        assert_eq!(fields("chol_solve_n3"), Some(vec!["x"]));
        assert_eq!(fields("mat2_inverse_adj"), Some(vec!["det", "inv"]));
        assert_eq!(fields("so3_from_matrix"), Some(vec!["q"]));
        assert_eq!(fields("rn_spline_gram"), Some(vec!["g"]));
        assert!(rule("chol_n4").is_none());
    }

    /// `0116`: the Gram matrix scores its distance in ulps from the reference rounded once, `0`
    /// for that rounding, at either precision.
    #[test]
    fn a_rounded_output_scores_its_distance_in_ulps_from_the_rounding() -> Result<(), String> {
        let rec = record(&[], &[("g", &["5e-2", "-1e0", "0e0"])])?;
        let at = |g: [f64; 3], precision| {
            let out = Output::from([("g".to_string(), g.to_vec())]);
            finite(Rule::Rounded("g").score(&rec, &out, precision)?)
        };
        let twentieth = 0.05f64;
        assert_eq!(at([twentieth, -1.0, 0.0], Precision::F64)?, 0.0);
        assert_eq!(at([twentieth, -1.0, -0.0], Precision::F64)?, 0.0);
        let up = f64::from_bits(twentieth.to_bits() + 1);
        assert_eq!(at([up, -1.0, 0.0], Precision::F64)?, 1.0);
        // Below -1 by one ulp, then across zero: the count runs through the sign.
        let below = f64::from_bits((-1.0f64).to_bits() + 1);
        assert_eq!(at([twentieth, below, 0.0], Precision::F64)?, 1.0);
        let tiny = f64::from_bits(1);
        assert_eq!(at([twentieth, -1.0, -tiny], Precision::F64)?, 1.0);
        let f = f64::from(0.05f32);
        assert_eq!(at([f, -1.0, 0.0], Precision::F32)?, 0.0);
        let f_up = f64::from(f32::from_bits(0.05f32.to_bits() + 3));
        assert_eq!(at([f_up, -1.0, 0.0], Precision::F32)?, 3.0);
        // The binary64 0.05 is not the binary32 one: at f32 it is not an output at all.
        assert!(at([twentieth, -1.0, 0.0], Precision::F32).is_err());
        Ok(())
    }

    /// `0061` decision 3: a singular reference expects a non-finite inverse and scores `det`
    /// absolutely; a regular one is plain forward error on both fields.
    #[test]
    fn the_adjugate_rule_expects_a_non_finite_inverse_where_det_is_zero() -> Result<(), String> {
        let a: &[f64] = &[1.0, 2.0, 2.0, 4.0];
        let at = |det_ref: &str, inv: [f64; 4], det: f64| {
            let rec = record(
                &[("A", a)],
                &[("det", &[det_ref]), ("inv", &["1e0", "0e0", "0e0", "1e0"])],
            )?;
            let out = Output::from([
                ("inv".to_string(), inv.to_vec()),
                ("det".to_string(), vec![det]),
            ]);
            Rule::Adjugate.score(&rec, &out, Precision::F64)
        };
        let (inf, nan) = (f64::INFINITY, f64::NAN);
        let gone = [inf, -inf, nan, inf];
        assert_eq!(at("0e0", gone, 0.0)?, Score::Finite(0.0));
        assert_eq!(at("0e0", gone, -0.0)?, Score::Finite(0.0));
        assert_eq!(
            at("0e0", [inf, inf, inf, 1.0], 0.0)?,
            Score::Finite(1.0 / U)
        );
        // |det^| / (‖A‖_F² u): 25 u of det against ‖A‖_F² = 25 reads 1.
        assert_eq!(at("0e0", gone, 25.0 * U)?, Score::Finite(1.0));
        assert_eq!(at("1e0", [1.0, 0.0, 0.0, 1.0], 1.0)?, Score::Finite(0.0));
        assert_eq!(at("1e0", gone, 1.0)?, Score::NonFinite);
        assert_eq!(
            at("1e0", [1.0 + 2.0 * f64::EPSILON, 0.0, 0.0, 1.0], 1.0)?,
            Score::Finite(2.0 * 2.0f64.sqrt()) // 4 u of an entry over ‖I‖_F = √2
        );
        Ok(())
    }
}
