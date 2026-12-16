//! `0056` linalg and scalar `Real` ids (`solve_cubic`, `eig3`, `eig_sym_n*`, `svd3`,
//! `nearest_rotation`, `rq3`, `chol_*`, `mat2_inverse_adj`, `quat_renormalize`, `real_*`).

use helicoid::Quat;
use helicoid_linalg::{
    chol, chol_solve, eig3, eig_sym, nearest_rotation, rq3, solve_cubic, svd3, Dual, Matrix, Real,
    Vector,
};

use super::{cols_out, lookup, quat_out, scalars};
use crate::conformance::corpus::Record;
use crate::conformance::subject::Output;

/// An id of `0056` this subject answers: the routines D7 did not reach, at both precisions.
#[derive(Clone, Copy)]
pub(super) enum Linalg {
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

    pub(super) fn of_fn(fn_id: &str) -> Option<Self> {
        lookup(&Self::ALL, fn_id)
    }

    /// The shipped answer at `S`; nothing when the record holds no usable input (an `@f32` record
    /// whose input is not exactly a binary32 included).
    pub(super) fn answer<S: Real<Mask = bool> + Into<f64>>(self, record: &Record) -> Output {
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

/// The `N x N` matrix a record holds under `key`, column-major (`PHASE1.md` §4.3).
pub(super) fn matrix<S: Real, const N: usize>(
    record: &Record,
    key: &str,
) -> Option<Matrix<S, N, N>> {
    let m = scalars::<S>(record, key).filter(|m| m.len() == N * N)?;
    Some(Matrix::from_cols(core::array::from_fn(|c| {
        Vector(core::array::from_fn(|r| m[c * N + r]))
    })))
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
