# helicoid — Phase 2 Implementation Specification: `helicoid-linalg`

> **Companions:** `docs/PROJECT.md` (D4, D10, D16), `docs/API.md` §2,
> [`0003`](./decisions/0003-the-scalar-that-cannot-say-less-than.md) (the scalar model),
> [`0007`](./decisions/0007-the-budget-a-foundation-can-afford.md) (the budget).

**Deliverable:** the leaf crate every other piece stands on — the scalar model, forward-mode dual
numbers, fixed-size linear algebra, strided views, and core decompositions — verified by the
Phase 1 instrument. Sections marked **NORMATIVE** are requirements.

## 0.0 Implementation status

> **Status: Completed in-repo (historical spec).** All `helicoid-linalg` deliverables (§2–§8) have
> shipped; only external downstream perception migration (§9) remains outside this repository.

| Area | Status |
|---|---|
| `Mask`, `Real`, `Blend`, `Precision`; `f64`/`f32` impls (§2) | Done: traits and scalar impls shipped, including `cbrt`/`sqrt` bit identity with `libm` `arch` (`0017`, `0018`), `sin` bit-identical to `sin_cos().0` (`0052`), `round_from_f64` (`0087`), and portable `math::atan2`/`atan2f` ([`0105`](./decisions/0105-a-portable-atan2-owes-the-trigger-and-a-generator.md)). |
| `Dual<S, N>` (§3) | Done: forward-mode dual numbers generic over `Real` with nesting; corpus ids `real_sqrt`, `real_cbrt`, `real_sin_cos`, `real_acos`, `real_atan2`, `real_div` (`0056`), `real_exp`, `real_expm1` (`0068`), and `real_round_from_f64` (`0087`) at both precisions. |
| `Vector`, `Matrix`, `Point`, `hat`/`vee`, `Mat2`/`Mat3::inverse_adj`, `chol` (§4) | Done: fixed-size types, `chol` and `chol_solve` (`0019`), `Mat2::inverse_adj` (`0061`), and `UpperTri3`/`LowerTri3` (`0117`); corpus ids `chol_n{3,6}`, `chol_solve_n{3,6}`, and `mat2_inverse_adj`. |
| `Strided`, `StridedMut` (§5) | Done: column-major, row-major, and arbitrary-stride views with bounds-checked access. |
| `eig3`, `eig3_values`, `eig_sym`, `svd3`, `nearest_rotation`, `rq3`, `lq3`, `solve_cubic` + corpus ids (§6) | Done: `solve_cubic` (`0017`, `0022`, `0031`, `0053`), `eig3` (`0081`, `0083`, `0084`), `eig3_values` (`0104`), `eig_sym` for $4 \le N \le 64$ (`0111`, `0118`), `svd3` (`0101`), `nearest_rotation` (`0102`), and `rq3`/`lq3` (`0117`), with their corpus ids at both precisions. |
| `mint` feature (§7) | Done: optional `From`/`Into` conversions for `Vector`, `Matrix`, and `Point`. |
| Downstream perception migration (§9) | Not started (tracked in downstream consumer repositories). |

## 0. Non-goals and guardrails — read first

**NORMATIVE.** No quaternion, no group, no Lie anything (those are `helicoid`). No heap, no `dyn`,
no `std`. **No `PartialOrd`, `PartialEq` or `bool`-returning comparison on `Real`.** No `mul_add`.
No generic matrix inverse beyond `Mat2`/`Mat3` adjugates and fixed Cholesky. Dependencies: `libm`,
optional `mint`.

## 1. Crate layout

`crates/helicoid-linalg/src/`: `real.rs`, `float.rs`, `math.rs` + `math/generated.rs`, `dual.rs`,
`vector.rs`, `matrix.rs`, `point.rs`, `skew.rs`, `strided.rs`, `chol.rs`, `tri.rs`, `eig3.rs`,
`eig_sym.rs`, `svd3.rs`, `polar.rs`, `rq3.rs`, `cubic.rs`, and `mint.rs` (feature-gated).

## 2. The scalar model

**NORMATIVE** ([`0003`](./decisions/0003-the-scalar-that-cannot-say-less-than.md)).
The `Mask`, `Precision`, `Real`, and `Blend` traits, safe-argument branching, `f64`/`f32` `libm`
routing (`0018`, `0022`, `0052`, `0068`), `round_from_f64` (`0087`), and portable `math::atan2`
(`0105`) are specified in `docs/API.md` §1 (R4) and §2, and documented in `helicoid-linalg`
rustdoc (`helicoid_linalg::{Mask, Precision, Real, Blend, math}`).

## 3. Dual numbers

**NORMATIVE.** `Dual<S, const N: usize>` (`Real` impl, derivative rules and domains, nesting, and
bitwise value identity `dual_value_is_plain_value` with plain `S`) is specified in `docs/API.md` §2,
`docs/NUMERICS.md` §12, and `helicoid_linalg::Dual` rustdoc; verified against corpus ids `real_*`
(`docs/PHASE1.md` §4.3).

## 4. Fixed-size types

**NORMATIVE.** `Vector`, `Point`, `Matrix` (`Vec2`, `Vec3`, `Mat2`, `Mat3`, `Point2`, `Point3`),
`hat`/`vee`, `Mat2::inverse_adj`/`Mat3::inverse_adj` (`0061`), `chol`/`solve_lower`/`solve_upper`/
`chol_solve` (`0019`), and `UpperTri3`/`LowerTri3` (`0117`) are specified in `docs/API.md` §2,
`docs/NUMERICS.md` §14–§15, and `helicoid-linalg` rustdoc. No `PartialEq` on these types (R4).

## 5. Strided views

**NORMATIVE.** `Strided<'a, S>` and `StridedMut<'a, S>` (`col_major`, `row_major`, `with_strides`,
`block`, `get`, `set`) provide bounds-checked views over caller memory (the single documented panic
class per D11). See `docs/API.md` §2 and `helicoid-linalg::{Strided, StridedMut}` rustdoc.

## 6. `eig3`, `eig_sym`, `svd3`, `rq3`, `solve_cubic`

**NORMATIVE.** Formulas, domains, and reference twins for `eig3` (`0081`, `0083`, `0084`),
`eig3_values` (`0104`), `eig_sym` (`0111`, `0118`), `svd3` (`0101`), `nearest_rotation` (`0102`),
`rq3`/`lq3` (`0117`), and `solve_cubic` (`0017`, `0022`, `0031`, `0053`) are in `docs/NUMERICS.md`
§11–§14 and §16–§22, `docs/API.md` §2, `docs/PHASE1.md` §4.3–§4.4, and `helicoid-linalg` rustdoc.

## 7. `mint`

Optional `mint` feature: `From`/`Into` conversions between `Vector`/`Matrix`/`Point` and `mint`
types for `f32`/`f64`. See `docs/API.md` §2 and §4.

## 8. Tests

Verified by `just test` (`f64`, `f32`, `Dual`, `ndebug`, and `mint`), `just lint`, `just no-std`,
`just wasm`, `just msrv`, and `just conformance`: algebraic proptests, `dual_value_is_plain_value`,
exhaustive binary32 `sin`/`cos` guards (`just exhaustive`), and corpus/oracle checks for all
`PHASE2` corpus ids.

## 9. Downstream perception migration

Downstream estimation crates migrate from ad-hoc math routines to `helicoid-linalg` primitives,
adapting call sites to the masked root and ascending eigenpair formats.
