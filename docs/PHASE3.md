# helicoid — Phase 3 Implementation Specification: Core Groups

> **Companions:** `docs/NUMERICS.md` (every formula this phase implements), `docs/API.md` §1 and §3,
> [`0002`](./decisions/0002-one-convention-for-a-stack-that-already-disagrees.md),
> [`0004`](./decisions/0004-switch-points-are-generated-not-typed.md),
> [`0005`](./decisions/0005-the-jacobian-is-a-dual-matrix.md),
> [`0010`](./decisions/0010-seeded-from-tf-tree-math.md).

**Deliverable:** the coefficient kernel with its generated thresholds; SO(2), SO(3), SE(2),
SE_N(3), Rⁿ and products; both sides; every Jacobian of `NUMERICS.md` §2–§6; reference twins; the
first blessed envelope. Sections marked **NORMATIVE** are requirements.

## 0.0 Implementation status

| Area | Status |
|---|---|
| Traits: `Tangent`, `Jac`, `LieGroup`, `Side` (§2) | **Done** for shipped groups (`Rn`, `SO3`, `SEn3`, `Sim3`, `Product`; `0025`, `0112`, `0124`). `SO2`/`SE2` impls await §6. |
| Coefficient kernel + `__sweep` + generated thresholds (§3) | **Done** for `helicoid::coeffs` (`0039`, `0047`), `gamma2_coeffs` (`0064`), `sinc` (`0062`), and Sim(3) coefficients (`0070`). `se2_coeffs` awaits §6. |
| `Quat`, `SO3` (§4) | **Done**: `Quat` (`0027`, `0127`) and `SO3` shipped, dominating oracles across `so3_*` corpus ids including `so3_from_matrix` (`0085`, [`0086`](./decisions/0086-from-matrix-keeps-shepperd-s-quotients-on-the-sphere.md)) and `quat_renormalize` (`0056`, `0127`). |
| `SEn3<S, N>`, `SEn3Tangent`, `SEn3Jac`; `SE3`, `SE23` (§5) | **Done**: `SEn3` implemented for general $N$ (`0042`, `0044`, `0048`, `0103`); structural zeros skipped in products; verified across `sen3_*` corpus ids. |
| `SO2`, `SE2` (§6) | **Not started** (`so2_*` and `se2_*` corpus ids exist in `PHASE1.md` §4.3; `SO2`, `SE2`, `se2_coeffs`, and `NUMERICS.md` §6 permuted SE(2) Jacobians remain open). |
| `Rn`, `Product` (§7) | **Done**: `Rn` and `Product<A, B>` implemented with structured `ProductJac` and constructors (`0025`, `0029`). |
| Side Jacobians, action Jacobians (§8) | **Done** for shipped groups: `Dual<S, DOF>` and reference twins verified (`SO2`/`SE2` await §6). |
| Reference twins and proptests (§9) | **Done** for shipped Phase 3 groups (`NUMERICS.md` §14 twin check green in `cargo xtask lint`; `SO2`/`SE2` await §6). |
| Envelope blessed; `docs/evidence/ENVELOPE.md` (§10) | **Not started**: `docs/evidence/ENVELOPE.md` is unblessed; baseline blessing awaits completion of Phase 3 deliverables (§6). |
| Benches (§11) | **Partial**: criterion benchmarks in `crates/helicoid/benches/groups.rs` with `just bench` (`0033` draft); baseline blessing remains open. |

## 0. Non-goals and guardrails — read first

**NORMATIVE.** Not in this phase: geodesics (Phase 4); charts other than the implicit right/left
perturbation (Phase 5); S², Sim(3), Γ₂, `Gaussian` (Phase 5); ambient Jacobians (Phase 6). No
group method returns a dense Jacobian; no public item returns a `bool` from a float; no
`Add`/`Sub` on any group or tangent. Every formula comes from `NUMERICS.md`; if one is missing,
stop and ask — do not derive it in the PR.

## 1. Module layout

```
crates/helicoid/src/
├── lib.rs              # conventions doc (0002), re-exports
├── traits.rs           # Tangent, Jac, LieGroup
├── side.rs             # Side, Left, Right
├── coeffs/{mod.rs, generated.rs, generated_sim3.rs, sweep.rs}   # sweep.rs behind `__sweep`
├── quat.rs  so3/{mod.rs, ...}  sen3.rs  rn.rs  product.rs
├── so2.rs  se2.rs      # open (§6)
├── dualmat.rs          # SEn3Jac algebra
└── reference.rs        # twins (NUMERICS.md §14)
```

## 2. Traits

**NORMATIVE.** `Tangent`, `Jac`, `LieGroup`, and the sealed `Side` (`Right`, `Left`) traits are
specified in `docs/API.md` §1 (R1–R5) and §3, `docs/NUMERICS.md` §2.3, [`0025`](./decisions/0025-a-structured-jacobian-and-a-sealed-side.md),
[`0112`](./decisions/0112-a-jacobian-sums-by-name.md), and `helicoid` rustdoc. Each `*_jacobians`
returns `(∂/∂first, ∂/∂second)` in its side's convention.

## 3. The coefficient kernel

**NORMATIVE** ([`0004`](./decisions/0004-switch-points-are-generated-not-typed.md)).
`coeffs` is `pub(crate)` (except `sinc` and `sinc_value`, [`0062`](./decisions/0062-sin-theta-over-theta-is-public-and-differentiates-its-branch.md))
and is **the only module that evaluates `NUMERICS.md` §4**. Two-stage generated `Switch`es
(`crates/helicoid/src/coeffs/generated.rs`, [`0047`](./decisions/0047-the-second-arm-is-admitted-by-agreement-not-by-the-objective.md))
serve `exp_coeffs`, `jr_coeffs`, `jr_inv_coeff`, `q_coeffs`, `log_ratio`, and `gamma2_coeffs`;
`sweep.rs` (`__sweep` feature) feeds `cargo xtask thresholds`. `se2_coeffs(θ²) -> (α, β)` remains
to be wired for §6.

## 4. `Quat` and SO(3)

**NORMATIVE.** `Quat<S>` and `SO3<S>` (`w`-first Hamilton quaternions, `from_xyzw`/`to_xyzw`/
`from_jpl`, `exp`, `log` with the `w ≥ 0` flip, `act`, `act_many`, `to_matrix`, `from_matrix`
per `0086`, `renormalize` per `0127`, `SO3::Jac = Mat3<S>`) are specified in `docs/API.md` §3,
`docs/NUMERICS.md` §3, and `helicoid::{Quat, SO3, SO3Tangent}` rustdoc.

## 5. SE_N(3)

**NORMATIVE.** `SEn3<S, N>` (`SE3<S>`, `SE23<S>`), `SEn3Tangent<S, N>` (`Twist<S>` with
`from_translation_first`/`to_translation_first`), and the structured dual-matrix `SEn3Jac<S, N>`
are specified in `docs/API.md` §3, `docs/NUMERICS.md` §2.2 and §5, [`0005`](./decisions/0005-the-jacobian-is-a-dual-matrix.md),
[`0028`](./decisions/0028-two-ready-specs-disagree-on-the-blocks-of-sen3jac.md), [`0042`](./decisions/0042-a-general-sen3-needs-a-way-to-be-built-from-its-parts.md),
and `helicoid` rustdoc.

## 6. SO(2) and SE(2)

`SO2<S> { c, s }`, `SE2<S> { rot: SO2<S>, t: Vec2<S> }`, tangent `SE2Tangent { theta, rho: Vec2 }`,
`SE2::Jac = Mat3<S>` (dense; three DOF do not pay for structure). Formulas `NUMERICS.md` §6; the
PR adds the rotation-first permuted SE(2) Jacobians to `NUMERICS.md` §6 before code, wires
`se2_coeffs`, and registers the `so2_*` and `se2_*` corpus ids in `xtask::shipped`.

## 7. Rⁿ and products

`Rn<S, N>`, `RnTangent<S, N>`, `RnJac<S, N>`, `Product<A, B>`, and `ProductJac<A, B>` are
specified in `docs/API.md` §3, [`0025`](./decisions/0025-a-structured-jacobian-and-a-sealed-side.md),
[`0029`](./decisions/0029-a-product-needs-a-way-to-be-built-from-its-factors.md), and `helicoid`
rustdoc.

## 8. Side and action Jacobians

Every row of `NUMERICS.md` §2.3 (both sides) and §2.4 is verified against `Dual<S, DOF>`
differentiation of the shipped operation (`jacobians_match_dual_*`) and against the chained-primitive
reference twins (`*_matches_reference`). `SO2`/`SE2` join upon §6 landing.

## 9. Tests

**NORMATIVE.** Proptests per group and per precision (`f64`, `f32`) in `crates/helicoid/src/laws.rs`
and group test modules cover `group_axioms_*`, `exp_log_roundtrip_*`, `adjoint_identity_*`,
`jl_is_ad_jr_*`, `jacobians_match_dual_*`, `dual_value_is_plain_value_*`, `branch_continuity_*`,
`so3_log_w_flip`, `so3_log_at_w0_is_a_function_of_the_sign`, and `from_matrix_never_iterates`.
Corpus coverage and `just envelope` check every shipped public numeric function id.

## 10. The first envelope

Run `just oracles` and `just envelope`; **every paired stratum must be dominated**. A stratum where
an oracle wins blocks the phase: fix the implementation or write a record explaining why the oracle
is measuring something else — and that explanation is a row in
`conformance/baseline/exceptions.toml` naming the `ready` record, which excepts **domination only**
and fails the run once the stratum is dominated after all
([`0046`](./decisions/0046-explained-by-record-needs-a-record-to-point-at.md)). Bless the baseline;
commit `docs/evidence/ENVELOPE.md`.

## 11. Benches

Criterion benches in `crates/helicoid/benches/groups.rs` cover `exp`, `log`, `compose`, `act`,
`act_many`, `jr`, `jr_inv`, `adjoint`, `SEn3Jac::mul`, and `rminus_jacobians` across near-identity,
generic, and near-$\pi$ strata at `f64` and `f32`, gated via `just bench`.
