//! Tests of the kernel (`docs/PHASE3.md` §3, §9). The corpus is `xtask`'s to read: `cargo xtask
//! thresholds` scores these arms and groups over it. Here the groups are checked against the arms
//! and the arms against each other, at both precisions, and the generated switches against
//! `conformance/sweeps/thresholds.csv`, the sweep that chose them.

use core::cell::Cell;
use core::marker::PhantomData;
use core::ops::{Add, Div, Mul, Neg, Sub};
use std::string::{String, ToString};
use std::vec::Vec;
use std::{format, thread_local, vec};

use helicoid_linalg::{Dual, Mask, Precision, Real};

use super::generated::{
    A_F32, A_F64, B_F32, B_F64, COS_HALF_F32, COS_HALF_F64, C_F32, C_F64, D_F32, D_F64, E_F32,
    E_F64, K_F32, K_F64, R_F32, R_F64,
};
use super::kernel::exp_gamma_switches;
use super::kernel::{
    exact_a, exact_b, exact_c, exact_cos_half, exact_d, exact_e, exact_k, exact_r, series_a,
    series_b, series_c, series_cos_half, series_d, series_e, series_k, series_r,
};
use super::{
    exp_coeffs, exp_gamma_coeffs, gamma2_coeffs, jr_coeffs, jr_coeffs_sinc, jr_inv_coeff,
    log_ratio, log_ratio_scale, q_coeffs, Switch,
};

/// The order of the coefficients everywhere below, and of `coeff_series.jsonl`.
const NAMES: [&str; 8] = ["k", "a", "b", "c", "d", "e", "cos_half", "r"];

type D<S> = Dual<S, 1>;

/// `(exact, series)` of `NAMES[i]` at `z` and `terms` series terms, `r` at `w = 1`.
fn arms<S: Real>(i: usize, z: S, terms: usize) -> (S, S) {
    let one = S::one();
    match i {
        0 => (exact_k(z), series_k(z, terms)),
        1 => (exact_a(z), series_a(z, terms)),
        2 => (exact_b(z), series_b(z, terms)),
        3 => (exact_c(z), series_c(z, terms)),
        4 => (exact_d(z), series_d(z, terms)),
        5 => (exact_e(z), series_e(z, terms)),
        6 => (exact_cos_half(z), series_cos_half(z, terms)),
        _ => (exact_r(z, one), series_r(z, one, terms)),
    }
}

/// Every group at `(z, w)`: `NAMES`, then `b` again, from `q_coeffs`, then `b` and `d` from
/// `gamma2_coeffs`.
fn groups<S: Real>(z: S, w: S) -> [S; 11] {
    let (k, cos_half) = exp_coeffs(z);
    let (a, b) = jr_coeffs(z);
    let (b_q, d, e) = q_coeffs(z);
    let (b_g, d_g) = gamma2_coeffs(z);
    [
        k,
        a,
        b,
        jr_inv_coeff(z),
        d,
        e,
        cos_half,
        log_ratio(z, w),
        b_q,
        b_g,
        d_g,
    ]
}

/// A generated constant's `(switch, bits, terms)`.
fn f64_of<const M: usize>(s: &Switch<f64, M>) -> (f64, u64, usize) {
    (s.below, s.below.to_bits(), M)
}

fn f32_of<const M: usize>(s: &Switch<f32, M>) -> (f64, u64, usize) {
    (f64::from(s.below), u64::from(s.below.to_bits()), M)
}

/// The generated `(switch, bits, terms)` of every coefficient at `S`'s precision.
fn chosen<S: Real>() -> [(f64, u64, usize); 8] {
    match S::PRECISION {
        Precision::F64 => [
            f64_of(&K_F64),
            f64_of(&A_F64),
            f64_of(&B_F64),
            f64_of(&C_F64),
            f64_of(&D_F64),
            f64_of(&E_F64),
            f64_of(&COS_HALF_F64),
            f64_of(&R_F64),
        ],
        Precision::F32 => [
            f32_of(&K_F32),
            f32_of(&A_F32),
            f32_of(&B_F32),
            f32_of(&C_F32),
            f32_of(&D_F32),
            f32_of(&E_F32),
            f32_of(&COS_HALF_F32),
            f32_of(&R_F32),
        ],
    }
}

/// A generated constant's second arm, `(short_below, short_terms)`.
fn second_f64<const M: usize>(s: &Switch<f64, M>) -> (f64, usize) {
    (s.short_below, s.short_terms)
}

fn second_f32<const M: usize>(s: &Switch<f32, M>) -> (f64, usize) {
    (f64::from(s.short_below), s.short_terms)
}

/// The generated second arm of every coefficient at `S`'s precision, in [`NAMES`] order.
fn second<S: Real>() -> [(f64, usize); 8] {
    match S::PRECISION {
        Precision::F64 => [
            second_f64(&K_F64),
            second_f64(&A_F64),
            second_f64(&B_F64),
            second_f64(&C_F64),
            second_f64(&D_F64),
            second_f64(&E_F64),
            second_f64(&COS_HALF_F64),
            second_f64(&R_F64),
        ],
        Precision::F32 => [
            second_f32(&K_F32),
            second_f32(&A_F32),
            second_f32(&B_F32),
            second_f32(&C_F32),
            second_f32(&D_F32),
            second_f32(&E_F32),
            second_f32(&COS_HALF_F32),
            second_f32(&R_F32),
        ],
    }
}

/// `x` rounded to a value `S` holds.
fn at<S: Real>(x: f64) -> S {
    match S::PRECISION {
        Precision::F64 => S::lit(x),
        Precision::F32 => S::lit(f64::from(x as f32)),
    }
}

/// The values of `z` that matter, each one `S` holds: zero, subnormal, tiny, log-uniform over
/// `1e-12..40`, and every switch with its two neighbours.
fn samples<S: Real>() -> Vec<S> {
    let mut state = 7u64;
    let mut next = || {
        state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let z = (state ^ (state >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        let z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut zs = vec![0.0, 5e-324, 1e-310, 1e-40, 1e-30, 1.0, 6.0, 39.0];
    zs.extend((0..600).map(|_| 10f64.powf(-12.0 + 13.6 * next())));
    for (below, ..) in chosen::<S>() {
        let near = match S::PRECISION {
            Precision::F64 => [below.next_down(), below.next_up()],
            Precision::F32 => [(below as f32).next_down(), (below as f32).next_up()].map(f64::from),
        };
        zs.extend([below, near[0], near[1]]);
    }
    zs.into_iter().map(at).collect()
}

fn bits<S: Real>(x: S) -> u64 {
    x.value_f64().to_bits()
}

/// The generated switches: what the sweep recorded for `NAMES[i]` at `precision` in
/// `conformance/sweeps/thresholds.csv`.
struct Recorded {
    terms: usize,
    bits: u64,
    short_terms: usize,
    short_bits: u64,
}

/// `conformance/corpus/coeff_switch_ref.jsonl`: one record per grid point, coefficient and
/// precision (`docs/PHASE1.md` §6).
fn switch_ref() -> &'static str {
    include_str!("../../../../conformance/corpus/coeff_switch_ref.jsonl")
}

/// The **true** value and `d/dz` of `name` at the grid point `z`, from
/// `conformance/corpus/coeff_switch_ref.jsonl` (`docs/decisions/0039` plan step 0): the reference
/// at every point of `docs/PHASE1.md` §6's grid, so at every switch the sweep can return.
///
/// Matched on the bit pattern of `z`, which is the record's key: a grid that drifted apart from
/// `xtask/src/thresholds/grid.rs` is a missing key here, not two nearly equal numbers that pass.
/// Each 30-digit decimal is read as one `f64`, so the reference carries at most half an ulp —
/// `2^-53` relative, which [`branch_continuity`] charges to its bound explicitly.
fn reference(name: &str, precision: &str, z: f64) -> Result<(f64, f64), String> {
    let key = format!("\"bits\":\"{:016x}\"", z.to_bits());
    let want = (
        key.as_str(),
        format!("\"coeff\":\"{name}\""),
        format!("\"precision\":\"{precision}\""),
    );
    let line = switch_ref()
        .lines()
        .find(|l| l.contains(want.0) && l.contains(&want.1) && l.contains(&want.2))
        .ok_or_else(|| format!("no {name} {precision} reference at z = {z:e} ({})", want.0))?;
    let field = |name: &str| -> Result<f64, String> {
        let at = line
            .find(&format!("\"{name}\":\""))
            .ok_or_else(|| format!("no {name} in `{line}`"))?;
        let rest = &line[at + name.len() + 4..];
        let end = rest
            .find('"')
            .ok_or_else(|| format!("no {name} in `{line}`"))?;
        rest[..end].parse().map_err(|e| format!("{name}: {e}"))
    };
    Ok((field("value")?, field("d_branch")?))
}

fn recorded(name: &str, precision: &str) -> Result<Recorded, String> {
    const SWEEP: &str = include_str!("../../../../conformance/sweeps/thresholds.csv");
    let mut lines = SWEEP.lines();
    let header: Vec<&str> = lines.next().ok_or("empty sweep")?.split(',').collect();
    let row: Vec<&str> = SWEEP
        .lines()
        .map(|l| l.split(',').collect::<Vec<_>>())
        .find(|c| c[0] == name && c[1] == precision)
        .ok_or_else(|| format!("no {name} {precision} row"))?;
    let cell = |column: &str| -> Result<&str, String> {
        let i = header.iter().position(|h| *h == column);
        i.and_then(|i| row.get(i).copied())
            .ok_or_else(|| format!("no {column}"))
    };
    let hex = |column: &str| -> Result<u64, String> {
        let bits = cell(column)?.trim_start_matches("0x");
        u64::from_str_radix(bits, 16).map_err(|e| e.to_string())
    };
    Ok(Recorded {
        terms: cell("terms")?.parse().map_err(|e| format!("terms: {e}"))?,
        bits: hex("switch_bits")?,
        short_terms: cell("short_terms")?
            .parse()
            .map_err(|e| format!("short_terms: {e}"))?,
        short_bits: hex("short_switch_bits")?,
    })
}

#[test]
fn a_switch_takes_the_first_terms_of_the_swept_series() {
    let s = Switch::<f64, 2>::first(7.0, 0.25, 1, &[1.0, 2.0, 3.0]);
    assert_eq!(
        (
            s.below.to_bits(),
            s.series.map(f64::to_bits),
            s.short_below.to_bits(),
            s.short_terms
        ),
        (
            7f64.to_bits(),
            [1f64, 2.0].map(f64::to_bits),
            0.25f64.to_bits(),
            1
        )
    );
}

#[test]
fn the_generated_switches_are_the_sweeps_choice() -> Result<(), String> {
    for (precision, want) in [("f64", chosen::<f64>()), ("f32", chosen::<f32>())] {
        let short = match precision {
            "f64" => second::<f64>(),
            _ => second::<f32>(),
        };
        for ((name, (_, bits, terms)), (below, short_terms)) in NAMES.iter().zip(want).zip(short) {
            let r = recorded(name, precision)?;
            assert_eq!((r.bits, r.terms), (bits, terms), "{name} {precision}");
            // The second arm's switch is the row's own bits read at the row's precision, which is
            // what `f32_of` widens: a `0` there is the sweep's "no prefix is cheaper".
            let got = match precision {
                "f64" => f64::from_bits(r.short_bits),
                _ => f64::from(f32::from_bits(r.short_bits as u32)),
            };
            assert_eq!(
                (got.to_bits(), r.short_terms),
                (below.to_bits(), short_terms),
                "{name} {precision} second arm"
            );
        }
    }
    Ok(())
}

/// Every grid point of `name` at `precision`, from the switch reference — which holds one record
/// per grid point per coefficient per precision (`docs/PHASE1.md` §6), so its keys *are* the grid.
fn grid_points(name: &str, precision: &str) -> Vec<f64> {
    let want = (
        format!("\"coeff\":\"{name}\""),
        format!("\"precision\":\"{precision}\""),
    );
    switch_ref()
        .lines()
        .filter(|l| l.contains(&want.0) && l.contains(&want.1))
        .filter_map(|l| {
            let at = l.find("\"bits\":\"")? + 8;
            u64::from_str_radix(l.get(at..at + 16)?, 16).ok()
        })
        .map(f64::from_bits)
        .collect()
}

/// The second arm **is** the first arm below its switch, to the bit, in the value and in `d/dz`
/// alike — at every grid point, which is the half of stage 2's feasibility rule that needs no
/// reference (`docs/decisions/0039` items 5, 6 and 10; `0047`).
///
/// This is the whole of what makes the second switch a latency change: the sweep admits a prefix
/// only where it agrees with the whole arm, so no conformance row, no envelope verdict and no
/// `branch_continuity` bound can move when one is added, shortened or dropped. A failure here says
/// the generated `short_terms` reaches further than the agreement does.
fn second_arm_is_the_first<S: Real + Into<f64>>(precision: &str) -> Result<(), String> {
    for (i, ((_, _, terms), (short_below, short_terms))) in
        chosen::<S>().into_iter().zip(second::<S>()).enumerate()
    {
        let name = NAMES[i];
        if short_terms > terms {
            return Err(format!(
                "{name} {precision}: {short_terms} of {terms} terms"
            ));
        }
        let mut below = 0usize;
        for z in grid_points(name, precision) {
            if z >= short_below {
                continue;
            }
            below += 1;
            let seeded = D::variable(at::<S>(z), 0);
            let (long, short) = (arms(i, seeded, terms).1, arms(i, seeded, short_terms).1);
            let bits = |x: D<S>| (x.v.value_f64().to_bits(), x.d[0].value_f64().to_bits());
            if bits(long) != bits(short) {
                return Err(format!(
                    "{name} {precision}: {short_terms} terms differ from {terms} at z = {z:e}: \
                     {:e} / {:e} against {:e} / {:e}",
                    short.v.value_f64(),
                    short.d[0].value_f64(),
                    long.v.value_f64(),
                    long.d[0].value_f64(),
                ));
            }
        }
        // A second switch the grid never reaches is not a measured one. Every coefficient has
        // one today; the guard is here so dropping to none is a visible change, not a silent one.
        if below == 0 {
            return Err(format!(
                "{name} {precision}: no grid point below the second switch {short_below:e}"
            ));
        }
    }
    Ok(())
}

#[test]
fn the_second_arm_is_the_first_one_below_its_switch_at_f64() -> Result<(), String> {
    second_arm_is_the_first::<f64>("f64")
}

#[test]
fn the_second_arm_is_the_first_one_below_its_switch_at_f32() -> Result<(), String> {
    second_arm_is_the_first::<f32>("f32")
}

/// How far the two series arms can part **between** the points stage 2 checked, in units of `u`.
///
/// Stage 2 admits a prefix where it agrees with the whole arm to the bit at every grid point and
/// every corpus record (`second_arm_is_the_first`), which is what keeps every conformance row
/// identical; between those points the agreement is not a theorem. Where the dropped tail's
/// contribution crosses half an ulp the two arms part by one, and the crossing wobbles by the
/// rounding of each Horner step, so a point a few grid steps below the switch can differ while
/// the grid points around it do not. This measures that band over a dense log-uniform sample:
/// worst **1.875 u** at binary64 (`b`) and **3.000 u** at binary32 (`k`), the last place or two of
/// the shorter arm, against a catalogue whose gentlest objective is 1.747 `u` and whose worst is
/// 94.5 (`conformance/sweeps/thresholds.csv`) — so nothing a bar reads can move by it. No-regress,
/// like a `laws::Bounds` row, and set at the measurement rather than twice it, because a prefix
/// reaching further than its agreement does is the one regression this guard exists to catch.
const SECOND_ARM_BAND_U: f64 = 3.001;

fn the_two_series_arms_part_by_at_most_an_ulp<S: Real + Into<f64>>() -> Result<(), String> {
    let (table, short) = (chosen::<S>(), second::<S>());
    let u = match S::PRECISION {
        Precision::F64 => 2f64.powi(-53),
        Precision::F32 => 2f64.powi(-24),
    };
    let mut worst = (0.0f64, "", 0.0f64);
    for (i, ((_, _, terms), (short_below, short_terms))) in table.into_iter().zip(short).enumerate()
    {
        // Log-uniform from the grid's floor to the second switch, which is the whole of the
        // short arm's reach; 4096 points put about 16 in each grid interval of the top decade.
        let top = short_below.log10();
        for j in 0..4096u32 {
            let z = at::<S>(10f64.powf(-16.0 + (top + 16.0) * f64::from(j) / 4095.0));
            let seeded = D::variable(z, 0);
            let (long, head) = (arms(i, seeded, terms).1, arms(i, seeded, short_terms).1);
            for (a, b) in [(long.v, head.v), (long.d[0], head.d[0])] {
                let (a, b) = (a.value_f64(), b.value_f64());
                let rel = ((b - a) / a).abs() / u;
                if rel > worst.0 {
                    worst = (rel, NAMES[i], z.value_f64());
                }
            }
        }
    }
    match worst.0 <= SECOND_ARM_BAND_U {
        true => Ok(()),
        false => Err(format!(
            "the two series arms part by {:e} u at {} z = {:e}, over {SECOND_ARM_BAND_U} u",
            worst.0, worst.1, worst.2
        )),
    }
}

#[test]
fn the_two_series_arms_part_by_at_most_an_ulp_at_f64() -> Result<(), String> {
    the_two_series_arms_part_by_at_most_an_ulp::<f64>()
}

#[test]
fn the_two_series_arms_part_by_at_most_an_ulp_at_f32() -> Result<(), String> {
    the_two_series_arms_part_by_at_most_an_ulp::<f32>()
}

/// Which coefficient of `NAMES` each output of `groups` is.
const OF: [usize; 11] = [0, 1, 2, 3, 4, 5, 6, 7, 2, 2, 4];

/// The call-site group each output of `groups` belongs to, as `NAMES` indices (`PHASE3.md` §3):
/// `exp_coeffs` is `{k, cos θ/2}`, `jr_coeffs` `{a, b}`, `jr_inv_coeff` `{c}`, `q_coeffs`
/// `{b, d, e}`, `log_ratio` `{r}`, `gamma2_coeffs` `{b, d}`. The **second** switch is read at the group's smallest, so this
/// is what decides which arm a member takes there (`0047` item 7).
const GROUP: [&[usize]; 11] = [
    &[0, 6],
    &[1, 2],
    &[1, 2],
    &[3],
    &[2, 4, 5],
    &[2, 4, 5],
    &[0, 6],
    &[7],
    &[2, 4, 5],
    &[2, 4],
    &[2, 4],
];

/// A group member is the arm its own two switches select — the short series arm, the whole series
/// arm, or the exact arm — bit for bit, value and derivative. Grouping is therefore a cost and
/// never a value: which members share a branch decides only whether the shared exact closure runs.
fn groups_are_their_members_own_arm<S: Real + Into<f64>>() {
    let (table, short) = (chosen::<S>(), second::<S>());
    let piece = |p: usize, z: D<S>| {
        let i = OF[p];
        let (below, _, terms) = table[i];
        let group_short = GROUP[p]
            .iter()
            .fold(f64::INFINITY, |m: f64, &j| m.min(short[j].0));
        let (exact, series) = arms(i, z, terms);
        let head = arms(i, z, short[i].1).1;
        let series = D::select(z.lt(D::lit(group_short)), head, series);
        D::select(z.lt(D::lit(below)), series, exact)
    };
    for z in samples::<S>() {
        let z = D::variable(z, 0);
        for (p, (got, i)) in groups(z, D::one()).iter().zip(OF).enumerate() {
            let want = piece(p, z);
            let bits = |x: D<S>| (bits(x.v), bits(x.d[0]));
            assert_eq!(
                bits(*got),
                bits(want),
                "{} at {}",
                NAMES[i],
                z.v.value_f64()
            );
        }
    }
}

#[test]
fn groups_are_their_members_own_arm_f64() {
    groups_are_their_members_own_arm::<f64>();
}

#[test]
fn groups_are_their_members_own_arm_f32() {
    groups_are_their_members_own_arm::<f32>();
}

/// The value path of every group under `Dual` is the plain value, bit for bit (`0003` item 5).
fn dual_value_is_plain_value<S: Real + Into<f64>>() {
    for z in samples::<S>() {
        let plain = groups(z, S::one());
        let dual = groups(D::variable(z, 0), D::one());
        for (j, (p, d)) in plain.into_iter().zip(dual).enumerate() {
            assert_eq!(bits(p), bits(d.v), "{} at {}", NAMES[OF[j]], z.value_f64());
        }
        // `r` at other `w`, of either sign: the mask on `w` is on the value part alone.
        for w in [10.0, 0.5, 1e-3, 0.0, -1.0].map(at::<S>) {
            let (r, d) = (
                log_ratio(z, w),
                log_ratio(D::variable(z, 0), D::constant(w)),
            );
            assert_eq!(
                bits(r),
                bits(d.v),
                "r at ({}, {})",
                z.value_f64(),
                w.value_f64()
            );
        }
    }
}

#[test]
fn dual_value_is_plain_value_f64() {
    dual_value_is_plain_value::<f64>();
}

#[test]
fn dual_value_is_plain_value_f32() {
    dual_value_is_plain_value::<f32>();
}

/// `r` takes its series iff `w > 0` and `n²/w² < switch`, else the exact arm, at every sign of `w`.
fn log_ratio_takes_the_series_iff_w_is_positive_and_s_is_below_the_switch<
    S: Real<Mask = bool> + Into<f64>,
>() {
    let (below, _, terms) = chosen::<S>()[7];
    for &w in &[10.0, 1.0, 0.5, 0.05, 1e-3, 0.0, -1e-3, -1.0] {
        for &n2 in &[0.0, 1e-30, 1e-8, 1e-4, 0.01, 0.5, 4.0] {
            // `q = 0` is not a rotation, and `0/0` has no one NaN to compare.
            if n2 <= 0.0 && w <= 0.0 {
                continue;
            }
            let (n2, w) = (D::variable(at::<S>(n2), 0), D::constant(at::<S>(w)));
            let small = S::zero()
                .lt(w.v)
                .and((n2.v / (w.v * w.v)).lt(S::lit(below)));
            let want = match small {
                true => series_r(n2, w, terms),
                false => exact_r(n2, w),
            };
            let got = log_ratio(n2, w);
            let at = (n2.v.value_f64(), w.v.value_f64());
            assert_eq!(
                (bits(got.v), bits(got.d[0])),
                (bits(want.v), bits(want.d[0])),
                "{at:?}"
            );
        }
    }
    // `w` so small that `w²` underflows (`1e-200` at `f64`, `1e-30` at `f32`): `s` is infinite, the
    // mask false, and the exact arm answers, finite.
    let tiny = match S::PRECISION {
        Precision::F64 => 1e-200,
        Precision::F32 => 1e-30,
    };
    for n2 in [1.0, 1e-8] {
        let (n2, w) = (D::variable(at::<S>(n2), 0), D::constant(at::<S>(tiny)));
        let (got, want) = (log_ratio(n2, w), exact_r(n2, w));
        assert_eq!(
            (bits(got.v), bits(got.d[0])),
            (bits(want.v), bits(want.d[0])),
            "n2 = {}, w = {tiny:e}",
            n2.v.value_f64()
        );
        assert!(got.v.value_f64().is_finite());
    }
}

#[test]
fn log_ratio_takes_the_series_iff_w_is_positive_and_s_is_below_the_switch_f64() {
    log_ratio_takes_the_series_iff_w_is_positive_and_s_is_below_the_switch::<f64>();
}

#[test]
fn log_ratio_takes_the_series_iff_w_is_positive_and_s_is_below_the_switch_f32() {
    log_ratio_takes_the_series_iff_w_is_positive_and_s_is_below_the_switch::<f32>();
}

/// The two arms are one function: they agree to far below the accuracy of the exact arm where both
/// are good, in value and derivative (a wrong formula or a wrong series does not). `tol` is ten
/// times the largest disagreement measured, the exact arm's own error: 4.9e-11 at `f64`, 1.2e-4 at
/// `f32`. `r`'s series converges for `n²/w² < 1` only, and the others' for every `z` the eight
/// terms reach. A dropped top term is seen at `f64` alone: at `f32` the eighth term changes no bit
/// of any series arm for `z <= 1`.
fn the_arms_agree_where_both_are_good<S: Real + Into<f64>>(zs: [f64; 2], tol: f64) {
    for (i, name) in NAMES.iter().enumerate() {
        for z in if i == 7 { [0.005, 0.02] } else { zs } {
            let (exact, series) = arms(i, D::variable(at::<S>(z), 0), 8);
            for (e, s) in [(exact.v, series.v), (exact.d[0], series.d[0])] {
                let (e, s) = (e.value_f64(), s.value_f64());
                assert!(((e - s) / s).abs() <= tol, "{name} at {z}: {e} vs {s}");
            }
        }
    }
}

#[test]
fn the_arms_agree_where_both_are_good_f64() {
    the_arms_agree_where_both_are_good::<f64>([0.3, 1.0], 5e-10);
}

#[test]
fn the_arms_agree_where_both_are_good_f32() {
    the_arms_agree_where_both_are_good::<f32>([1.0, 2.0], 1.2e-3);
}

/// The bits of `x` at its own precision.
fn pattern<S: Real>(x: S) -> u64 {
    match S::PRECISION {
        Precision::F64 => x.value_f64().to_bits(),
        Precision::F32 => u64::from((x.value_f64() as f32).to_bits()),
    }
}

/// An exact arm and its name.
type Named<S> = (&'static str, fn(S) -> S);

/// The operand order of the exact arms (`docs/maths/coefficients.md` CO.6) is pinned here, where
/// `cargo nextest run -p helicoid` reaches it: `b`, `c`, `d`, `e` at `z = 0.5` and `2`, whose `θ̂²`
/// differs from `z` in the last bit, are the seeded kernels' bits (checked against them once, and at
/// every corpus record by `xtask`'s `the_shipped_arms_are_the_seeded_arms_bit_for_bit`).
fn the_exact_arms_keep_their_operand_order<S: Real>(want: [[u64; 2]; 4]) {
    let arms: [Named<S>; 4] = [
        ("b", exact_b),
        ("c", exact_c),
        ("d", exact_d),
        ("e", exact_e),
    ];
    for ((name, arm), want) in arms.into_iter().zip(want) {
        for (z, want) in [0.5, 2.0].into_iter().zip(want) {
            assert_eq!(pattern(arm(at::<S>(z))), want, "{name} at {z}");
        }
    }
}

#[test]
fn the_exact_arms_keep_their_operand_order_f64() {
    the_exact_arms_keep_their_operand_order::<f64>([
        [0x3fc4_ce6a_066c_0050, 0x3fc3_4c7f_360a_49ac],
        [0x3fb5_8364_a25d_38df, 0x3fb6_1480_c86b_8717],
        [0x3fa4_fb1e_8b34_4860, 0x3fa3_f5f6_8684_70b4],
        [0x3f80_aa1e_4aa8_9f22, 0x3f7f_03c7_2b08_aaec],
    ]);
}

#[test]
fn the_exact_arms_keep_their_operand_order_f32() {
    the_exact_arms_keep_their_operand_order::<f32>([
        [0x3e26_7350, 0x3e1a_63f8],
        [0x3dac_1b21, 0x3db0_a405],
        [0x3d27_d910, 0x3d1f_afb8],
        [0x3c05_51ed, 0x3bf8_1e37],
    ]);
}

/// At `z = 0` the exact arms are `0/0` and the series arm answers: `k`, `a`, `b`, `c`, `d`, `e`,
/// `cos(θ/2)` and `r` are `1/2, 1/2, 1/6, 1/12, 1/24, 1/120, 1, 2` there (`docs/maths/coefficients.md`
/// CO.2, CO.3), each the correctly rounded quotient.
fn the_series_answers_at_zero<S: Real>() {
    let inv = |n: f64| S::one() / S::lit(n);
    let want = [
        inv(2.0),
        inv(2.0),
        inv(6.0),
        inv(12.0),
        inv(24.0),
        inv(120.0),
        S::one(),
        S::lit(2.0),
    ];
    let got = groups(S::zero(), S::one());
    for (i, w) in want
        .into_iter()
        .chain([inv(6.0), inv(6.0), inv(24.0)])
        .enumerate()
    {
        assert_eq!(bits(got[i]), bits(w), "{}", NAMES[OF[i]]);
    }
}

#[test]
fn the_series_answers_at_zero_f64() {
    the_series_answers_at_zero::<f64>();
}

#[test]
fn the_series_answers_at_zero_f32() {
    the_series_answers_at_zero::<f32>();
}

/// `docs/maths/coefficients.md` CO.12: at a switch the arms differ by at most the sum of their
/// errors there, in the value and in the derivative through `Dual`. The jump is taken relative to
/// the exact arm's value and the errors to the true one, so the plain sum can be exceeded, by
/// `E_x u` of itself: the bound is `(E_x + E_s)/(1 - E_x u)`, `E` in units of `u`, and a few
/// roundings of this test's own. Not `NUMERICS.md` §4's wording, that the jump is at most the
/// recorded error of the coefficient, an arm's alone (0015 (draft) NU.4).
///
/// **Both errors are measured at the switch, against a reference at the switch.** They used to be
/// the sample `conformance/sweeps/thresholds.csv` records — each arm's larger error at the two
/// corpus records bracketing the switch — and `0039` measured what that costs: at `d`'s lifted
/// switch the jump read 22.104 `u` against a recorded right-hand side of 6.3, while at 60 digits
/// CO.12 *held exactly* there, the arms' true errors being 19.178 and 2.926 and summing to 22.104.
/// The kernel was right and the test's right-hand side was 3.5x low. No density of corpus records
/// repairs it, because the exact arm's error is a sawtooth that swings 195x over 0.8% of `θ`.
///
/// So the reference is `conformance/corpus/coeff_switch_ref.jsonl`, the true value and `d/dz` at
/// every point of `PHASE1.md` §6's grid — hence at every switch the sweep can return, and a
/// function of the grid alone rather than of the sweep (`0039` plan step 0).
///
/// The reference is read as one `f64`, so it carries at most half an ulp, `2^-53` relative. That
/// is `1 u` at `f64` and `2^-29 u` at `f32`, and it is **charged to the bound**, once per arm:
/// without it this test would be comparing a tight inequality against a right-hand side whose own
/// uncertainty is a per cent of it.
fn branch_continuity<S: Real + Into<f64>>(precision: &str) -> Result<(), String> {
    let u = match S::PRECISION {
        Precision::F64 => 2f64.powi(-53),
        Precision::F32 => 2f64.powi(-24),
    };
    // Half an ulp of the `f64` reference, in units of this precision's `u`: `1` at `f64`, nothing
    // at `f32`. Charged once per arm, because each arm's error is measured against it.
    let reference_u = 2f64.powi(-53) / u;
    let bound = |ex: f64, es: f64| {
        (ex + es + 2.0 * reference_u) / (1.0 - ex * u) * (1.0 + 8.0 * f64::EPSILON)
    };
    for (i, (below, _, terms)) in chosen::<S>().into_iter().enumerate() {
        let (exact, series) = arms(i, D::variable(at::<S>(below), 0), terms);
        let jump = |e: S, s: S| {
            let (e, s) = (e.value_f64(), s.value_f64());
            ((e - s) / e).abs() / u
        };
        let (value, deriv) = (jump(exact.v, series.v), jump(exact.d[0], series.d[0]));
        // Each arm's error at the switch, against the reference there. The difference of two
        // nearby `f64`s is exact (Sterbenz), so the only inexactness is the reference's own.
        let (true_v, true_d) = reference(NAMES[i], precision, at::<S>(below).value_f64())?;
        let err = |got: S, truth: f64| ((got.value_f64() - truth) / truth).abs() / u;
        let re = (err(exact.v, true_v), err(exact.d[0], true_d));
        let rs = (err(series.v, true_v), err(series.d[0], true_d));
        let (max_value, max_deriv) = (bound(re.0, rs.0), bound(re.1, rs.1));
        let name = NAMES[i];
        assert!(
            value <= max_value,
            "{name} {precision}: value jump {value} u > {max_value} u"
        );
        assert!(
            deriv <= max_deriv,
            "{name} {precision}: derivative jump {deriv} u > {max_deriv} u"
        );
    }
    Ok(())
}

#[test]
fn branch_continuity_f64() -> Result<(), String> {
    branch_continuity::<f64>("f64")
}

#[test]
fn branch_continuity_f32() -> Result<(), String> {
    branch_continuity::<f32>("f32")
}

/// What a scalar did since the last [`counted`]: the operations with a non-finite result and the
/// calls of each transcendental.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Counts {
    nonfinite: usize,
    sqrt: usize,
    cbrt: usize,
    sin_cos: usize,
    /// `Real::sin` separately from `sin_cos`: it is the cheaper call (`0052`), so a group that
    /// moved from one to the other has changed its cost and the pinned rows below should say so.
    sin: usize,
    /// `Real::cos` and `Real::acos`, each its own column for `sin`'s reason: `cos` is cheaper than
    /// `sin_cos` and `acos` than the `atan2(sqrt(..), ..)` it replaced by 2.63x (`0022`), so a
    /// group that swapped one for the other changed its cost. Folding them into `sin` and `atan2` —
    /// which this scalar did for one commit — makes the instrument blind to exactly the
    /// substitution `0053` performs. The coefficient kernel calls neither, which
    /// [`a_group_runs_each_exact_arm_once`]'s rows assert by holding them at zero: D5 forbids `acos`
    /// on any rotation path and lint check 8 now enforces it.
    cos: usize,
    acos: usize,
    atan2: usize,
}

thread_local!(static COUNTS: Cell<Counts> = const {
    Cell::new(Counts { nonfinite: 0, sqrt: 0, cbrt: 0, sin_cos: 0, sin: 0, cos: 0, acos: 0, atan2: 0 })
});

fn tally(f: impl FnOnce(&mut Counts)) {
    let mut c = COUNTS.get();
    f(&mut c);
    COUNTS.set(c);
}

/// `f`'s result and what it did.
fn counted<T>(f: impl FnOnce() -> T) -> (T, Counts) {
    COUNTS.set(Counts::default());
    let out = f();
    (out, COUNTS.get())
}

/// An `f64` that counts, at the precision `F32` names (its tables, not its arithmetic), under the
/// mask `M`.
#[derive(Clone, Copy)]
struct Lane<const F32: bool, M>(f64, PhantomData<M>);

/// A lane mask: both arms are evaluated and blended (`docs/PHASE2.md` §2).
type Wide<const F32: bool> = Lane<F32, Both>;
/// A scalar mask: one arm, as `f64` and `f32` do.
type Narrow<const F32: bool> = Lane<F32, bool>;

impl<const F32: bool, M> Lane<F32, M> {
    fn new(x: f64) -> Self {
        Lane(x, PhantomData)
    }

    /// `x`, counted when it is not finite.
    fn note(x: f64) -> Self {
        if !x.is_finite() {
            tally(|c| c.nonfinite += 1);
        }
        Self::new(x)
    }
}

#[derive(Clone, Copy)]
struct Both(bool);

impl From<bool> for Both {
    fn from(b: bool) -> Self {
        Both(b)
    }
}

impl Mask for Both {
    fn and(self, o: Self) -> Self {
        Both(self.0 & o.0)
    }
    fn or(self, o: Self) -> Self {
        Both(self.0 | o.0)
    }
    fn not(self) -> Self {
        Both(!self.0)
    }
    fn all(self) -> bool {
        self.0
    }
    fn any(self) -> bool {
        self.0
    }
    fn decide<T>(
        self,
        t: impl FnOnce() -> T,
        f: impl FnOnce() -> T,
        blend: impl FnOnce(Self, T, T) -> T,
    ) -> T {
        let (on, off) = (t(), f());
        blend(self, on, off)
    }
}

macro_rules! lane_op {
    ($($tr:ident $f:ident $op:tt;)*) => {$(
        impl<const F32: bool, M: Mask> $tr for Lane<F32, M> {
            type Output = Self;
            fn $f(self, o: Self) -> Self {
                Self::note(self.0 $op o.0)
            }
        }
    )*};
}

lane_op! { Add add +; Sub sub -; Mul mul *; Div div /; }

impl<const F32: bool, M: Mask> Neg for Lane<F32, M> {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(-self.0)
    }
}

impl<const F32: bool, M: Mask + From<bool> + 'static> Real for Lane<F32, M> {
    type Mask = M;
    const PRECISION: Precision = if F32 { Precision::F32 } else { Precision::F64 };
    fn lit(x: f64) -> Self {
        Self::new(x)
    }
    fn zero() -> Self {
        Self::new(0.0)
    }
    fn one() -> Self {
        Self::new(1.0)
    }
    fn lt(self, rhs: Self) -> M {
        M::from(self.0 < rhs.0)
    }
    fn le(self, rhs: Self) -> M {
        M::from(self.0 <= rhs.0)
    }
    fn select(m: M, t: Self, f: Self) -> Self {
        if m.all() {
            t
        } else {
            f
        }
    }
    fn sqrt(self) -> Self {
        tally(|c| c.sqrt += 1);
        Self::note(<f64 as Real>::sqrt(self.0))
    }
    fn cbrt(self) -> Self {
        tally(|c| c.cbrt += 1);
        Self::note(<f64 as Real>::cbrt(self.0))
    }
    fn sin_cos(self) -> (Self, Self) {
        tally(|c| c.sin_cos += 1);
        let (s, c) = <f64 as Real>::sin_cos(self.0);
        (Self::note(s), Self::note(c))
    }
    fn sin(self) -> Self {
        tally(|c| c.sin += 1);
        Self::note(<f64 as Real>::sin(self.0))
    }
    fn cos(self) -> Self {
        tally(|c| c.cos += 1);
        Self::note(<f64 as Real>::cos(self.0))
    }
    fn acos(self) -> Self {
        tally(|c| c.acos += 1);
        Self::note(<f64 as Real>::acos(self.0))
    }
    // Untallied: no coefficient group calls `exp` or `exp_m1` (`0068`).
    fn exp(self) -> Self {
        Self::note(<f64 as Real>::exp(self.0))
    }
    fn exp_m1(self) -> Self {
        Self::note(<f64 as Real>::exp_m1(self.0))
    }
    fn atan2(self, x: Self) -> Self {
        tally(|c| c.atan2 += 1);
        Self::note(helicoid_linalg::math::atan2(self.0, x.0))
    }
    fn abs(self) -> Self {
        Self::new(<f64 as Real>::abs(self.0))
    }
    fn copysign(self, s: Self) -> Self {
        Self::new(<f64 as Real>::copysign(self.0, s.0))
    }
    fn value_f64(self) -> f64 {
        self.0
    }
}

/// The generated switches of `F32`'s precision.
fn table<const F32: bool>() -> [(f64, u64, usize); 8] {
    if F32 {
        chosen::<f32>()
    } else {
        chosen::<f64>()
    }
}

/// A lane evaluates every arm of every group: none may see a non-finite operation, in value or
/// derivative, at `θ² = 0`, subnormal, tiny, at each switch or above (`0003` item 3).
fn a_lane_that_evaluates_both_arms_sees_no_non_finite_operation<const F32: bool>() {
    type L<const F32: bool> = D<Wide<F32>>;
    let one = L::<F32>::one();
    let mut zs: Vec<f64> = vec![
        0.0, 5e-324, 1e-310, 1e-40, 1e-30, 1e-16, 1e-8, 0.3, 1.0, 6.0, 39.0,
    ];
    zs.extend(
        table::<F32>()
            .iter()
            .flat_map(|&(below, ..)| [below * 0.999, below, below * 1.001]),
    );
    for z in zs {
        let z = L::<F32>::variable(Lane::new(z), 0);
        let (out, c) = counted(|| groups(z, one));
        assert_eq!(c.nonfinite, 0, "a non-finite operation at z = {}", z.v.0);
        assert!(
            out.iter()
                .all(|c| c.v.0.is_finite() && c.d[0].0.is_finite()),
            "z = {}",
            z.v.0
        );
    }
    // `r` at every sign of `w`, `n²` from zero to subnormal, `w = 0` included (`CO.16(d)`), and `w`
    // small enough that `w²` is a small normal number (`1e-100`): the divisor of `s` is `w²` there.
    for (n2, w) in [
        (0.0, 1.0),
        (5e-324, 1.0),
        (1.0, 0.0),
        (1e-4, 0.5),
        (1e-6, -1.0),
        (1e-30, 1e-3),
        (1.0, 1e-100),
    ] {
        let (r, c) = counted(|| {
            log_ratio(
                L::<F32>::variable(Lane::new(n2), 0),
                L::<F32>::constant(Lane::new(w)),
            )
        });
        assert_eq!(c.nonfinite, 0, "r at ({n2}, {w})");
        assert!(
            r.v.0.is_finite() && r.d[0].0.is_finite(),
            "r at ({n2}, {w})"
        );
    }
    // The detector sees what it should: every exact arm is not finite at `z = 0`.
    for (i, name) in NAMES.iter().enumerate() {
        let (_, c) = counted(|| arms(i, L::<F32>::variable(Lane::new(0.0), 0), 1));
        assert!(c.nonfinite > 0, "{name}: the exact arm at 0 is finite");
    }
}

#[test]
fn a_lane_that_evaluates_both_arms_sees_no_non_finite_operation_f64() {
    a_lane_that_evaluates_both_arms_sees_no_non_finite_operation::<false>();
}

#[test]
fn a_lane_that_evaluates_both_arms_sees_no_non_finite_operation_f32() {
    a_lane_that_evaluates_both_arms_sees_no_non_finite_operation::<true>();
}

/// Each group's `(sqrt, sin_cos, sin, cos, acos, atan2)` calls, in the order `exp`, `jr`, `jr_inv`,
/// `q`, `gamma2`, `log`, one call each under a scalar mask, at `z` (`n²` for `log`, at `w = 1`).
///
/// Each cheaper call is a column of its own because it *is* cheaper -- `sin` 3.84 ns against
/// `sin_cos`'s 5.17 (`0052`), `acos` 2.63x under the `atan2(sqrt(..), ..)` it replaced (`0022`) --
/// so a group that moved a call between them changed its cost and folding them would hide it. The
/// `cos` and `acos` columns are expected to stay **zero** here: the kernel wants neither, and D5
/// forbids `acos` on a rotation path at all (lint check 8).
fn calls<const F32: bool>(z: f64) -> [(usize, usize, usize, usize, usize, usize); 6] {
    let (z, w) = (Narrow::<F32>::new(z), Narrow::<F32>::one());
    [
        counted(|| exp_coeffs(z)).1,
        counted(|| jr_coeffs(z)).1,
        counted(|| jr_inv_coeff(z)).1,
        counted(|| q_coeffs(z)).1,
        counted(|| gamma2_coeffs(z)).1,
        counted(|| log_ratio(z, w)).1,
    ]
    .map(|c| (c.sqrt, c.sin_cos, c.sin, c.cos, c.acos, c.atan2))
}

/// The coefficients of each group of `calls`, as indices of `NAMES`.
const MEMBERS: [&[usize]; 6] = [&[0, 6], &[1, 2], &[3], &[2, 4, 5], &[2, 4], &[7]];

/// While every member is on its series arm no exact arm runs: no `sqrt`, `sin_cos` or `atan2`,
/// at `θ² = 0` and below the smallest switch of the group.
fn a_group_below_its_smallest_switch_runs_no_exact_arm<const F32: bool>() {
    let table = table::<F32>();
    for (members, g) in MEMBERS.iter().zip(0..) {
        let least = members
            .iter()
            .map(|&i| table[i].0)
            .fold(f64::INFINITY, f64::min);
        for z in [0.0, 1e-30, 0.5 * least, least.next_down()] {
            assert_eq!(calls::<F32>(z)[g], (0, 0, 0, 0, 0, 0), "group {g} at {z:e}");
        }
    }
}

#[test]
fn a_group_below_its_smallest_switch_runs_no_exact_arm_f64() {
    a_group_below_its_smallest_switch_runs_no_exact_arm::<false>();
}

#[test]
fn a_group_below_its_smallest_switch_runs_no_exact_arm_f32() {
    a_group_below_its_smallest_switch_runs_no_exact_arm::<true>();
}

/// Above the switches the exact arms of a group run once and share what they can: `Exp` one `sqrt` and
/// one `sin_cos` (`NUMERICS.md` §3.1) from `cos θ/2`'s switch up, `b` and `e` one `sin_cos` of `θ`.
///
/// **Every group now takes one `sqrt`.** `jr` took two until `exact_a_b` shared `θ` between `a`
/// and `b` — this counting scalar is what measured it, and the row below is the regression test:
/// `(2, …)` would say the sharing was lost. Its two sines stay two, because `sin θ` from
/// `sin(θ/2)` is a rounding change and owes a measurement (`0006`).
///
/// **`jr` pays no `sin_cos` at all and `q` pays one** (`0052`): both of `jr`'s sines discard their
/// cosine and so do `exact_a_b`'s and `d_from`'s, so they are `Real::sin`. `(1, 2, 0, 0)` for `jr`
/// would say that regressed — a `sin_cos` where a `sin` will do is a cosine kernel nobody reads.
fn a_group_runs_each_exact_arm_once<const F32: bool>() {
    // (sqrt, sin_cos, sin, atan2) of `exp`, `jr`, `jr_inv`, `q`, `gamma2`, `log`. `gamma2` is `jr`'s
    // two sines: `b`'s `sin θ` and `d`'s `sin(θ/2)`, neither cosine read.
    let above = [
        (1, 1, 0, 0, 0, 0),
        (1, 0, 2, 0, 0, 0),
        (1, 1, 0, 0, 0, 0),
        (1, 1, 1, 0, 0, 0),
        (1, 0, 2, 0, 0, 0),
        (1, 0, 0, 0, 0, 1),
    ];
    // **Read from the table, not typed.** `0039` lifted the sweep's grid to span the domain and
    // the switches moved from `z <= 1` to within a few per cent of `π²`, which turned three typed
    // `z` here into series-arm samples testing nothing. The largest switch plus the top of
    // `NUMERICS.md` §12's domain are where every exact arm runs, whatever the sweep chooses next.
    let most = table::<F32>()
        .iter()
        .map(|&(switch, _, _)| switch)
        .fold(0.0_f64, f64::max);
    let domain = core::f64::consts::PI * core::f64::consts::PI;
    assert!(
        most < domain,
        "a switch at or above the domain bound: {most:e}"
    );
    // Strictly above: the kernel's comparison is `z < below`, so the switch itself is the series
    // arm's last point.
    for z in [most.next_up(), 0.5 * (most + domain), domain] {
        assert_eq!(calls::<F32>(z), above, "z = {z:e}");
    }
    // **A group pays for the member that is exact, and no more.** Between a group's smallest and
    // largest member switch some members are exact and some are not, and the count there is what
    // says the sharing holds: `exp` takes `cos θ/2`'s one `sqrt` and `sin_cos` while `k` is still
    // a series, and `jr` and `q` take their second sine for one member — a `sin` now, for the
    // discarded cosine `0052` names.
    //
    // The `z` is the midpoint of the group's own member switches, **read from the table rather
    // than typed**: `0039` lifted the sweep's grid to span the domain, every switch moved from
    // `z <= 1` to within a few per cent of `π²`, and the three typed `z` that used to be here had
    // become samples of the series arm, asserting nothing. A group whose members share one switch
    // has no such window and is skipped — which `b` and `d` now do at both precisions.
    let t = table::<F32>();
    for (g, want) in [
        (0, (1, 1, 0, 0, 0, 0)),
        (1, (1, 0, 2, 0, 0, 0)),
        (3, (1, 1, 1, 0, 0, 0)),
        (4, (1, 0, 2, 0, 0, 0)),
    ] {
        let of = |f: fn(f64, f64) -> f64, init| MEMBERS[g].iter().map(|&i| t[i].0).fold(init, f);
        let (lo, hi) = (of(f64::min, f64::INFINITY), of(f64::max, 0.0));
        if lo < hi {
            assert_eq!(calls::<F32>(0.5 * (lo + hi))[g], want, "group {g}");
        }
    }
}

#[test]
fn a_group_runs_each_exact_arm_once_f64() {
    a_group_runs_each_exact_arm_once::<false>();
}

#[test]
fn a_group_runs_each_exact_arm_once_f32() {
    a_group_runs_each_exact_arm_once::<true>();
}

/// `gamma2_coeffs` is `q_coeffs`' `(b, d)` to the bit, value and derivative, at every sample: the
/// same arms and the same short prefix (`d`'s second switch is the smallest of both groups), and
/// `sin θ` for `sin_cos(θ).0`, which `0052` measured identical. A second evaluation of the same
/// numbers would otherwise be free to drift from the one `SEn3::jr` is scored on.
fn gamma2_coeffs_are_q_coeffs_to_the_bit<S: Real + Into<f64>>() {
    for z in samples::<S>() {
        let z = D::variable(z, 0);
        let ((b, d), (b_q, d_q, _)) = (gamma2_coeffs(z), q_coeffs(z));
        let bits = |x: D<S>| (bits(x.v), bits(x.d[0]));
        assert_eq!(bits(b), bits(b_q), "b at {}", z.v.value_f64());
        assert_eq!(bits(d), bits(d_q), "d at {}", z.v.value_f64());
    }
}

#[test]
fn gamma2_coeffs_are_q_coeffs_to_the_bit_f64() {
    gamma2_coeffs_are_q_coeffs_to_the_bit::<f64>();
}

#[test]
fn gamma2_coeffs_are_q_coeffs_to_the_bit_f32() {
    gamma2_coeffs_are_q_coeffs_to_the_bit::<f32>();
}

#[cfg(debug_assertions)]
#[test]
#[should_panic(expected = "the branch variable is negative")]
fn a_negative_branch_variable_is_refused_in_debug() {
    let _ = exp_coeffs(-1.0_f64);
}

/// A NaN branch variable is **not** refused: the assert catches a sign error upstream, and `θ²`
/// NaN is a NaN tangent, whose coefficients are NaN — the answer a value function owes, not a
/// panic. `laws::dual_value_is_plain_value` reaches this through `SO3::exp` over `f64::ANY`.
#[test]
fn a_nan_branch_variable_is_answered_with_nan_not_a_panic() {
    let (k, cos_half) = exp_coeffs(f64::NAN);
    assert!(k.is_nan() && cos_half.is_nan());
    let (a, b) = jr_coeffs(f64::NAN);
    assert!(a.is_nan() && b.is_nan());
    assert!(jr_inv_coeff(f64::NAN).is_nan());
    assert!(log_ratio(f64::NAN, 1.0).is_nan());
}

/// `sinc`'s value is the group's `2k cos(θ/2)` to the bit (`0062` decision 2): the `Dual`
/// evaluation changes no value lane.
fn sinc_is_two_k_cos_half_at<S: Real>() {
    for z in samples::<S>() {
        let (k, cos_half) = exp_coeffs(z);
        let want = S::lit(2.0) * k * cos_half;
        assert_eq!(bits(super::sinc(z).0), bits(want), "z = {}", z.value_f64());
    }
}

#[test]
fn sinc_is_two_k_cos_half() {
    sinc_is_two_k_cos_half_at::<f64>();
    sinc_is_two_k_cos_half_at::<f32>();
}

/// `sinc_value` is `sinc`'s value to the bit at every sample (`0062` decision 1): the same product
/// in the same order, on plain `S` rather than on the `Dual` value lane.
fn sinc_value_is_sincs_value_at<S: Real>() {
    for z in samples::<S>() {
        assert_eq!(
            bits(super::sinc_value(z)),
            bits(super::sinc(z).0),
            "z = {}",
            z.value_f64()
        );
    }
}

#[test]
fn sinc_value_is_sincs_value() {
    sinc_value_is_sincs_value_at::<f64>();
    sinc_value_is_sincs_value_at::<f32>();
}

/// The derivative is lane 0 of `exp_coeffs` on `Dual<S, 1>` seeded at `z` (`0062` decision 3), and
/// it agrees with the closed form `(b − a)/2` of `jr_coeffs` within `16u` relative on
/// `θ² ∈ [1e-6, 9.8)`, where `b − a` is in `[-1/3, -0.1014]` and neither form cancels.
fn sinc_derivative_is_the_dual_lane_at<S: Real>() {
    let u = match S::PRECISION {
        Precision::F64 => f64::EPSILON / 2.0,
        Precision::F32 => f64::from(f32::EPSILON) / 2.0,
    };
    for z in samples::<S>() {
        let (k, cos_half) = exp_coeffs(D::<S>::variable(z, 0));
        let want = (D::lit(2.0) * k * cos_half).d[0];
        let d = super::sinc(z).1;
        assert_eq!(bits(d), bits(want), "z = {}", z.value_f64());
        let zf = z.value_f64();
        if (1e-6..9.8).contains(&zf) {
            let (a, b) = jr_coeffs(z);
            let closed = ((b - a) / S::lit(2.0)).value_f64();
            let rel = (d.value_f64() - closed).abs() / closed.abs();
            assert!(rel <= 16.0 * u, "z = {zf}: {} vs {closed}", d.value_f64());
        }
    }
}

#[test]
fn sinc_derivative_is_the_dual_lane() {
    sinc_derivative_is_the_dual_lane_at::<f64>();
    sinc_derivative_is_the_dual_lane_at::<f32>();
}

/// At `θ = 0` both outputs are the series' leading terms: `α = 1` exactly, `dα/dz = -1/6`.
#[test]
fn sinc_at_zero_is_one_and_minus_a_sixth() {
    let (v, d) = super::sinc(0.0_f64);
    assert_eq!(v.to_bits(), 1.0_f64.to_bits());
    assert_eq!(d.to_bits(), (-1.0_f64 / 6.0).to_bits());
    let (v, d) = super::sinc(0.0_f32);
    assert_eq!(v.to_bits(), 1.0_f32.to_bits());
    assert_eq!(d.to_bits(), (-1.0_f32 / 6.0).to_bits());
}

/// `0087`: `Real::round_from_f64`'s provided body, which a lane outside `helicoid-linalg` gets,
/// rounds at the lane's precision: `1 + 2^-24` is a binary32 tie, so `1` at `f32`, itself at `f64`.
#[test]
fn the_provided_round_from_f64_rounds_at_the_lane_s_precision() {
    let x = 1.0 + f64::from(f32::EPSILON) / 2.0;
    assert_eq!(
        Lane::<true, bool>::round_from_f64(x).0.to_bits(),
        1.0_f64.to_bits()
    );
    assert_eq!(
        Lane::<false, bool>::round_from_f64(x).0.to_bits(),
        x.to_bits()
    );
}

/// `jr_coeffs_sinc`'s `(a, b)` are `jr_coeffs`' to the bit, its `far` is `b`'s own switch, and there
/// its `sin θ/θ` is the one `b`'s closed arm formed `b = (1 − sin θ/θ)/θ²` from (`0089`).
fn jr_coeffs_sinc_is_b_s_own<S: Real<Mask = bool>>() {
    let (below, ..) = chosen::<S>()[2];
    for z in samples::<S>() {
        let (a, b, sinc, far) = jr_coeffs_sinc(z);
        let (a0, b0) = jr_coeffs(z);
        assert_eq!(
            (bits(a), bits(b)),
            (bits(a0), bits(b0)),
            "{:e}",
            z.value_f64()
        );
        assert_eq!(far, !z.lt(S::lit(below)), "{:e}", z.value_f64());
        if far {
            let th = z.sqrt();
            let want = th.sin() / th;
            let b_want = (S::one() - want) / z;
            assert_eq!(
                (bits(sinc), bits(b)),
                (bits(want), bits(b_want)),
                "{:e}",
                z.value_f64()
            );
        }
    }
}

#[test]
fn jr_coeffs_sinc_is_b_s_own_f64() {
    jr_coeffs_sinc_is_b_s_own::<f64>();
}

#[test]
fn jr_coeffs_sinc_is_b_s_own_f32() {
    jr_coeffs_sinc_is_b_s_own::<f32>();
}

/// `log_ratio_scale` is `r u` (`0090`, `0106`): within `tol` of `r u` rounded twice, in value
/// and derivative, that rounding and the series' correction being of that size; and
/// a `−1` sign negates it to the bit. The tail Horner starts at the series' second term, so this also
/// fails if `R`'s first term is not 1. `n²` is `u`'s own, as `log_ratio_scale` forms it.
fn log_ratio_scale_is_r_u<S: Real<Mask = bool> + Into<f64>>(tol: f64) {
    let (below, _, _) = chosen::<S>()[7];
    let dir: (f64, f64, f64) = (0.6, -0.3, 1e-3);
    let unit = ((dir.0 * dir.0 + dir.1 * dir.1) + dir.2 * dir.2).sqrt();
    // Either side of `compensated_from`, `n = 2⁻⁴⁵⁰` (`f64`) and `2⁻³⁸` (`f32`), and below it.
    let floor = match S::PRECISION {
        Precision::F64 => [-898, -902, -1000],
        Precision::F32 => [-74, -78, -90],
    };
    let grid = [
        1e-30, 1e-14, 1e-8, 1e-6, 1e-4, 1e-3, 0.01, 0.05, 0.2, 0.5, 0.99,
    ];
    for &w in &[1.0, 0.999_999_9, 0.99, 0.9, 0.7, 0.5, 0.05, 0.0, -0.5, -1.0] {
        // No `n² = 0`: `u = 0` there, and a zero's derivative carries no sign worth pinning.
        for n2 in grid.into_iter().chain(floor.map(|e| 2f64.powi(e))) {
            let k = n2.sqrt() / unit;
            let v = (
                D::variable(at::<S>(k * dir.0), 0),
                D::constant(at::<S>(k * dir.1)),
                D::constant(at::<S>(k * dir.2)),
            );
            let w = D::constant(at::<S>(w));
            let n2 = (v.0 * v.0 + v.1 * v.1) + v.2 * v.2;
            let small = S::zero()
                .lt(w.v)
                .and((n2.v / (w.v * w.v)).lt(S::lit(below)));
            // The exact arm's error terms vanish to first order, so their derivatives are rounding
            // noise: 23.5 (`f64`) and 27.7 (`f32`) units of `tol/3` on this grid.
            let d_tol = if small { tol } else { 12.0 * tol };
            let got = log_ratio_scale(w, D::one(), v);
            let r = log_ratio(n2, w);
            let want = (r * v.0, r * v.1, r * v.2);
            let at = (n2.v.value_f64(), w.v.value_f64());
            let neg = log_ratio_scale(w, -D::one(), v);
            for (g, n) in [(got.0, neg.0), (got.1, neg.1), (got.2, neg.2)] {
                assert_eq!(
                    (bits(g.v), bits(g.d[0])),
                    (bits(-n.v), bits(-n.d[0])),
                    "{at:?}"
                );
            }
            for (g, e) in [(got.0, want.0), (got.1, want.1), (got.2, want.2)] {
                for (x, y, tol) in [(g.v, e.v, tol), (g.d[0], e.d[0], d_tol)] {
                    let (x, y) = (x.value_f64(), y.value_f64());
                    assert!(
                        (x - y).abs() <= tol * y.abs(),
                        "{at:?}: {x:e} against {y:e}"
                    );
                }
            }
        }
    }
}

/// `log_ratio_scale`'s exact arm keeps a zero component's sign, as `r · u` does, so `Log` of the
/// conjugate is `−Log` to the bit there too.
fn log_ratio_scale_keeps_signed_zeros<S: Real<Mask = bool>>() {
    let mut exact = 0;
    for &w in &[0.99, 0.5, 0.05, 0.0, -0.5, -1.0] {
        for &n2 in &[1e-30, 1e-8, 1e-3, 0.2, 0.99] {
            let v = (
                -S::zero(),
                at::<S>(n2.sqrt() * 0.6),
                at::<S>(n2.sqrt() * 0.8),
            );
            if !super::kernel::log_ratio_takes_exact_arm((v.1 * v.1) + v.2 * v.2, at::<S>(w)) {
                continue;
            }
            exact += 1;
            for sign in [S::one(), -S::one()] {
                let got = log_ratio_scale(at::<S>(w), sign, v).0;
                assert_eq!(bits(got), bits(sign * v.0), "w {w}, n2 {n2}");
            }
        }
    }
    assert!(exact > 10, "{exact} exact-arm points");
}

#[test]
fn log_ratio_scale_keeps_signed_zeros_f64() {
    log_ratio_scale_keeps_signed_zeros::<f64>();
}

#[test]
fn log_ratio_scale_keeps_signed_zeros_f32() {
    log_ratio_scale_keeps_signed_zeros::<f32>();
}

#[test]
fn log_ratio_scale_is_r_u_f64() {
    log_ratio_scale_is_r_u::<f64>(3.0 * f64::EPSILON);
}

#[test]
fn log_ratio_scale_is_r_u_f32() {
    log_ratio_scale_is_r_u::<f32>(3.0 * f64::from(f32::EPSILON));
}

/// `q_five_coeffs`' `b − 2d` (`0097`, draft): on `b`'s exact arm it is `(2a − sin θ/θ)/z`, within
/// `4u` of `(2 − 2 cos θ − θ sin θ)/θ⁴`, which does not cancel there; below it, `b − 2d` itself.
/// `a` and `b` are `jr_coeffs`', and `e` is `q_coeffs`', to the bit.
#[test]
fn q_five_coeffs_forms_b_minus_2d_without_the_cancellation() {
    let u = f64::EPSILON / 2.0;
    let mut theta = 1e-6_f64;
    while theta < core::f64::consts::PI {
        let z = theta * theta;
        let ([a, b, t, e], _, far) = super::q_five_coeffs(z);
        let (ja, jb) = jr_coeffs(z);
        let (qb, d, qe) = q_coeffs(z);
        assert_eq!(
            [a, b, e].map(f64::to_bits),
            [ja, jb, qe].map(f64::to_bits),
            "theta {theta}"
        );
        assert_eq!(qb.to_bits(), b.to_bits(), "theta {theta}");
        if far {
            let want = ((2.0 - 2.0 * theta.cos()) - theta * theta.sin()) / (z * z);
            assert!(
                (t - want).abs() <= 4.0 * u * want,
                "theta {theta}: {t} against {want}"
            );
        } else {
            assert_eq!(t.to_bits(), (b - (d + d)).to_bits(), "theta {theta}");
        }
        theta *= 1.01;
    }
}

/// `exp_gamma_coeffs`' members against the groups whose bits each reproduces, value and `d/dz`
/// (`0119`): `exp_coeffs`' `k` and `cos θ/2`, `jr_coeffs_sinc`' `a`, `b`, `sin θ/θ` and `far`,
/// `gamma2_coeffs`' `b` and `d`. `sin θ/θ` only where `far`, the one place either reads it.
fn exp_gamma_is_its_groups_at<S: Real + Into<f64>>(z: S) {
    let z = D::<S>::variable(z, 0);
    let c = exp_gamma_coeffs(z);
    let (k, cos_half) = exp_coeffs(z);
    let (ck, cc, c) = (c.k, c.cos_half, c.gamma);
    let (a, b1, sinc, far) = jr_coeffs_sinc(z);
    let (b2, d) = gamma2_coeffs(z);
    let lanes = |x: D<S>| (bits(x.v), bits(x.d[0]));
    let got = [ck, cc, c.a, c.b1, c.b2, c.d].map(lanes);
    let want = [k, cos_half, a, b1, b2, d].map(lanes);
    let at = z.v.value_f64();
    assert_eq!(got, want, "[k, cos θ/2, a, b₁, b₂, d] at z = {at:e}");
    assert_eq!(c.far.any(), far.any(), "far at z = {at:e}");
    if far.any() {
        assert_eq!(lanes(c.sinc), lanes(sinc), "sin θ/θ at z = {at:e}");
    }
}

/// Every switch and its two neighbours at `S`, `samples`, and every `stride`-th float of the band
/// where a member's arm depends on its group.
fn exp_gamma_is_its_groups<S: Real + Into<f64>>(stride: usize) -> usize {
    let (switches, (lo, hi)) = exp_gamma_switches::<S>();
    let near = |x: f64| match S::PRECISION {
        Precision::F64 => [x.next_down(), x, x.next_up()],
        Precision::F32 => {
            let x = x as f32;
            [x.next_down(), x, x.next_up()].map(f64::from)
        }
    };
    let mut n = 0;
    for z in switches.into_iter().flat_map(near).map(at::<S>) {
        exp_gamma_is_its_groups_at(z);
        n += 1;
    }
    for z in samples::<S>() {
        exp_gamma_is_its_groups_at(z);
        n += 1;
    }
    match S::PRECISION {
        Precision::F32 => {
            let (mut z, hi) = (lo as f32, hi as f32);
            while z < hi {
                exp_gamma_is_its_groups_at(at::<S>(f64::from(z)));
                n += 1;
                for _ in 0..stride {
                    z = z.next_up();
                }
            }
        }
        Precision::F64 => {
            let r = (hi / lo).powf(1.0 / (1 << 16) as f64);
            let mut z = lo;
            while z < hi {
                exp_gamma_is_its_groups_at(at::<S>(z));
                n += 1;
                z *= r;
            }
        }
    }
    n
}

#[test]
fn exp_gamma_coeffs_are_their_groups_to_the_bit_f64() {
    exp_gamma_is_its_groups::<f64>(1);
}

#[test]
fn exp_gamma_coeffs_are_their_groups_to_the_bit_f32() {
    exp_gamma_is_its_groups::<f32>(61);
}

/// Every binary32 of the band, the figure `0119` records: about a minute under `ndebug`.
#[test]
#[ignore = "measurement: every binary32 of the band `0119` records"]
#[allow(clippy::print_stdout)]
fn measure_exp_gamma_band_every_f32() {
    let n = exp_gamma_is_its_groups::<f32>(1);
    std::println!("exp_gamma_coeffs: {n} binary32 θ², every member its group's to the bit");
}

/// The band between the slots' second switches lies below every member's first switch, so
/// `grouped_as` runs no exact arm there, which is what makes its per-slot prefix a choice between
/// two series and nothing else (`0119`).
#[test]
fn exp_gamma_shorts_are_below_every_first_switch() {
    fn case<S: Real>() {
        let (switches, (_, hi)) = exp_gamma_switches::<S>();
        // `switches` pairs each member's first switch with its second.
        let first = switches
            .iter()
            .step_by(2)
            .fold(f64::INFINITY, |m, &b| m.min(b));
        assert!(hi < first, "band top {hi:e} against first switch {first:e}");
    }
    case::<f64>();
    case::<f32>();
}

/// One root, one `sin_cos` and one `sin` on the exact arm, where `exp_coeffs`, `jr_coeffs_sinc` and
/// `gamma2_coeffs` take three, one and four (`0119`); the same calls in every member's series
/// arms: none.
fn exp_gamma_calls<const F32: bool>() {
    let (switches, _) = exp_gamma_switches::<f64>();
    let past = switches.iter().fold(0.0, |m: f64, &b| m.max(b)) * 1.01;
    let z = Narrow::<F32>::new(past);
    let one = |c: Counts| (c.sqrt, c.sin_cos, c.sin, c.cos, c.atan2);
    assert_eq!(one(counted(|| exp_gamma_coeffs(z)).1), (1, 1, 1, 0, 0));
    let three = [
        one(counted(|| exp_coeffs(z)).1),
        one(counted(|| jr_coeffs_sinc(z)).1),
        one(counted(|| gamma2_coeffs(z)).1),
    ];
    assert_eq!(three, [(1, 1, 0, 0, 0), (1, 0, 2, 0, 0), (1, 0, 2, 0, 0)]);
    // At binary64 `a` leaves its series before `b`; `sin θ` is `b`'s alone, so none runs between.
    if !F32 {
        let (at, _) = exp_gamma_switches::<Narrow<F32>>();
        let (a_below, b_below) = (at[4], at[6]);
        assert!(a_below < b_below, "a {a_below:e}, b {b_below:e}");
        let z = Narrow::<F32>::new((a_below * b_below).sqrt());
        assert_eq!(one(counted(|| exp_gamma_coeffs(z)).1), (1, 1, 0, 0, 0));
    }
    let z = Narrow::<F32>::new(1e-3);
    assert_eq!(one(counted(|| exp_gamma_coeffs(z)).1), (0, 0, 0, 0, 0));
}

#[test]
fn exp_gamma_takes_one_root_and_two_sines() {
    exp_gamma_calls::<false>();
    exp_gamma_calls::<true>();
}
