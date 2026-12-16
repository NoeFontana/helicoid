//! Check: every `reference::<name>` item and `<name>_matches_reference` test cited for an
//! implemented row in `docs/NUMERICS.md` §14 resolves in tracked `.rs` files (`[twins]`).

use super::{File, Violation};

const NUMERICS_PATH: &str = "docs/NUMERICS.md";

pub(crate) fn check(files: &[File]) -> Vec<Violation> {
    let Some(numerics) = files.iter().find(|f| f.path == NUMERICS_PATH) else {
        return Vec::new();
    };
    let rs_files: Vec<&File> = files.iter().filter(|f| f.path.ends_with(".rs")).collect();
    let ref_files: Vec<&File> = rs_files
        .iter()
        .copied()
        .filter(|f| f.path == "reference.rs" || f.path.ends_with("/reference.rs"))
        .collect();

    let mut out = Vec::new();
    for (line_num, line) in section_14_rows(&numerics.text) {
        if is_unimplemented_row(line) {
            continue;
        }
        for item in extract_reference_items(line) {
            if !ref_files.iter().any(|f| defines_fn(&f.text, &item)) {
                out.push(Violation::new(
                    NUMERICS_PATH,
                    line_num,
                    format!(
                        "[twins] `reference::{item}` cited in §14 is not defined in any `reference.rs`"
                    ),
                ));
            }
        }
        for test_name in extract_reference_tests(line) {
            if !rs_files.iter().any(|f| defines_fn(&f.text, &test_name)) {
                out.push(Violation::new(
                    NUMERICS_PATH,
                    line_num,
                    format!(
                        "[twins] test `{test_name}` cited in §14 is not defined in any tracked `.rs` file"
                    ),
                ));
            }
        }
    }
    out
}

/// Table data rows (`(1-based line, row text)`) inside `## 14.` of `docs/NUMERICS.md`.
fn section_14_rows(text: &str) -> Vec<(usize, &str)> {
    let mut out = Vec::new();
    let mut in_s14 = false;
    let mut fenced = false;
    let mut table_header_seen = 0usize;

    for (idx, line) in text.lines().enumerate() {
        let trimmed = line.trim_start();
        if trimmed.starts_with("```") || trimmed.starts_with("~~~") {
            fenced = !fenced;
            continue;
        }
        if fenced {
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix("## ") {
            let heading = rest.trim_start();
            if heading.starts_with("14.") || heading == "14" {
                in_s14 = true;
                table_header_seen = 0;
                continue;
            } else if in_s14 {
                break;
            }
        }
        if !in_s14 || !trimmed.starts_with('|') {
            continue;
        }
        table_header_seen += 1;
        // Skip header row (`| Fast | Reference twin | Phase |`) and separator (`|---|---|---|`).
        if table_header_seen <= 2 {
            continue;
        }
        out.push((idx + 1, line));
    }
    out
}

fn is_unimplemented_row(row: &str) -> bool {
    let cols = split_row(row);
    let phase_col = cols.get(2).copied().unwrap_or("").trim();
    if matches!(phase_col, "" | "-" | "—" | "--") {
        return true;
    }
    let lower = row.to_lowercase();
    lower.contains("planned") || lower.contains("owed") || lower.contains("unimplemented")
}

fn split_row(row: &str) -> Vec<&str> {
    let mut cols = Vec::new();
    let bytes = row.as_bytes();
    let mut start = None;
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'\\' {
            i += 2;
            continue;
        }
        if bytes[i] == b'|' {
            if let Some(s) = start {
                cols.push(&row[s..i]);
            }
            start = Some(i + 1);
        }
        i += 1;
    }
    cols
}

/// Extract every `reference::<name>` (with `{a, b}` brace expansion and `*` wildcards) on `line`.
fn extract_reference_items(line: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut search = line;
    while let Some(at) = search.find("reference::") {
        let rest = &search[at + "reference::".len()..];
        let end = scan_pattern_end(rest);
        if end > 0 {
            for expanded in expand_braces(&rest[..end]) {
                let item = expanded.trim();
                if !item.is_empty() && !out.contains(&item.to_string()) {
                    out.push(item.to_string());
                }
            }
        }
        search = &rest[end..];
    }
    out
}

fn scan_pattern_end(s: &str) -> usize {
    let bytes = s.as_bytes();
    let mut i = 0;
    let mut in_brace = false;
    while i < bytes.len() {
        let b = bytes[i];
        if b == b'{' {
            in_brace = true;
            i += 1;
        } else if b == b'}' && in_brace {
            in_brace = false;
            i += 1;
        } else if (in_brace && (b == b',' || b == b' '))
            || b.is_ascii_alphanumeric()
            || b == b'_'
            || b == b'*'
        {
            i += 1;
        } else {
            break;
        }
    }
    i
}

fn expand_braces(pattern: &str) -> Vec<String> {
    let Some(open) = pattern.find('{') else {
        return vec![pattern.to_string()];
    };
    let Some(rel_close) = pattern[open + 1..].find('}') else {
        return vec![pattern.to_string()];
    };
    let close = open + 1 + rel_close;
    let prefix = &pattern[..open];
    let inner = &pattern[open + 1..close];
    let suffix = &pattern[close + 1..];
    inner
        .split(',')
        .map(|part| format!("{prefix}{}{suffix}", part.trim()))
        .collect()
}

/// Extract every backticked `<name>_match(es)_reference*` test identifier on `line`.
fn extract_reference_tests(line: &str) -> Vec<String> {
    let mut out = Vec::new();
    for span in backtick_spans(line) {
        for raw_token in span.split(|c: char| c.is_whitespace() || c == ',' || c == ';') {
            let token = raw_token.trim();
            if token.contains("::") || token.contains('(') {
                continue;
            }
            for expanded in expand_braces(token) {
                let is_valid = expanded
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'*');
                let is_ref_test = expanded.contains("_matches_reference")
                    || expanded.contains("_match_reference");
                if is_valid && is_ref_test && !out.contains(&expanded) {
                    out.push(expanded);
                }
            }
        }
    }
    out
}

fn backtick_spans(line: &str) -> Vec<&str> {
    let mut out = Vec::new();
    let mut rest = line;
    while let Some(open) = rest.find('`') {
        let after = &rest[open + 1..];
        let Some(close) = after.find('`') else {
            break;
        };
        out.push(&after[..close]);
        rest = &after[close + 1..];
    }
    out
}

/// Whether `text` defines `fn <pattern>` (supporting trailing `*` prefix wildcard).
fn defines_fn(text: &str, pattern: &str) -> bool {
    let is_ident = |b: u8| b.is_ascii_alphanumeric() || b == b'_';
    let (stem, is_prefix) = match pattern.strip_suffix('*') {
        Some(p) => (p, true),
        None => (pattern, false),
    };
    let bytes = text.as_bytes();
    text.match_indices("fn").any(|(at, _)| {
        if at > 0 && is_ident(bytes[at - 1]) {
            return false;
        }
        let after = &text[at + 2..];
        if !after.starts_with(char::is_whitespace) {
            return false;
        }
        let name_tail = after.trim_start();
        let ident_len = name_tail.bytes().take_while(|&b| is_ident(b)).count();
        let ident = &name_tail[..ident_len];
        if is_prefix {
            ident.starts_with(stem)
        } else {
            ident == stem
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ok_fixture() -> Vec<File> {
        vec![
            File::new(
                NUMERICS_PATH,
                "## 14. Reference twins\n\n\
                 | Fast | Reference twin | Phase |\n\
                 |---|---|---|\n\
                 | `SO3::geodesic` | `reference::geodesic` (`geodesic_matches_reference`) | 4 |\n\
                 | `SEn3Jac::add`, `scale` | `reference::sen3jac_{add, scale}` (`sen3jac_add_matches_reference`, `sen3jac_scale_matches_reference`) | 7 |\n\
                 | `Sim3Jac::*` | `reference::sim3jac_*` (`to_left_match_reference_*`) | 5 |\n\
                 | `SO2::jr` | planned: `reference::so2_missing` (`so2_matches_reference`) | planned |\n\
                 ## 15. Cholesky\n",
            ),
            File::new(
                "crates/helicoid/src/reference.rs",
                "pub fn geodesic() {}\n\
                 pub fn sen3jac_add() {}\n\
                 pub fn sen3jac_scale() {}\n\
                 pub fn sim3jac_mul() {}\n",
            ),
            File::new(
                "crates/helicoid/src/tests.rs",
                "fn geodesic_matches_reference() {}\n\
                 fn sen3jac_add_matches_reference() {}\n\
                 fn sen3jac_scale_matches_reference() {}\n\
                 fn to_left_match_reference_se3() {}\n",
            ),
        ]
    }

    #[test]
    fn clean_fixture_passes_and_planned_row_is_skipped() {
        assert!(check(&ok_fixture()).is_empty());
    }

    #[test]
    fn missing_reference_item_and_missing_test_fail() {
        let files = vec![
            File::new(
                NUMERICS_PATH,
                "## 14. Reference twins\n\n\
                 | Fast | Reference twin | Phase |\n\
                 |---|---|---|\n\
                 | `X::f` | `reference::missing_fn` (`missing_matches_reference`) | 3 |\n\
                 | `Y::g` | `reference::sen3jac_{add, missing_brace}` (`wild_matches_reference_*`) | 5 |\n",
            ),
            File::new(
                "crates/helicoid/src/reference.rs",
                "pub fn sen3jac_add() {}\n",
            ),
            File::new("crates/helicoid/src/tests.rs", ""),
        ];
        let out: Vec<String> = check(&files).iter().map(ToString::to_string).collect();
        assert_eq!(out.len(), 4, "{out:?}");
        assert!(
            out[0].contains("[twins] `reference::missing_fn`"),
            "{out:?}"
        );
        assert!(
            out[1].contains("[twins] test `missing_matches_reference`"),
            "{out:?}"
        );
        assert!(
            out[2].contains("[twins] `reference::sen3jac_missing_brace`"),
            "{out:?}"
        );
        assert!(
            out[3].contains("[twins] test `wild_matches_reference_*`"),
            "{out:?}"
        );
    }

    #[test]
    fn reference_item_must_live_in_reference_module() {
        let files = vec![
            File::new(
                NUMERICS_PATH,
                "## 14. Reference twins\n\n\
                 | Fast | Reference twin | Phase |\n\
                 |---|---|---|\n\
                 | `X::f` | `reference::geodesic` | 4 |\n",
            ),
            File::new("crates/helicoid/src/other.rs", "pub fn geodesic() {}\n"),
        ];
        let out: Vec<String> = check(&files).iter().map(ToString::to_string).collect();
        assert_eq!(out.len(), 1, "{out:?}");
        assert!(out[0].contains("[twins] `reference::geodesic`"), "{out:?}");
    }
}
