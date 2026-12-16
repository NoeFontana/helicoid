//! Check: the mdBook TOC (`docs/SUMMARY.md`), ADR index (`docs/decisions/README.md`), maths
//! index (`docs/maths/index.md`) and relative `.md` links across tracked markdown files stay in
//! sync (`[book]`).

use std::collections::HashSet;

use super::{File, Violation};

const SUMMARY_PATH: &str = "docs/SUMMARY.md";
const DECISIONS_INDEX_PATH: &str = "docs/decisions/README.md";
const MATHS_INDEX_PATH: &str = "docs/maths/index.md";

pub(crate) fn check(files: &[File]) -> Vec<Violation> {
    let mut out = Vec::new();
    let decisions = collect_decisions(files);
    let maths_pages = collect_maths_pages(files);

    if let Some(summary) = files.iter().find(|f| f.path == SUMMARY_PATH) {
        check_summary(summary, &decisions, &maths_pages, &mut out);
    }
    if let Some(index) = files.iter().find(|f| f.path == DECISIONS_INDEX_PATH) {
        check_decisions_index(index, &decisions, &mut out);
    }
    if let Some(index) = files.iter().find(|f| f.path == MATHS_INDEX_PATH) {
        check_maths_index(index, &maths_pages, &mut out);
    }

    let tracked: HashSet<&str> = files.iter().map(|f| f.path.as_str()).collect();
    for f in files {
        if f.path.ends_with(".md") {
            check_relative_links(f, &tracked, &mut out);
        }
    }

    out
}

/// All tracked `docs/decisions/0*.md` records, sorted by ascending 4-digit record number.
fn collect_decisions(files: &[File]) -> Vec<(u32, &str)> {
    let mut out = Vec::new();
    for f in files {
        let Some(name) = f.path.strip_prefix("docs/decisions/") else {
            continue;
        };
        if let Some(num) = decision_number(name) {
            out.push((num, name));
        }
    }
    out.sort_by_key(|&(num, name)| (num, name));
    out
}

/// `Some(num)` when `name` is `0NNN-...md` with four leading ASCII digits.
fn decision_number(name: &str) -> Option<u32> {
    if !name.starts_with('0') || !name.ends_with(".md") {
        return None;
    }
    let digits = name.get(..4)?;
    if !digits.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    if !name[4..].starts_with('-') {
        return None;
    }
    digits.parse::<u32>().ok()
}

/// All tracked `docs/maths/*.md` pages other than `index.md`, sorted by filename.
fn collect_maths_pages(files: &[File]) -> Vec<&str> {
    let mut out: Vec<&str> = files
        .iter()
        .filter_map(|f| {
            let name = f.path.strip_prefix("docs/maths/")?;
            (name.ends_with(".md") && !name.contains('/') && name != "index.md").then_some(name)
        })
        .collect();
    out.sort();
    out
}

fn check_summary(
    summary: &File,
    decisions: &[(u32, &str)],
    maths_pages: &[&str],
    out: &mut Vec<Violation>,
) {
    let mut seen_decisions = HashSet::new();
    let mut seen_maths = HashSet::new();
    let mut prev_num: Option<u32> = None;

    for (line, target) in markdown_links(&summary.text) {
        let path = strip_dot_slash(strip_anchor(target));
        if let Some(name) = path.strip_prefix("decisions/") {
            if let Some(num) = decision_number(name) {
                if let Some(prev) = prev_num {
                    if num <= prev {
                        out.push(Violation::new(
                            &summary.path,
                            line,
                            format!(
                                "[book] decision record `{num:04}` is out of order in `{SUMMARY_PATH}` \
                                 (after `{prev:04}`)"
                            ),
                        ));
                    }
                }
                prev_num = Some(num);
                seen_decisions.insert(name);
            }
        } else if let Some(name) = path.strip_prefix("maths/") {
            if name.ends_with(".md") && name != "index.md" {
                seen_maths.insert(name);
            }
        }
    }

    for &(_, name) in decisions {
        if !seen_decisions.contains(name) {
            out.push(Violation::new(
                &summary.path,
                1,
                format!("[book] decision record `{name}` is not linked in `{SUMMARY_PATH}`"),
            ));
        }
    }

    for &name in maths_pages {
        if !seen_maths.contains(name) {
            out.push(Violation::new(
                &summary.path,
                1,
                format!("[book] maths page `maths/{name}` is not linked in `{SUMMARY_PATH}`"),
            ));
        }
    }
}

fn check_decisions_index(index: &File, decisions: &[(u32, &str)], out: &mut Vec<Violation>) {
    let mut seen = HashSet::new();
    let mut prev_num: Option<u32> = None;
    let mut fenced = false;

    for (idx, line) in index.text.lines().enumerate() {
        let trimmed = line.trim_start();
        if is_fence(trimmed) {
            fenced = !fenced;
            continue;
        }
        if fenced || !trimmed.starts_with('|') {
            continue;
        }
        let Some(first_cell) = trimmed.strip_prefix('|').and_then(|r| r.split('|').next()) else {
            continue;
        };
        for target in line_links(first_cell) {
            let name = strip_dot_slash(strip_anchor(target));
            if let Some(num) = decision_number(name) {
                if let Some(prev) = prev_num {
                    if num <= prev {
                        out.push(Violation::new(
                            &index.path,
                            idx + 1,
                            format!(
                                "[book] decision record `{num:04}` is out of order in \
                                 `{DECISIONS_INDEX_PATH}` (after `{prev:04}`)"
                            ),
                        ));
                    }
                }
                prev_num = Some(num);
                seen.insert(name);
            }
        }
    }

    for &(_, name) in decisions {
        if !seen.contains(name) {
            out.push(Violation::new(
                &index.path,
                1,
                format!(
                    "[book] decision record `{name}` is not listed in `{DECISIONS_INDEX_PATH}`"
                ),
            ));
        }
    }
}

fn check_maths_index(index: &File, maths_pages: &[&str], out: &mut Vec<Violation>) {
    let has_map = has_map_heading(&index.text);
    let mut in_map = !has_map;
    let mut fenced = false;
    let mut seen = HashSet::new();

    for line in index.text.lines() {
        let trimmed = line.trim_start();
        if is_fence(trimmed) {
            fenced = !fenced;
            continue;
        }
        if fenced {
            continue;
        }
        if has_map {
            if let Some(heading) = h2_heading(trimmed) {
                if heading == "Map" {
                    in_map = true;
                    continue;
                } else if in_map {
                    break;
                }
            }
        }
        if !in_map {
            continue;
        }
        for target in line_links(line) {
            let name = strip_dot_slash(strip_anchor(target));
            let name = name.strip_prefix("maths/").unwrap_or(name);
            if name.ends_with(".md") && name != "index.md" && !name.contains('/') {
                seen.insert(name);
            }
        }
    }

    for &name in maths_pages {
        if !seen.contains(name) {
            out.push(Violation::new(
                &index.path,
                1,
                format!("[book] maths page `{name}` is not linked in `{MATHS_INDEX_PATH}`"),
            ));
        }
    }
}

fn has_map_heading(text: &str) -> bool {
    let mut fenced = false;
    for line in text.lines() {
        let trimmed = line.trim_start();
        if is_fence(trimmed) {
            fenced = !fenced;
            continue;
        }
        if !fenced && h2_heading(trimmed) == Some("Map") {
            return true;
        }
    }
    false
}

fn h2_heading(trimmed: &str) -> Option<&str> {
    trimmed.strip_prefix("## ").map(str::trim)
}

fn check_relative_links(f: &File, tracked: &HashSet<&str>, out: &mut Vec<Violation>) {
    let parent = match f.path.rsplit_once('/') {
        Some((dir, _)) => dir,
        None => "",
    };
    for (line, target) in markdown_links(&f.text) {
        if target.is_empty()
            || target.starts_with("http://")
            || target.starts_with("https://")
            || target.starts_with("mailto:")
            || target.starts_with('#')
        {
            continue;
        }
        let path_part = strip_anchor(target);
        if !path_part.ends_with(".md") {
            continue;
        }
        let ok = resolve_relative(parent, path_part)
            .is_some_and(|resolved| tracked.contains(resolved.as_str()));
        if !ok {
            out.push(Violation::new(
                &f.path,
                line,
                format!("[book] broken relative link `{target}` (not a tracked file)"),
            ));
        }
    }
}

fn is_fence(trimmed: &str) -> bool {
    trimmed.starts_with("```") || trimmed.starts_with("~~~")
}

fn strip_anchor(target: &str) -> &str {
    target.split_once('#').map_or(target, |(p, _)| p)
}

fn strip_dot_slash(path: &str) -> &str {
    path.strip_prefix("./").unwrap_or(path)
}

fn resolve_relative(base_dir: &str, rel: &str) -> Option<String> {
    if rel.starts_with('/') {
        return None;
    }
    let mut parts: Vec<&str> = if base_dir.is_empty() {
        Vec::new()
    } else {
        base_dir.split('/').collect()
    };
    for seg in rel.split('/') {
        match seg {
            "" | "." => {}
            ".." => {
                parts.pop()?;
            }
            other => parts.push(other),
        }
    }
    Some(parts.join("/"))
}

/// All `(1-based line, target)` markdown `[...](target)` links outside fenced code blocks and
/// inline code spans.
fn markdown_links(text: &str) -> Vec<(usize, &str)> {
    let mut out = Vec::new();
    let mut fenced = false;
    for (idx, line) in text.lines().enumerate() {
        let trimmed = line.trim_start();
        if is_fence(trimmed) {
            fenced = !fenced;
            continue;
        }
        if fenced {
            continue;
        }
        for target in line_links(line) {
            out.push((idx + 1, target));
        }
    }
    out
}

/// Extract `[label](target)` targets on a single line, skipping inline code spans around the link.
fn line_links(line: &str) -> Vec<&str> {
    let bytes = line.as_bytes();
    let mut out = Vec::new();
    let mut i = 0;

    while i < bytes.len() {
        if bytes[i] == b'`' {
            let ticks = count_ticks(bytes, i);
            i = skip_code_span(bytes, i, ticks);
            continue;
        }
        if bytes[i] == b'[' {
            if let Some((close_bracket, after)) = scan_label_and_target(line, i) {
                if let Some(target) = after {
                    out.push(target);
                }
                i = close_bracket;
                continue;
            }
        }
        i += 1;
    }
    out
}

fn count_ticks(bytes: &[u8], start: usize) -> usize {
    bytes[start..].iter().take_while(|&&b| b == b'`').count()
}

fn skip_code_span(bytes: &[u8], start: usize, ticks: usize) -> usize {
    let mut j = start + ticks;
    while j < bytes.len() {
        if bytes[j] == b'`' {
            let run = count_ticks(bytes, j);
            if run == ticks {
                return j + run;
            }
            j += run;
        } else {
            j += 1;
        }
    }
    bytes.len()
}

/// Starting at `[` at `open`, return `(next_scan_idx, Option<target>)`.
fn scan_label_and_target(line: &str, open: usize) -> Option<(usize, Option<&str>)> {
    let bytes = line.as_bytes();
    let mut i = open + 1;
    while i < bytes.len() {
        match bytes[i] {
            b'\\' => i += 2,
            b'`' => {
                let ticks = count_ticks(bytes, i);
                i = skip_code_span(bytes, i, ticks);
            }
            b'[' => return None,
            b']' => {
                if bytes.get(i + 1) == Some(&b'(') {
                    let target_start = i + 2;
                    let mut j = target_start;
                    let mut depth = 1usize;
                    while j < bytes.len() {
                        match bytes[j] {
                            b'(' => depth += 1,
                            b')' => {
                                depth -= 1;
                                if depth == 0 {
                                    let raw = line[target_start..j].trim();
                                    let target = raw
                                        .split_whitespace()
                                        .next()
                                        .unwrap_or("")
                                        .trim_matches(|c| c == '<' || c == '>');
                                    return Some((j + 1, Some(target)));
                                }
                            }
                            _ => {}
                        }
                        j += 1;
                    }
                    return Some((i + 1, None));
                }
                return Some((i + 1, None));
            }
            _ => i += 1,
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ok_tree() -> Vec<File> {
        vec![
            File::new(
                SUMMARY_PATH,
                "# Summary\n\n\
                 - [Maths](maths/index.md)\n\
                 - [SO(3)](maths/so3.md)\n\
                 - [Index](decisions/README.md)\n\
                 - [0001: First](decisions/0001-first.md)\n\
                 - [0002: Second](decisions/0002-second.md)\n",
            ),
            File::new(
                DECISIONS_INDEX_PATH,
                "# Decisions\n\n| Record | Decided |\n|---|---|\n\
                 | [`0001`](./0001-first.md) | a |\n\
                 | [`0002`](./0002-second.md) | b |\n",
            ),
            File::new(
                MATHS_INDEX_PATH,
                "# Maths\n\n## Map\n\n| Page | Spec |\n|---|---|\n\
                 | [`so3.md`](./so3.md) | §3 |\n",
            ),
            File::new("docs/maths/so3.md", "# SO(3)\n"),
            File::new(
                "docs/decisions/0001-first.md",
                "# 0001: First\n\n**Status:** ready\n",
            ),
            File::new(
                "docs/decisions/0002-second.md",
                "# 0002: Second\n\n**Status:** ready\n\nSee [SO(3)](../maths/so3.md#top).\n",
            ),
        ]
    }

    #[test]
    fn clean_fixture_passes() {
        assert!(check(&ok_tree()).is_empty());
    }

    #[test]
    fn missing_and_out_of_order_adr_in_summary_and_index_fail() {
        let mut files = ok_tree();
        files.push(File::new(
            "docs/decisions/0003-third.md",
            "# 0003: Third\n\n**Status:** ready\n",
        ));
        // Swap 0001 and 0002 in decisions/README.md and omit 0003 from both.
        files[1] = File::new(
            DECISIONS_INDEX_PATH,
            "| Record | Decided |\n|---|---|\n\
             | [`0002`](./0002-second.md) | b |\n\
             | [`0001`](./0001-first.md) | a |\n",
        );
        let out: Vec<String> = check(&files).iter().map(ToString::to_string).collect();
        assert!(
            out.iter()
                .any(|v| v.contains("[book] decision record `0003-third.md` is not linked")),
            "{out:?}"
        );
        assert!(
            out.iter()
                .any(|v| v.contains("[book] decision record `0003-third.md` is not listed")),
            "{out:?}"
        );
        assert!(
            out.iter()
                .any(|v| v.contains("[book] decision record `0001` is out of order")),
            "{out:?}"
        );
    }

    #[test]
    fn missing_maths_page_in_summary_and_map_fails() {
        let mut files = ok_tree();
        files.push(File::new("docs/maths/svd3.md", "# SVD\n"));
        let out: Vec<String> = check(&files).iter().map(ToString::to_string).collect();
        assert!(
            out.iter()
                .any(|v| v.contains("[book] maths page `maths/svd3.md` is not linked")),
            "{out:?}"
        );
        assert!(
            out.iter()
                .any(|v| v.contains("[book] maths page `svd3.md` is not linked")),
            "{out:?}"
        );
    }

    #[test]
    fn broken_relative_md_link_fails_and_fences_and_http_are_skipped() {
        let mut files = ok_tree();
        files.push(File::new(
            "docs/guide.md",
            "See [ok](maths/so3.md#s) and [ext](https://example.com/a.md).\n\
             ```md\n\
             [ignored](does-not-exist.md)\n\
             ```\n\
             Inline `[ignored](nope.md)` is skipped.\n\
             Broken [link](maths/missing.md#anchor) fails.\n",
        ));
        let out: Vec<String> = check(&files).iter().map(ToString::to_string).collect();
        assert_eq!(out.len(), 1, "{out:?}");
        assert!(
            out[0]
                .contains("docs/guide.md:6: [book] broken relative link `maths/missing.md#anchor`"),
            "{out:?}"
        );
    }
}
