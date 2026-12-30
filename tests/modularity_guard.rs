//! Repository modularity guardrails: enforces the per-file line budget and Option B inline
//! unit-test cap across all Rust sources.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

const MAX_RS_LINES: usize = 1500;
const MAX_INLINE_TEST_FILE_LINES: usize = 500;
const MAX_INLINE_TEST_LINES: usize = 150;

const MODULARITY_REMEDIATION_GUIDE: &str = "\
Modularity check failed (max allowed per .rs file = 1500 lines; see AGENTS.md section 5).

Preferred modularization strategies in this repo:
  1. Extract inline `#[cfg(test)] mod tests` blocks out of large production files into
     sibling `tests.rs` (or topic files under `tests/`), keeping each file <= 1500 lines.
  2. Convert a growing `<name>.rs` file into `<name>/mod.rs` (thin facade with `mod`
     declarations and re-exports) plus focused submodules (e.g. `types.rs`, solver stages).
  3. Split strictly along natural domain boundaries — NEVER slice into `part1.rs` / `part2.rs`.
  4. Keep module root re-exports (`pub use ...`) stable and verify deterministic
     `BTreeMap`/`BTreeSet` hygiene (`mise run modularity-check`).";

fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).to_path_buf()
}

fn collect_rs_files(dir: &Path, out: &mut Vec<PathBuf>) {
    if !dir.is_dir() {
        return;
    }
    let mut entries: Vec<_> = std::fs::read_dir(dir)
        .expect("read source dir")
        .map(|e| e.expect("dir entry").path())
        .collect();
    entries.sort();
    for path in entries {
        if path.is_dir() {
            collect_rs_files(&path, out);
        } else if path.extension().and_then(|e| e.to_str()) == Some("rs") {
            out.push(path);
        }
    }
}

fn count_lines(path: &Path) -> usize {
    std::fs::read_to_string(path)
        .expect("read .rs source file")
        .lines()
        .count()
}

#[test]
fn all_rust_files_respect_modularity_line_budget() {
    let root = repo_root();
    let mut files = Vec::new();
    collect_rs_files(&root.join("src"), &mut files);
    collect_rs_files(&root.join("tests"), &mut files);
    assert!(!files.is_empty(), "expected repo .rs files");

    let mut actual_by_rel: BTreeMap<String, usize> = BTreeMap::new();
    for path in files {
        let rel = path
            .strip_prefix(&root)
            .expect("strip root")
            .to_string_lossy()
            .replace('\\', "/");
        actual_by_rel.insert(rel, count_lines(&path));
    }

    let mut violations = Vec::new();
    for (rel, &lines) in &actual_by_rel {
        if lines > MAX_RS_LINES {
            violations.push(format!(
                "- OVERSIZED FILE `{rel}`: {lines} lines > {MAX_RS_LINES} limit (split cleanly along domain boundaries)"
            ));
        }
    }

    assert!(
        violations.is_empty(),
        "Modularity guardrail violations:\n{}\n\n{MODULARITY_REMEDIATION_GUIDE}",
        violations.join("\n")
    );
}

const INLINE_TESTS_REMEDIATION_GUIDE: &str = "\
Inline unit-test policy violation (see AGENTS.md section 5, Option B):
  - Compact standalone production files (<= 500 total lines AND <= 150 inline test lines)
    may keep inline unit tests.
  - Any production file under src/ with > 500 total lines OR > 150 inline test lines MUST
    extract unit tests into sibling `tests.rs`, `tests/*.rs`, or `<stem>_tests.rs`.";

fn is_production_src_rs(rel: &str) -> bool {
    let parts: Vec<&str> = rel.split('/').collect();
    if parts.len() < 2 || parts[0] != "src" {
        return false;
    }
    let file_name = *parts.last().expect("non-empty path parts");
    if file_name == "tests.rs" || file_name.ends_with("_tests.rs") {
        return false;
    }
    !parts[1..parts.len() - 1].contains(&"tests")
}

fn is_ident_byte(b: u8) -> bool {
    b.is_ascii_alphanumeric() || b == b'_'
}

fn skip_ws_and_comments(bytes: &[u8], mut i: usize) -> usize {
    let len = bytes.len();
    while i < len {
        if bytes[i].is_ascii_whitespace() {
            i += 1;
        } else if i + 1 < len && bytes[i] == b'/' && bytes[i + 1] == b'/' {
            i += 2;
            while i < len && bytes[i] != b'\n' {
                i += 1;
            }
        } else if i + 1 < len && bytes[i] == b'/' && bytes[i + 1] == b'*' {
            i += 2;
            let mut depth = 1usize;
            while i < len && depth > 0 {
                if i + 1 < len && bytes[i] == b'/' && bytes[i + 1] == b'*' {
                    depth += 1;
                    i += 2;
                } else if i + 1 < len && bytes[i] == b'*' && bytes[i + 1] == b'/' {
                    depth -= 1;
                    i += 2;
                } else {
                    i += 1;
                }
            }
        } else {
            break;
        }
    }
    i
}

fn try_skip_raw_string(bytes: &[u8], i: usize) -> Option<usize> {
    let len = bytes.len();
    let r_pos = if bytes[i] == b'r' {
        i
    } else if i + 1 < len && matches!(bytes[i], b'b' | b'c') && bytes[i + 1] == b'r' {
        i + 1
    } else {
        return None;
    };
    if i > 0 && is_ident_byte(bytes[i - 1]) {
        return None;
    }
    let mut j = r_pos + 1;
    let mut hashes = 0usize;
    while j < len && bytes[j] == b'#' {
        hashes += 1;
        j += 1;
    }
    if j >= len || bytes[j] != b'"' {
        return None;
    }
    j += 1;
    while j < len {
        if bytes[j] == b'"' {
            let mut k = j + 1;
            let mut matched = 0usize;
            while matched < hashes && k < len && bytes[k] == b'#' {
                matched += 1;
                k += 1;
            }
            if matched == hashes {
                return Some(k);
            }
        }
        j += 1;
    }
    Some(len)
}

fn skip_quoted_or_raw_string(bytes: &[u8], i: usize) -> Option<usize> {
    let len = bytes.len();
    if let Some(next) = try_skip_raw_string(bytes, i) {
        return Some(next);
    }
    let q_pos = if bytes[i] == b'"' {
        i
    } else if i + 1 < len && matches!(bytes[i], b'b' | b'c') && bytes[i + 1] == b'"' {
        if i > 0 && is_ident_byte(bytes[i - 1]) {
            return None;
        }
        i + 1
    } else {
        return None;
    };
    let mut j = q_pos + 1;
    while j < len {
        if bytes[j] == b'\\' {
            j = (j + 2).min(len);
        } else if bytes[j] == b'"' {
            return Some(j + 1);
        } else {
            j += 1;
        }
    }
    Some(len)
}

fn try_skip_char_literal(bytes: &[u8], i: usize, src: &str) -> Option<usize> {
    let len = bytes.len();
    let tick_pos = if bytes[i] == b'\'' {
        i
    } else if i + 1 < len && bytes[i] == b'b' && bytes[i + 1] == b'\'' {
        if i > 0 && is_ident_byte(bytes[i - 1]) {
            return None;
        }
        i + 1
    } else {
        return None;
    };
    if tick_pos + 1 >= len {
        return None;
    }
    if bytes[tick_pos + 1] == b'\\' {
        let mut j = tick_pos + 2;
        if j < len {
            j += 1;
        }
        while j < len && bytes[j] != b'\n' && bytes[j] != b'\'' {
            j += 1;
        }
        if j < len && bytes[j] == b'\'' {
            return Some(j + 1);
        }
        return None;
    }
    if bytes[tick_pos + 1] == b'\'' || bytes[tick_pos + 1] == b'\n' {
        return None;
    }
    let tail = src.get(tick_pos + 1..)?;
    let ch = tail.chars().next()?;
    let after_ch = tick_pos + 1 + ch.len_utf8();
    if after_ch < len && bytes[after_ch] == b'\'' {
        Some(after_ch + 1)
    } else {
        None
    }
}

fn find_matching_brace(bytes: &[u8], open_brace: usize, src: &str) -> usize {
    let len = bytes.len();
    let mut i = open_brace + 1;
    let mut depth = 1usize;
    while i < len && depth > 0 {
        i = skip_ws_and_comments(bytes, i);
        if i >= len {
            break;
        }
        if let Some(next) = skip_quoted_or_raw_string(bytes, i) {
            i = next;
        } else if let Some(next) = try_skip_char_literal(bytes, i, src) {
            i = next;
        } else if bytes[i] == b'{' {
            depth += 1;
            i += 1;
        } else if bytes[i] == b'}' {
            depth -= 1;
            if depth == 0 {
                return i;
            }
            i += 1;
        } else {
            i += 1;
        }
    }
    len.saturating_sub(1)
}

fn find_matching_bracket(bytes: &[u8], open_bracket: usize, src: &str) -> usize {
    let len = bytes.len();
    let mut i = open_bracket + 1;
    let mut depth = 1usize;
    while i < len && depth > 0 {
        i = skip_ws_and_comments(bytes, i);
        if i >= len {
            break;
        }
        if let Some(next) = skip_quoted_or_raw_string(bytes, i) {
            i = next;
        } else if let Some(next) = try_skip_char_literal(bytes, i, src) {
            i = next;
        } else if bytes[i] == b'[' {
            depth += 1;
            i += 1;
        } else if bytes[i] == b']' {
            depth -= 1;
            if depth == 0 {
                return i;
            }
            i += 1;
        } else {
            i += 1;
        }
    }
    len.saturating_sub(1)
}

fn measure_inline_tests(src: &str) -> (usize, usize) {
    let total_lines = src.lines().count();
    if total_lines == 0 {
        return (0, 0);
    }
    let bytes = src.as_bytes();
    let len = bytes.len();
    let mut nl_offsets = Vec::new();
    for (idx, &b) in bytes.iter().enumerate() {
        if b == b'\n' {
            nl_offsets.push(idx);
        }
    }
    let line_of = |pos: usize| -> usize { nl_offsets.partition_point(|&nl| nl < pos) };

    let mut covered_test_lines = vec![false; total_lines];
    let mut mark_line_span = |start_line: usize, end_line: usize| {
        let lo = start_line.min(total_lines.saturating_sub(1));
        let hi = end_line.min(total_lines.saturating_sub(1));
        for slot in &mut covered_test_lines[lo..=hi] {
            *slot = true;
        }
    };

    let mut pending_start: Option<usize> = None;
    let mut pending_has_cfg_test = false;
    let mut pending_has_test_attr = false;

    let mut i = 0usize;
    while i < len {
        i = skip_ws_and_comments(bytes, i);
        if i >= len {
            break;
        }
        if let Some(next) = skip_quoted_or_raw_string(bytes, i) {
            pending_start = None;
            pending_has_cfg_test = false;
            pending_has_test_attr = false;
            i = next;
            continue;
        }
        if let Some(next) = try_skip_char_literal(bytes, i, src) {
            pending_start = None;
            pending_has_cfg_test = false;
            pending_has_test_attr = false;
            i = next;
            continue;
        }

        if bytes[i] == b'#' {
            let after_ws = skip_ws_and_comments(bytes, i + 1);
            if after_ws < len && bytes[after_ws] == b'[' {
                let close = find_matching_bracket(bytes, after_ws, src);
                let inner: String = src[after_ws + 1..close]
                    .chars()
                    .filter(|c| !c.is_whitespace())
                    .collect();
                if pending_start.is_none() {
                    pending_start = Some(line_of(i));
                }
                if inner == "cfg(test)" {
                    pending_has_cfg_test = true;
                }
                let attr_path = inner.split('(').next().unwrap_or(&inner);
                if attr_path == "test" || attr_path.ends_with("::test") {
                    pending_has_test_attr = true;
                }
                i = close + 1;
                continue;
            }
            if after_ws < len && bytes[after_ws] == b'!' {
                let after_bang = skip_ws_and_comments(bytes, after_ws + 1);
                if after_bang < len && bytes[after_bang] == b'[' {
                    let close = find_matching_bracket(bytes, after_bang, src);
                    i = close + 1;
                    continue;
                }
            }
        }

        if is_ident_byte(bytes[i]) {
            let start = i;
            while i < len && is_ident_byte(bytes[i]) {
                i += 1;
            }
            let ident = &src[start..i];
            if ident == "mod" {
                let name_start = skip_ws_and_comments(bytes, i);
                let mut name_end = name_start;
                while name_end < len && is_ident_byte(bytes[name_end]) {
                    name_end += 1;
                }
                let mod_name = &src[name_start..name_end];
                let delim = skip_ws_and_comments(bytes, name_end);
                if delim < len
                    && bytes[delim] == b'{'
                    && (pending_has_cfg_test || mod_name == "tests")
                {
                    let close = find_matching_brace(bytes, delim, src);
                    let start_line = pending_start.unwrap_or_else(|| line_of(start));
                    mark_line_span(start_line, line_of(close));
                    pending_start = None;
                    pending_has_cfg_test = false;
                    pending_has_test_attr = false;
                    i = close + 1;
                    continue;
                }
                pending_start = None;
                pending_has_cfg_test = false;
                pending_has_test_attr = false;
                i = name_end;
                continue;
            }
            if ident == "fn" && pending_has_test_attr {
                let mut j = i;
                let mut paren_depth = 0usize;
                let mut found_brace = None;
                while j < len {
                    j = skip_ws_and_comments(bytes, j);
                    if j >= len {
                        break;
                    }
                    if let Some(next) = skip_quoted_or_raw_string(bytes, j) {
                        j = next;
                    } else if let Some(next) = try_skip_char_literal(bytes, j, src) {
                        j = next;
                    } else if bytes[j] == b'(' {
                        paren_depth += 1;
                        j += 1;
                    } else if bytes[j] == b')' {
                        paren_depth = paren_depth.saturating_sub(1);
                        j += 1;
                    } else if bytes[j] == b';' && paren_depth == 0 {
                        j += 1;
                        break;
                    } else if bytes[j] == b'{' && paren_depth == 0 {
                        found_brace = Some(j);
                        break;
                    } else {
                        j += 1;
                    }
                }
                if let Some(open_b) = found_brace {
                    let close = find_matching_brace(bytes, open_b, src);
                    let start_line = pending_start.unwrap_or_else(|| line_of(start));
                    mark_line_span(start_line, line_of(close));
                    i = close + 1;
                } else {
                    i = j;
                }
                pending_start = None;
                pending_has_cfg_test = false;
                pending_has_test_attr = false;
                continue;
            }
            if pending_start.is_some()
                && matches!(ident, "pub" | "async" | "unsafe" | "const" | "extern")
            {
                if ident == "pub" {
                    let after_pub = skip_ws_and_comments(bytes, i);
                    if after_pub < len && bytes[after_pub] == b'(' {
                        let mut k = after_pub + 1;
                        let mut p = 1usize;
                        while k < len && p > 0 {
                            if bytes[k] == b'(' {
                                p += 1;
                            } else if bytes[k] == b')' {
                                p -= 1;
                            }
                            k += 1;
                        }
                        i = k;
                    }
                }
                continue;
            }
            pending_start = None;
            pending_has_cfg_test = false;
            pending_has_test_attr = false;
            continue;
        }

        pending_start = None;
        pending_has_cfg_test = false;
        pending_has_test_attr = false;
        i += 1;
    }

    let test_lines = covered_test_lines.iter().filter(|&&b| b).count();
    (total_lines, test_lines)
}

#[test]
fn production_files_forbid_large_inline_tests() {
    let root = repo_root();
    let mut files = Vec::new();
    collect_rs_files(&root.join("src"), &mut files);

    let mut actual: BTreeMap<String, (usize, usize)> = BTreeMap::new();
    for path in files {
        let rel = path
            .strip_prefix(&root)
            .expect("strip root")
            .to_string_lossy()
            .replace('\\', "/");
        if !is_production_src_rs(&rel) {
            continue;
        }
        let src = std::fs::read_to_string(&path).expect("read .rs source file");
        actual.insert(rel, measure_inline_tests(&src));
    }

    let mut violations = Vec::new();
    for (rel, &(total_lines, test_lines)) in &actual {
        let option_b_compliant = test_lines == 0
            || (total_lines <= MAX_INLINE_TEST_FILE_LINES && test_lines <= MAX_INLINE_TEST_LINES);
        if !option_b_compliant {
            violations.push(format!(
                "- INLINE TESTS VIOLATION `{rel}`: total_lines={total_lines}, inline_test_lines={test_lines} (limit: <= {MAX_INLINE_TEST_FILE_LINES} total and <= {MAX_INLINE_TEST_LINES} test lines; extract tests out of src file)"
            ));
        }
    }

    assert!(
        violations.is_empty(),
        "Inline-test policy violations:\n{}\n\n{INLINE_TESTS_REMEDIATION_GUIDE}",
        violations.join("\n")
    );
}

#[test]
fn inline_test_scanner_ignores_external_mod_and_string_literals() {
    let external =
        "#[cfg(test)]\nmod tests;\n#[cfg(test)]\n#[path = \"foo_tests.rs\"]\nmod tests;\n";
    assert_eq!(measure_inline_tests(external), (5, 0));

    let in_str = "let s = r#\"\n#[cfg(test)]\nmod tests {\n  #[test]\n  fn f() {}\n}\n\"#;\n";
    assert_eq!(measure_inline_tests(in_str), (7, 0));

    let inline_mod = "fn prod() {}\n\n#[cfg(test)]\nmod tests {\n    #[test]\n    fn it_works() {\n        let c = '}';\n    }\n}\n";
    assert_eq!(measure_inline_tests(inline_mod), (9, 7));

    assert!(is_production_src_rs("src/cosserat/physics.rs"));
    assert!(!is_production_src_rs("src/tests/mod.rs"));
    assert!(!is_production_src_rs("src/cosserat/tests.rs"));
    assert!(!is_production_src_rs("src/math3d_tests.rs"));
    assert!(!is_production_src_rs("tests/harness_tests.rs"));
}
