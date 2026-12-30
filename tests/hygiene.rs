//! Determinism & static source hygiene guards for `loomcraft`.

use std::path::{Path, PathBuf};

fn collect_rs_files(dir: &Path, out: &mut Vec<PathBuf>) {
    if !dir.is_dir() {
        return;
    }
    let mut entries: Vec<_> = std::fs::read_dir(dir)
        .expect("read src dir")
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

#[test]
fn sources_forbid_hashmap_and_hashset() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut files = Vec::new();
    collect_rs_files(&root.join("src"), &mut files);
    assert!(!files.is_empty(), "expected src/ .rs files");

    let banned_map = concat!("Hash", "Map");
    let banned_set = concat!("Hash", "Set");

    for file in files {
        let rel = file
            .strip_prefix(root)
            .unwrap()
            .to_string_lossy()
            .replace('\\', "/");
        let src = std::fs::read_to_string(&file).expect("read source file");
        assert!(
            !src.contains(banned_map) && !src.contains(banned_set),
            "non-deterministic hash collection found in `{rel}` (use BTreeMap/BTreeSet instead)"
        );
    }
}

fn collect_text_files(dir: &Path, out: &mut Vec<PathBuf>) {
    if !dir.is_dir() {
        return;
    }
    let mut entries: Vec<_> = std::fs::read_dir(dir)
        .expect("read dir")
        .map(|e| e.expect("dir entry").path())
        .collect();
    entries.sort();
    for path in entries {
        if path.is_dir() {
            collect_text_files(&path, out);
        } else {
            out.push(path);
        }
    }
}

#[test]
fn repo_forbids_local_host_paths() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut files = Vec::new();
    for dir in ["src", "tests", "skills", "schemas", ".github"] {
        collect_text_files(&root.join(dir), &mut files);
    }
    for name in [
        "AGENTS.md",
        "README.md",
        "LICENSE",
        "plugin.json",
        "Cargo.toml",
        "mise.toml",
        "deny.toml",
    ] {
        let p = root.join(name);
        if p.exists() {
            files.push(p);
        }
    }
    assert!(!files.is_empty(), "expected repository files to scan");

    let banned = [
        concat!("/", "home/"),
        concat!("/", "Users/"),
        concat!("C:", "\\Users\\"),
    ];

    for file in files {
        let rel = file
            .strip_prefix(root)
            .unwrap()
            .to_string_lossy()
            .replace('\\', "/");
        let content = std::fs::read_to_string(&file).expect("read text file");
        for needle in banned {
            assert!(
                !content.contains(needle),
                "local host path prefix found in `{rel}`"
            );
        }
    }
}
