use std::fs;
use std::io::Write;
use std::path::{Component, Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::time::UNIX_EPOCH;

use anyhow::{Context, Result, bail};
use sha2::{Digest, Sha256};

use super::FLAT_FACES_MODE;

pub fn sha256_hex(update: impl FnOnce(&mut Sha256)) -> String {
    let mut hasher = Sha256::new();
    update(&mut hasher);
    let digest = hasher.finalize();
    let mut hex = String::with_capacity(64);
    for b in digest {
        use std::fmt::Write as _;
        let _ = write!(&mut hex, "{b:02x}");
    }
    hex
}

pub fn sanitize_filename_segment(raw: &str) -> String {
    if !raw.is_empty()
        && raw
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'-')
    {
        return raw.to_string();
    }
    let cleaned: String = raw
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '_' || c == '-' {
                c
            } else {
                '_'
            }
        })
        .collect();
    let trimmed = cleaned.trim_matches('_');
    let prefix = if trimmed.is_empty() {
        "item"
    } else if trimmed.len() > 48 {
        &trimmed[..48]
    } else {
        trimmed
    };
    let hash = sha256_hex(|h| h.update(raw.as_bytes()));
    format!("{prefix}_{}", &hash[..12])
}

pub fn sanitize_stl_filename(raw: &str) -> String {
    if !raw.is_empty()
        && !raw.starts_with('.')
        && !raw.contains("..")
        && raw
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'-' || b == b'.')
    {
        return raw.to_string();
    }
    let stem = if raw.len() >= 4 && raw.as_bytes()[raw.len() - 4..].eq_ignore_ascii_case(b".stl") {
        &raw[..raw.len() - 4]
    } else {
        raw
    };
    let cleaned: String = stem
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '_' || c == '-' {
                c
            } else {
                '_'
            }
        })
        .collect();
    let trimmed = cleaned.trim_matches('_');
    let prefix = if trimmed.is_empty() {
        "mesh"
    } else if trimmed.len() > 48 {
        &trimmed[..48]
    } else {
        trimmed
    };
    let hash = sha256_hex(|h| h.update(raw.as_bytes()));
    format!("{prefix}_{}.stl", &hash[..12])
}

pub fn compute_obstacle_hash(cli_version: &str, chord: f64, sc_bytes: &[u8]) -> String {
    sha256_hex(|h| {
        h.update(format!("{cli_version}\0chord={chord}\0flat={FLAT_FACES_MODE}\0").as_bytes());
        h.update(sc_bytes);
    })
}

pub fn get_cli_version(cli_bin: &str, cwd: &Path) -> Result<String> {
    let out = Command::new(cli_bin)
        .arg("--version")
        .current_dir(cwd)
        .output()
        .with_context(|| format!("Failed to invoke {cli_bin} --version"))?;
    if !out.status.success() {
        let stdout = String::from_utf8_lossy(&out.stdout);
        let stderr = String::from_utf8_lossy(&out.stderr);
        bail!(
            "{cli_bin} --version failed ({}):\n{}\n{}",
            out.status,
            stdout.trim(),
            stderr.trim()
        );
    }
    let stdout = String::from_utf8_lossy(&out.stdout);
    let stderr = String::from_utf8_lossy(&out.stderr);
    let raw_ver = if !stdout.trim().is_empty() {
        stdout.trim()
    } else if !stderr.trim().is_empty() {
        stderr.trim()
    } else {
        "unknown"
    };
    let bin_path = Path::new(cli_bin);
    let has_sep = cli_bin.contains('/') || cli_bin.contains('\\');
    if has_sep && bin_path.is_file() {
        let meta = fs::metadata(bin_path)?;
        let size = meta.len();
        let mtime_ms = meta
            .modified()
            .ok()
            .and_then(|t| t.duration_since(UNIX_EPOCH).ok())
            .map_or(0, |d| d.as_millis());
        Ok(format!("{cli_bin}\0{size}\0{mtime_ms}\0{raw_ver}"))
    } else {
        Ok(format!("{cli_bin}\0{raw_ver}"))
    }
}

pub fn exec_cmd(
    cmd: &str,
    args: &[String],
    cwd: &Path,
    stdin_bytes: Option<&[u8]>,
) -> Result<(String, String)> {
    let mut proc_cmd = Command::new(cmd);
    proc_cmd
        .args(args)
        .current_dir(cwd)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());
    if stdin_bytes.is_some() {
        proc_cmd.stdin(Stdio::piped());
    } else {
        proc_cmd.stdin(Stdio::null());
    }
    let mut child = proc_cmd
        .spawn()
        .with_context(|| format!("Failed to spawn {cmd} {}", args.join(" ")))?;
    if let Some(data) = stdin_bytes
        && let Some(mut stdin) = child.stdin.take()
    {
        stdin.write_all(data)?;
    }
    let out = child.wait_with_output()?;
    let stdout = String::from_utf8_lossy(&out.stdout).into_owned();
    let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
    if !out.status.success() {
        bail!(
            "Command failed ({}): {cmd} {}\nstdout:\n{}\nstderr:\n{}",
            out.status,
            args.join(" "),
            stdout.trim(),
            stderr.trim()
        );
    }
    Ok((stdout, stderr))
}

pub fn make_temp_sibling(target: &Path, expected_ext: &str) -> Result<PathBuf> {
    let name = target
        .file_name()
        .and_then(|n| n.to_str())
        .context("Target path has no file name")?;
    let lower_name = name.to_ascii_lowercase();
    let lower_ext = expected_ext.to_ascii_lowercase();
    if !lower_name.ends_with(&lower_ext) {
        bail!(
            "Expected {expected_ext} path for temp output, got: {}",
            target.display()
        );
    }
    let stem = &name[..name.len() - expected_ext.len()];
    let tmp_name = format!("{stem}.tmp-{}{expected_ext}", std::process::id());
    Ok(target.with_file_name(tmp_name))
}

pub fn write_file_atomic(target: &Path, content: &[u8]) -> Result<()> {
    let tmp = target.with_file_name(format!(
        "{}.tmp-{}",
        target.file_name().and_then(|n| n.to_str()).unwrap_or("out"),
        std::process::id()
    ));
    if let Err(err) = fs::write(&tmp, content) {
        let _ = fs::remove_file(&tmp);
        return Err(err).with_context(|| format!("Failed to write temp file {}", tmp.display()));
    }
    if let Err(err) = fs::rename(&tmp, target) {
        let _ = fs::remove_file(&tmp);
        return Err(err).with_context(|| {
            format!(
                "Failed to atomically move {} -> {}",
                tmp.display(),
                target.display()
            )
        });
    }
    Ok(())
}

pub fn normalize_path(path: &Path) -> PathBuf {
    let abs = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()
            .unwrap_or_else(|_| PathBuf::from("."))
            .join(path)
    };
    let mut out = PathBuf::new();
    for comp in abs.components() {
        match comp {
            Component::CurDir => {}
            Component::ParentDir => {
                out.pop();
            }
            c => out.push(c.as_os_str()),
        }
    }
    out
}

pub fn run_pool<T, R, F>(items: &[T], concurrency: usize, worker: F) -> Result<Vec<R>>
where
    T: Sync,
    R: Send,
    F: Fn(&T) -> Result<R> + Sync,
{
    if items.is_empty() {
        return Ok(Vec::new());
    }
    let worker_count = concurrency.max(1).min(items.len());
    let next_idx = AtomicUsize::new(0);
    let aborted = AtomicBool::new(false);
    let first_err: Mutex<Option<anyhow::Error>> = Mutex::new(None);
    let results: Mutex<Vec<Option<R>>> = Mutex::new((0..items.len()).map(|_| None).collect());

    std::thread::scope(|scope| {
        for _ in 0..worker_count {
            scope.spawn(|| {
                while !aborted.load(Ordering::Relaxed) {
                    let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                    if idx >= items.len() {
                        return;
                    }
                    match worker(&items[idx]) {
                        Ok(val) => {
                            results.lock().unwrap()[idx] = Some(val);
                        }
                        Err(err) => {
                            aborted.store(true, Ordering::Relaxed);
                            let mut slot = first_err.lock().unwrap();
                            if slot.is_none() {
                                *slot = Some(err);
                            }
                            return;
                        }
                    }
                }
            });
        }
    });

    if let Some(err) = first_err.into_inner().unwrap() {
        return Err(err);
    }
    Ok(results
        .into_inner()
        .unwrap()
        .into_iter()
        .map(|o| o.expect("pool slot populated"))
        .collect())
}
