//! Downloads for data preparation, with the system's `curl`, into the git-ignored `downloads/`.

use std::path::Path;
use std::process::Command;

/// `url` to `path`, going on from what is there; `extra` goes to `curl` as it is.
pub fn curl(url: &str, path: &Path, extra: &[&str]) {
    eprintln!("downloading {url} to {}", path.display());
    let status = Command::new("curl")
        .args(["--fail", "--location", "--continue-at", "-"])
        .args(extra)
        .arg("--output")
        .arg(path)
        .arg(url)
        .status()
        .expect("run curl (downloads need it)");
    assert!(status.success(), "download of {url} failed");
}

/// `url` to `path` unless there is a file there.
pub fn fetch(url: &str, path: &Path) {
    if !path.exists() {
        curl(url, path, &[]);
    }
}

/// `url`, a file of `bytes`, to `path` unless it is there in full.
pub fn fetch_sized(url: &str, path: &Path, bytes: u64) {
    let have = || std::fs::metadata(path).map(|m| m.len()).unwrap_or(0);
    if have() != bytes {
        curl(url, path, &[]);
    }
    assert_eq!(have(), bytes, "{} has the wrong size; delete it and run again", path.display());
}
