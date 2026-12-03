//! Compare the RECENT and SIGMA1 ports with the PREPRO Fortran programs.
//!
//! Each `examples/prepro-NAME/` directory holds `LINEAR.OUT` (made by the
//! Fortran LINEAR from an ENDF file in `examples/endf/`), the input files
//! `RECENT.INP` and `SIGMA1.INP` (the cards that the nis pipeline uses) and
//! `reference.txt`. A test copies these files to a new work directory, runs
//! `recent` and then `sigma1` there, and compares with PREPRO byte for byte:
//! the exit status and standard output of each program, the listings
//! (`RECENT.LST`, `SIGMA1.LST`) and the tapes (`RECENT.OUT`, `SIGMA1.OUT`).
//!
//! Only the execution times (lines that end in `Seconds`) are masked.
//!
//! * Stored: `reference.txt` holds a SHA-256 checksum of each PREPRO
//!   output, made with PREPRO 2026-1 (gfortran -O2, Linux x86-64).
//! * Live: with `PREPRO=/dir` (a directory with the Fortran `recent` and
//!   `sigma1`), the test also runs PREPRO and compares the files directly.
//!   `RUSTJOY_LIVE_ONLY=1` then skips the stored checksums, and
//!   `RUSTJOY_UPDATE_REFERENCES=1` writes `reference.txt` again from the
//!   PREPRO results.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

mod common;
use common::sha256_hex;

macro_rules! cases {
    ($($test:ident => $dir:literal,)*) => {
        $(
            #[test]
            fn $test() {
                check($dir);
            }
        )*
    };
}

cases! {
    prepro_sn119 => "prepro-sn119",
    prepro_pu241 => "prepro-pu241",
}

const INPUTS: &[&str] = &["LINEAR.OUT", "RECENT.INP", "SIGMA1.INP"];
const OUTPUTS: &[&str] = &["RECENT.LST", "RECENT.OUT", "SIGMA1.LST", "SIGMA1.OUT"];

/// Exit status and masked output files by name.
type Run = BTreeMap<String, Vec<u8>>;

fn check(name: &str) {
    let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples").join(name);
    let work = Path::new(env!("CARGO_TARGET_TMPDIR")).join("prepro").join(name);
    if work.exists() {
        // Only the work directory of this case from an earlier run.
        fs::remove_dir_all(&work).unwrap();
    }
    let rust = run(
        Path::new(env!("CARGO_BIN_EXE_recent")),
        Path::new(env!("CARGO_BIN_EXE_sigma1")),
        &src,
        &work.join("rust"),
    );
    let mut errors = Vec::new();
    let live_only = std::env::var_os("PREPRO").is_some() && std::env::var_os("RUSTJOY_LIVE_ONLY").is_some();

    if let Some(dir) = std::env::var_os("PREPRO") {
        let dir = PathBuf::from(dir);
        let fortran = run(&dir.join("recent"), &dir.join("sigma1"), &src, &work.join("fortran"));
        for (f, b) in &fortran {
            match rust.get(f) {
                None => errors.push(format!("{}: missing", f)),
                Some(r) if r != b => errors.push(format!("{}: differs from PREPRO", f)),
                _ => {}
            }
        }
        if std::env::var_os("RUSTJOY_UPDATE_REFERENCES").is_some() {
            fs::write(src.join("reference.txt"), reference_text(&fortran)).unwrap();
        }
    }
    if !live_only {
        match fs::read_to_string(src.join("reference.txt")) {
            Ok(text) => {
                for line in text.lines().filter(|l| !l.starts_with('#')) {
                    let v: Vec<&str> = line.split_whitespace().collect();
                    let (hash, len, f) = (v[0], v[1], v[2]);
                    match rust.get(f) {
                        None => errors.push(format!("{}: missing", f)),
                        Some(b) if sha256_hex(b) != hash || b.len().to_string() != len => {
                            errors.push(format!("{}: differs from the stored PREPRO result", f))
                        }
                        _ => {}
                    }
                }
            }
            Err(_) => errors.push(format!("examples/{}/reference.txt is missing", name)),
        }
    }

    if errors.is_empty() {
        fs::remove_dir_all(&work).unwrap();
    } else {
        panic!("{}: the port differs from PREPRO\n  {}\nThe files are in {}", name, errors.join("\n  "), work.display());
    }
}

/// Run RECENT and then SIGMA1 in `dir` on a copy of the inputs in `src`.
fn run(recent: &Path, sigma1: &Path, src: &Path, dir: &Path) -> Run {
    fs::create_dir_all(dir).unwrap();
    for f in INPUTS {
        fs::copy(src.join(f), dir.join(f)).unwrap();
    }
    let mut files = Run::new();
    for (prog, tag) in [(recent, "recent"), (sigma1, "sigma1")] {
        let out = Command::new(prog)
            .current_dir(dir)
            .output()
            .unwrap_or_else(|e| panic!("cannot run {}: {}", prog.display(), e));
        files.insert(format!("{}.status", tag), out.status.code().unwrap_or(-1).to_string().into_bytes());
        files.insert(format!("{}.stdout", tag), mask(&out.stdout));
    }
    for f in OUTPUTS {
        if let Ok(b) = fs::read(dir.join(f)) {
            files.insert(f.to_string(), mask(&b));
        }
    }
    files
}

/// Mask the digits of the execution times (lines that end in `Seconds`).
fn mask(b: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(b.len());
    for line in b.split_inclusive(|&c| c == b'\n') {
        let body = line.strip_suffix(b"\n").unwrap_or(line);
        let body = body.strip_suffix(b"\r").unwrap_or(body);
        if body.trim_ascii_end().ends_with(b"Seconds") {
            out.extend(line.iter().map(|&c| if c.is_ascii_digit() { b'#' } else { c }));
        } else {
            out.extend_from_slice(line);
        }
    }
    out
}

fn reference_text(run: &Run) -> String {
    let mut s = String::from(
        "# PREPRO results for this case, checked by tests/prepro.rs.\n\
         # Made with PREPRO 2026-1 (gfortran -O2, Linux x86-64).\n\
         # Each line: SHA-256 of the masked bytes, length in bytes, file name.\n",
    );
    for (name, bytes) in run {
        s += &format!("{} {} {}\n", sha256_hex(bytes), bytes.len(), name);
    }
    s
}

#[test]
fn mask_only_changes_time_lines() {
    let t = b" RECENT   Total Execution Time                0.33 Seconds\n 1.23 MAT\n";
    assert_eq!(mask(t), b" RECENT   Total Execution Time                #.## Seconds\n 1.23 MAT\n".to_vec());
}
