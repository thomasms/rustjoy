//! Tests of the typed functions (`rustjoy::api`).
//!
//! * Each function gives the same tape as the matching one-module deck
//!   through the `rustjoy` command, and its listing is the module part of
//!   the deck listing.
//! * The `pu241-unresr` example as function calls (moder, reconr, broadr,
//!   unresr) gives the NJOY2016 reference tapes.
//! * The nis deck (moder, reconr, broadr, unresr, heatr two times, gaspr) as
//!   function calls gives the same tapes as the deck.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

mod common;
use common::{mask_tape, mask_text, sha256_hex};

use rustjoy::api::{self, BroadrOpts, DataKind, HeatrOpts, ReconrOpts, SelectOpts, TapeOutput, UnresrOpts};
use rustjoy::deck::Options;
use rustjoy::tape::{Mode, Tape};

fn examples_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("examples")
}

fn endf(file: &str) -> Tape {
    Tape::from_file(examples_dir().join("endf").join(file), Mode::Text).unwrap()
}

fn opts() -> Options {
    Options { threads: 2 }
}

/// Run `deck` with the `rustjoy` command in a new directory that holds
/// `inputs`. Returns the masked listing and the tapes that the run wrote.
fn run_deck(test: &str, deck: &str, inputs: &[(&str, &Tape)]) -> (Vec<u8>, BTreeMap<String, Vec<u8>>) {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("api_typed").join(test);
    if dir.exists() {
        // Only the work directory of this test from an earlier run.
        fs::remove_dir_all(&dir).unwrap();
    }
    fs::create_dir_all(&dir).unwrap();
    for (name, t) in inputs {
        t.to_file(dir.join(name)).unwrap();
    }
    fs::write(dir.join("input"), deck).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_rustjoy"))
        .current_dir(&dir)
        .env("NJOY_THREADS", "2")
        .stdin(fs::File::open(dir.join("input")).unwrap())
        .stdout(Stdio::null())
        .status()
        .unwrap();
    assert!(out.success(), "{}: the deck failed", test);
    let mut files = BTreeMap::new();
    for entry in fs::read_dir(&dir).unwrap() {
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_string_lossy().into_owned();
        if name.starts_with("tape") && !inputs.iter().any(|(n, _)| *n == name) {
            files.insert(name, mask_tape(&fs::read(&path).unwrap()));
        }
    }
    let listing = mask_text(&fs::read(dir.join("output")).unwrap());
    fs::remove_dir_all(&dir).unwrap();
    (listing, files)
}

/// The function tapes `outs` are the tapes that the deck wrote (and no
/// other), and the function `listing` is part of the deck listing.
fn check_tapes(test: &str, listing: &[u8], outs: &[(&str, &Tape)], deck: &str, inputs: &[(&str, &Tape)]) {
    let (deck_listing, files) = run_deck(test, deck, inputs);
    let mut names: Vec<&str> = outs.iter().map(|(n, _)| *n).collect();
    names.sort();
    assert_eq!(files.keys().map(|s| s.as_str()).collect::<Vec<_>>(), names, "{}: tapes of the deck", test);
    for (name, t) in outs {
        let t = mask_tape(&t.to_bytes());
        assert!(t == files[*name], "{}: {} is not the same as the deck", test, name);
        assert!(t.len() > 1000, "{}: {} is too short", test, name);
    }
    let l = mask_text(listing);
    assert!(!l.is_empty());
    assert!(deck_listing.windows(l.len()).any(|w| w == &l[..]), "{}: the listing is not part of the deck listing", test);
}

/// The function output `o` is the same as the one-module deck `module`
/// `cards`.
fn check_same_as_deck(
    test: &str,
    o: &TapeOutput,
    out: &str,
    module: &str,
    cards: &str,
    inputs: &[(&str, &Tape)],
) {
    let deck = format!("{}\n{}stop\n", module, cards);
    check_tapes(test, &o.listing, &[(out, &o.tape)], &deck, inputs);
}

#[test]
fn to_binary_and_to_text() {
    let h2 = endf("n-001_H_002-ENDF8.0.endf");
    let b = api::to_binary(&h2, &opts()).unwrap();
    assert_eq!(b.tape.mode, Mode::Binary);
    check_same_as_deck("to_binary", &b, "tape21", "moder", "20 -21/\n", &[("tape20", &h2)]);
    let t = api::to_text(&b.tape, &opts()).unwrap();
    assert_eq!(t.tape.mode, Mode::Text);
    check_same_as_deck("to_text", &t, "tape21", "moder", "-20 21/\n", &[("tape20", &b.tape)]);
}

#[test]
fn select_materials() {
    let h2 = endf("n-001_H_002-ENDF8.0.endf");
    let b10 = api::to_binary(&endf("n-005_B_010-ENDF8.0.endf"), &opts()).unwrap().tape;
    let sel = SelectOpts {
        kind: DataKind::Endf,
        label: "h-2 and b-10, it's a test".into(),
        materials: vec![(0, 128), (1, 525)],
        output: Mode::Text,
    };
    let o = api::select_materials(&[&h2, &b10], &sel, &opts()).unwrap();
    check_same_as_deck(
        "select_materials",
        &o,
        "tape22",
        "moder",
        "1 22/\n'h-2 and b-10, it''s a test'/\n20 128/\n-21 525/\n0/\n",
        &[("tape20", &h2), ("tape21", &b10)],
    );
}

const PU241_LABEL: &str = "pendf tape for pu-241 from endf/b-vi.3";
const PU241_CARDS: [&str; 3] = [
    "94-pu-241 from endf/b-vi.3",
    "processed by the njoy nuclear data processing system",
    "see original endf/b-iv tape for details of evaluation",
];
const PU241_TEMPS: [f64; 3] = [293.6, 900.0, 2100.0];
const PU241_SIGZ: [f64; 7] = [1e10, 1e5, 1e4, 1000.0, 100.0, 10.0, 1.0];

fn pu241_reconr() -> ReconrOpts {
    ReconrOpts {
        label: PU241_LABEL.into(),
        cards: PU241_CARDS.iter().map(|s| s.to_string()).collect(),
        ..ReconrOpts::new(9443, 0.02)
    }
}

fn pu241_broadr() -> BroadrOpts {
    BroadrOpts { bootstrap: true, temp1: Some(0.0), ..BroadrOpts::new(9443, &PU241_TEMPS, 0.02) }
}

fn pu241_unresr() -> UnresrOpts {
    UnresrOpts { print: true, ..UnresrOpts::new(9443, &PU241_TEMPS, &PU241_SIGZ) }
}

/// reconr, broadr and unresr, each against its deck. The deck cards are
/// written by hand, as in `examples/pu241-unresr/input`.
#[test]
fn reconr_broadr_unresr_same_as_deck() {
    let e = endf("e6pu241c");
    let o = api::reconr(&e, &pu241_reconr(), &opts()).unwrap();
    let cards = format!(
        "20 -21/\n'{}'/\n9443 3/\n.02/\n'{}'/\n'{}'/\n'{}'/\n0/\n",
        PU241_LABEL, PU241_CARDS[0], PU241_CARDS[1], PU241_CARDS[2]
    );
    check_same_as_deck("reconr", &o, "tape21", "reconr", &cards, &[("tape20", &e)]);

    // the defaults written out give the same tape
    let o2 = api::reconr(
        &e,
        &ReconrOpts { tempr: Some(0.0), errmax: Some(0.2), errint: Some(0.02 / 20000.0), ..pu241_reconr() },
        &opts(),
    )
    .unwrap();
    assert!(o2.tape == o.tape);

    let pendf = o.tape;
    let b = api::broadr(&e, &pendf, &pu241_broadr(), &opts()).unwrap();
    check_same_as_deck(
        "broadr",
        &b,
        "tape22",
        "broadr",
        "20 -21 -22/\n9443 3 0 1 0/\n.02/\n293.6 900. 2100./\n0/\n",
        &[("tape20", &e), ("tape21", &pendf)],
    );

    let u = api::unresr(&e, &b.tape, &pu241_unresr(), &opts()).unwrap();
    check_same_as_deck(
        "unresr",
        &u,
        "tape22",
        "unresr",
        "20 -21 -22/\n9443 3 7 1/\n293.6 900 2100/\n1.e10 1.e5 1.e4 1000. 100. 10. 1/\n0/\n",
        &[("tape20", &e), ("tape21", &b.tape)],
    );
}

/// The masked SHA-256 and length of each tape in `examples/NAME/reference.txt`.
fn reference(name: &str) -> BTreeMap<String, (String, usize)> {
    let text = fs::read_to_string(examples_dir().join(name).join("reference.txt")).unwrap();
    let mut files = BTreeMap::new();
    for line in text.lines() {
        if let [hash, len, file] = line.split_whitespace().collect::<Vec<_>>().as_slice() {
            files.insert(file.to_string(), (hash.to_string(), len.parse().unwrap()));
        }
    }
    files
}

/// The first four modules of `examples/pu241-unresr` as function calls give
/// the NJOY2016 tapes 21 to 24 of that deck.
#[test]
fn pu241_chain_gives_the_reference_tapes() {
    let refs = reference("pu241-unresr");
    let check = |file: &str, t: &Tape| {
        let b = mask_tape(&t.to_bytes());
        let (hash, len) = &refs[file];
        assert_eq!((sha256_hex(&b), b.len()), (hash.clone(), *len), "{}", file);
    };
    let e = endf("e6pu241c");
    let t21 = api::to_binary(&e, &opts()).unwrap().tape;
    check("tape21", &t21);
    let t22 = api::reconr(&t21, &pu241_reconr(), &opts()).unwrap().tape;
    check("tape22", &t22);
    let t23 = api::broadr(&t21, &t22, &pu241_broadr(), &opts()).unwrap().tape;
    check("tape23", &t23);
    let t24 = api::unresr(&t21, &t23, &pu241_unresr(), &opts()).unwrap().tape;
    check("tape24", &t24);
}

/// An error in a typed function is an `NjoyError`, as with `run_module`.
#[test]
fn typed_error() {
    let e = api::reconr(&endf("n-001_H_002-ENDF8.0.endf"), &ReconrOpts::new(9999, 0.001), &opts()).unwrap_err();
    assert_eq!((e.module.as_str(), e.exit_code), ("reconr", 77));
}

/// The heatr cards of the nis deck (`nisdata/decks.py`), and gaspr, each
/// against its deck.
#[test]
fn heatr_gaspr_same_as_deck() {
    let e = endf("n-050_Sn_119-ENDF8.0.endf");
    let pendf = api::reconr(&e, &ReconrOpts::new(5046, 0.01), &opts()).unwrap().tape;
    let o = HeatrOpts { local: true, iprint: 2, plot: true, ..HeatrOpts::new(5046, &[302, 303, 304, 318, 401, 403, 407]) };
    let h = api::heatr(&e, &pendf, &o, &opts()).unwrap();
    check_tapes(
        "heatr",
        &h.listing,
        &[("tape22", &h.tape), ("tape23", h.plot.as_ref().unwrap())],
        "heatr\n20 -21 -22 23\n5046 7 0 0 1 2/\n302 303 304 318 401 403 407/\nstop\n",
        &[("tape20", &e), ("tape21", &pendf)],
    );
    // a user Q value and the displacement energy, without a plot
    let o = HeatrOpts { q_values: vec![(102, 6.5e6)], ed: Some(25.0), ..HeatrOpts::new(5046, &[302, 444]) };
    let h = api::heatr(&e, &pendf, &o, &opts()).unwrap();
    assert!(h.plot.is_none());
    check_tapes(
        "heatr_q",
        &h.listing,
        &[("tape22", &h.tape)],
        "heatr\n20 -21 -22/\n5046 2 1 0 0 0 25/\n302 444/\n102/\n6.5e6/\nstop\n",
        &[("tape20", &e), ("tape21", &pendf)],
    );
    let g = api::gaspr(&e, &h.tape, &opts()).unwrap();
    check_same_as_deck("gaspr", &g, "tape22", "gaspr", "20 -21 -22\n", &[("tape20", &e), ("tape21", &h.tape)]);
}

/// The NJOY deck of nis (`nisdata/decks.py`, `njoy(mat)`), as in nis.
fn nis_deck(mat: i32, temperature: f64) -> String {
    format!(
        "moder\n20 -21\nreconr\n-21 -22\n'pendf for material {mat}'/\n{mat}/\n0.001/\n0/\nmoder\n-22 36\n\
         broadr\n-21 -22 -23\n{mat} 1/\n0.001/\n{temperature}/\n0/\n\
         unresr\n-21 -23 -24\n{mat} 1 1 0/\n{temperature}/\n1.e+10/\n0/\nmoder\n-24 32\n\
         heatr\n-21 -24 -26 30\n{mat} 7 0 0 1 2/\n302 303 304 318 401 403 407/\n\
         heatr\n-21 -26 -27 33\n{mat} 6 0 0 1 2/\n442 443 444 445 446 447/\n\
         gaspr\n-21 -27 -29\nmoder\n-29 35/\nstop\n"
    )
}

/// The whole nis deck as function calls gives the same tapes as the deck
/// through the `rustjoy` command (the final PENDF tape is tape35).
#[test]
fn nis_deck_as_function_calls() {
    let (mat, temperature) = (5046, 293.6);
    let e = endf("n-050_Sn_119-ENDF8.0.endf");
    let o = opts();
    let t21 = api::to_binary(&e, &o).unwrap();
    let t22 = api::reconr(&t21.tape, &ReconrOpts { label: format!("pendf for material {}", mat), ..ReconrOpts::new(mat, 0.001) }, &o).unwrap();
    let t36 = api::to_text(&t22.tape, &o).unwrap();
    let t23 = api::broadr(&t21.tape, &t22.tape, &BroadrOpts::new(mat, &[temperature], 0.001), &o).unwrap();
    let t24 = api::unresr(&t21.tape, &t23.tape, &UnresrOpts::new(mat, &[temperature], &[1e10]), &o).unwrap();
    let t32 = api::to_text(&t24.tape, &o).unwrap();
    let h1 = HeatrOpts { local: true, iprint: 2, plot: true, ..HeatrOpts::new(mat, &[302, 303, 304, 318, 401, 403, 407]) };
    let t26 = api::heatr(&t21.tape, &t24.tape, &h1, &o).unwrap();
    let h2 = HeatrOpts { local: true, iprint: 2, plot: true, ..HeatrOpts::new(mat, &[442, 443, 444, 445, 446, 447]) };
    let t27 = api::heatr(&t21.tape, &t26.tape, &h2, &o).unwrap();
    let t29 = api::gaspr(&t21.tape, &t27.tape, &o).unwrap();
    let t35 = api::to_text(&t29.tape, &o).unwrap();

    let (_, files) = run_deck("nis", &nis_deck(mat, temperature), &[("tape20", &e)]);
    let tapes: [(&str, &Tape); 12] = [
        ("tape21", &t21.tape),
        ("tape22", &t22.tape),
        ("tape23", &t23.tape),
        ("tape24", &t24.tape),
        ("tape26", &t26.tape),
        ("tape27", &t27.tape),
        ("tape29", &t29.tape),
        ("tape30", t26.plot.as_ref().unwrap()),
        ("tape32", &t32.tape),
        ("tape33", t27.plot.as_ref().unwrap()),
        ("tape35", &t35.tape),
        ("tape36", &t36.tape),
    ];
    let names: Vec<&str> = tapes.iter().map(|(n, _)| *n).collect();
    assert_eq!(files.keys().map(|s| s.as_str()).collect::<Vec<_>>(), names);
    for (name, t) in tapes {
        assert!(mask_tape(&t.to_bytes()) == files[name], "{} is not the same as the deck", name);
    }
}
