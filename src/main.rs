//! `rustjoy`: a Rust port of the MODER, RECONR, BROADR, HEATR, THERMR,
//! UNRESR, GASPR, PURR, LEAPR, MIXR, RESXSR, DTFR, GAMINR, GROUPR and
//! POWR modules of NJOY2016.
//!
//! Usage is the same as `njoy`: the input deck is read from standard input,
//! the listing is written to the file `output`, terminal messages go to
//! standard output, and ENDF/PENDF tapes are `tapeNN` files in the current
//! directory. Only the `moder`, `reconr`, `broadr`, `heatr`, `thermr`,
//! `unresr`, `gaspr`, `purr`, `leapr`, `mixr`, `resxsr`,
//! `dtfr`, `gaminr`, `groupr` and `powr` modules (and `--` comment cards)
//! are supported.

use rustjoy::deck::{DeckState, Options};
use rustjoy::{ffmt, fio, tape, util};

use std::io::Read;
use std::panic::{catch_unwind, resume_unwind, AssertUnwindSafe};
use std::path::Path;

const VERS: &str = "2016.80 ";
const VDAY: &str = "08Oct26 ";
const LAB: &str = "lanl t2 ";
const MX: &str = "        ";

fn main() {
    let mut input = Vec::new();
    std::io::stdin().read_to_end(&mut input).expect("reading standard input");
    // A tape is read from its file the first time a unit opens it.
    let tapes = tape::TapeStore::with_source(Box::new(|name| std::fs::read(name).ok()));
    let io = fio::Io::new(input, tapes);
    let opts = Options { threads: util::threads_from_env() };
    let mut deck = DeckState::new(io, &opts);

    let date = util::dater();
    let time = util::wclock();
    let star77 = "*".repeat(77);
    let hdr = format!(
        "1{s}\n \
         *{b41}*{b14}*{b18}*\n \
         *   $$   $$       $$   $$$$$   $$    $$   *{b14}*  vers: {v}  *\n \
         *   $$$  $$       $$  $$$$$$$   $$  $$    *  nuclear     *  vday: {vd}  *\n \
         *   $$$$ $$       $$  $$   $$    $$$$     *  data        *  site: {l}  *\n \
         *   $$ $$$$  $$   $$  $$   $$     $$      *  processing  *  mach: {m}  *\n \
         *   $$  $$$  $$$$$$$  $$$$$$$     $$      *  system      *  date: {d}  *\n \
         *   $$   $$   $$$$$    $$$$$      $$      *{b14}*  time: {t}  *\n \
         *{b41}*{b14}*{b18}*\n \
         {s}",
        s = star77,
        b41 = " ".repeat(41),
        b14 = " ".repeat(14),
        b18 = " ".repeat(18),
        v = VERS,
        vd = VDAY,
        l = LAB,
        m = MX,
        d = date,
        t = time
    );
    deck.ctx.io.so(&hdr);
    deck.ctx.io.se(&format!("\n njoy {} {}{}{} {}\n {}", VERS, VDAY, " ".repeat(38), date, time, star77));

    let r = match catch_unwind(AssertUnwindSafe(|| run_deck(&mut deck))) {
        Ok(r) => r,
        Err(p) => match p.downcast::<fio::Exit>() {
            // an error outside a module (the end of the input)
            Ok(e) => Err(*e),
            // a panic (a bug): the files of the units that were closed are
            // written, as they were written at the close
            Err(p) => {
                deck.ctx.io.tapes.write_changes_to(Path::new("."));
                resume_unwind(p);
            }
        },
    };
    match r {
        Ok(()) => {
            let secs = deck.ctx.timer();
            deck.ctx.io.se(&format!("{}{}s\n {}", " ".repeat(69), ffmt::f(secs, 8, 1), star77));
            finish(&mut deck.ctx.io);
        }
        // `error` (stop 77) or a run-time error of the Fortran library
        Err(e) => {
            finish(&mut deck.ctx.io);
            eprintln!("{}", e.message);
            std::process::exit(e.code);
        }
    }
}

/// The end of the program: write the listing, and the tapes that the run
/// wrote or deleted (with the units that are still open).
fn finish(io: &mut fio::Io) {
    io.flush_all();
    let _ = std::fs::write("output", &io.out);
    io.tapes.write_changes_to(Path::new("."));
}

/// Run the modules of the deck up to `stop`. The modules share one
/// `DeckState`, as in NJOY2016. The first error stops the deck.
fn run_deck(deck: &mut DeckState) -> Result<(), fio::Exit> {
    loop {
        let v = deck.ctx.io.input.read(&[fio::Kind::Char(6)]);
        // a null value leaves the variable unchanged (blank on first read)
        let module = match &v[0] {
            Some(x) => x.chars(),
            None => "      ".to_string(),
        };
        let m = module.trim_end();
        if m == "stop" {
            return Ok(());
        }
        deck.run_module(m)?;
    }
}
