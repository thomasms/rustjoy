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

use rustjoy::{
    broadr, dtfr, endf, ffmt, fio, gaminr, gaspr, groupr, heatr, leapr, mixr, moder, powr, purr, reconr, resxsr,
    tape, thermr, unresr, util,
};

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
    let mut ctx = endf::Ctx::new(io);
    ctx.npage = (ctx.npage / 102) * 102;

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
    ctx.io.so(&hdr);
    ctx.io.se(&format!("\n njoy {} {}{}{} {}\n {}", VERS, VDAY, " ".repeat(38), date, time, star77));

    match catch_unwind(AssertUnwindSafe(|| run_deck(&mut ctx))) {
        Ok(()) => {
            let secs = ctx.timer();
            ctx.io.se(&format!("{}{}s\n {}", " ".repeat(69), ffmt::f(secs, 8, 1), star77));
            finish(&mut ctx);
        }
        Err(p) => match p.downcast::<fio::Exit>() {
            // `error` (stop 77) or a run-time error of the Fortran library
            Ok(e) => {
                finish(&mut ctx);
                eprintln!("{}", e.message);
                std::process::exit(e.code);
            }
            // a panic (a bug): the files of the units that were closed are
            // written, as they were written at the close
            Err(p) => {
                ctx.io.tapes.write_changes_to(Path::new("."));
                resume_unwind(p);
            }
        },
    }
}

/// The end of the program: write the listing, and the tapes that the run
/// wrote or deleted (with the units that are still open).
fn finish(ctx: &mut endf::Ctx) {
    ctx.io.flush_all();
    let _ = std::fs::write("output", &ctx.io.out);
    ctx.io.tapes.write_changes_to(Path::new("."));
}

/// Run the modules of the deck up to `stop`.
fn run_deck(ctx: &mut endf::Ctx) {
    let mut rc = reconr::Reconr::new();
    let mut br = broadr::Broadr::new();
    let mut ht = heatr::Heatr::new();
    let mut md = moder::Moder::new();
    let mut tm = thermr::Thermr::new();
    let mut ur = unresr::Unresr::new();
    let mut pu = purr::Purr::new();
    let mut lp = leapr::Leapr::new();
    let mut mx = mixr::Mixr::new();
    let mut rx = resxsr::Resxsr::new();
    let mut dt = dtfr::Dtfr::new();
    let mut gm = gaminr::Gaminr::new();
    let mut gr = groupr::Groupr::new();
    let mut pw = powr::Powr::new();
    loop {
        let v = ctx.io.input.read(&[fio::Kind::Char(6)]);
        // a null value leaves the variable unchanged (blank on first read)
        let module = match &v[0] {
            Some(x) => x.chars(),
            None => "      ".to_string(),
        };
        let m = module.trim_end();
        if m == "stop" {
            break;
        }
        match m {
            "reconr" => {
                rc.reconr(ctx);
            }
            "broadr" => {
                br.broadr(ctx);
            }
            "heatr" => {
                ht.heatr(ctx);
            }
            "moder" => {
                md.moder(ctx);
            }
            "thermr" => {
                tm.thermr(ctx);
            }
            "unresr" => {
                ur.unresr(ctx);
            }
            "gaspr" => {
                gaspr::gaspr(ctx);
            }
            "purr" => {
                pu.purr(ctx);
            }
            "leapr" => {
                lp.leapr(ctx);
            }
            "mixr" => {
                mx.mixr(ctx);
            }
            "resxsr" => {
                rx.resxsr(ctx);
            }
            "dtfr" => {
                dt.dtfr(ctx);
            }
            "groupr" => {
                gr.groupr(ctx);
            }
            "powr" => {
                pw.powr(ctx);
            }
            "gaminr" => {
                gm.gaminr(ctx);
            }
            "--" => {}
            _ => {
                let strng = format!("illegal module name---{}", ffmt::a(&module, 6));
                ctx.error("njoy", &strng, " ");
            }
        }
    }
}
