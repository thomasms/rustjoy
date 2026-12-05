//! Typed functions for the NJOY modules.
//!
//! Each function takes the input tapes and an options struct, writes the
//! input cards that a deck would hold, and runs the module with
//! [`deck::run_module`]. So the module reads its input in the same way as in
//! a deck, and the result is the same as the deck through the `rustjoy`
//! command (and NJOY2016).
//!
//! The functions use fixed unit numbers: the input tapes are on units 20,
//! 21, ... and the output tape is on the next unit. The sign of a unit (the
//! tape mode: text or binary) comes from the input tape or from the options.
//! The listing shows these unit numbers.
//!
//! An option that is `None` is left out of the cards (a null value), so the
//! module uses its own default, as in a deck.

use crate::deck::{self, NjoyError, Options, Output};
use crate::tape::{Mode, Tape};

/// The result of a function that writes one tape.
#[derive(Clone, Debug)]
pub struct TapeOutput {
    /// The output tape.
    pub tape: Tape,
    /// The listing (the `output` file of NJOY), without the banner.
    pub listing: Vec<u8>,
    /// The terminal output (standard output of NJOY).
    pub terminal: Vec<u8>,
}

// ---------------------------------------------------------------------------
// Card writing

/// The unit number `n` with the sign of `mode` (+ text, - binary).
fn unit(n: i32, mode: Mode) -> i32 {
    match mode {
        Mode::Text => n,
        Mode::Binary => -n,
    }
}

/// A real number as the shortest text that reads back as the same `f64`.
fn real(x: f64) -> String {
    format!("{:e}", x)
}

/// A string in quotes; a quote in the text is written two times.
fn quoted(s: &str) -> String {
    format!("'{}'", s.replace('\'', "''"))
}

/// One card of values; `None` is a null value. Nulls at the end are left
/// out, and the card ends with `/`.
fn card(values: &[Option<String>]) -> String {
    let n = values.iter().rposition(|v| v.is_some()).map_or(0, |i| i + 1);
    let v: Vec<&str> = values[..n].iter().map(|v| v.as_deref().unwrap_or("")).collect();
    format!("{}/\n", v.join(","))
}

/// A list of reals, 5 on each line (a list-directed read goes on to the next
/// line), ended with `/`.
fn reals(values: &[f64]) -> String {
    let lines: Vec<String> =
        values.chunks(5).map(|c| c.iter().map(|&x| real(x)).collect::<Vec<_>>().join(" ")).collect();
    format!("{}/\n", lines.join("\n"))
}

fn int(i: i32) -> Option<String> {
    Some(i.to_string())
}

fn opt_real(x: Option<f64>) -> Option<String> {
    x.map(real)
}

/// Run `module` with `cards` on `inputs` (on units 20, 21, ...).
fn run_all(module: &str, cards: &str, inputs: &[&Tape], opts: &Options) -> Result<Output, NjoyError> {
    let tapes = inputs.iter().enumerate().map(|(i, t)| (format!("tape{}", 20 + i), (*t).clone()));
    deck::run_module(module, cards, tapes, opts)
}

/// Take the tape on unit `u` out of `o` (an empty tape if the module did not
/// write it).
fn take(o: &mut Output, u: i32) -> Tape {
    let mode = if u < 0 { Mode::Binary } else { Mode::Text };
    o.tapes.remove(&format!("tape{}", u.abs())).unwrap_or_else(|| Tape::new(mode))
}

/// Run `module` with `cards` on `inputs` (on units 20, 21, ...) and take the
/// tape on unit `out`.
fn run(module: &str, cards: &str, inputs: &[&Tape], out: i32, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let mut o = run_all(module, cards, inputs, opts)?;
    let tape = take(&mut o, out);
    Ok(TapeOutput { tape, listing: o.listing, terminal: o.terminal })
}

// ---------------------------------------------------------------------------
// moder

/// The tape as a binary (blocked binary, NJOY mode) tape: `moder 20 -21`.
/// The tape can be ENDF, PENDF, GENDF or an errorr output tape.
pub fn to_binary(tape: &Tape, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let cards = format!("{} -21/\n", unit(20, tape.mode));
    run("moder", &cards, &[tape], -21, opts)
}

/// The tape as a text (ENDF format) tape: `moder 20 21`.
pub fn to_text(tape: &Tape, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let cards = format!("{} 21/\n", unit(20, tape.mode));
    run("moder", &cards, &[tape], 21, opts)
}

/// The kind of data for [`select_materials`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DataKind {
    /// ENDF or PENDF tapes (`nin=1`).
    Endf,
    /// GENDF tapes (`nin=2`).
    Gendf,
    /// errorr output (covariance) tapes (`nin=3`).
    Covariance,
}

/// Options for [`select_materials`].
#[derive(Clone, Debug)]
pub struct SelectOpts {
    /// The kind of data on the tapes.
    pub kind: DataKind,
    /// The tape label of the output tape (66 characters).
    pub label: String,
    /// The materials to copy, in order: (index in `tapes`, MAT). For ENDF
    /// data, the MAT numbers must increase.
    pub materials: Vec<(usize, i32)>,
    /// The mode of the output tape.
    pub output: Mode,
}

/// Copy the given materials from one or more tapes to a new tape, with a
/// mode change if the modes are not the same (moder with `nin` 1, 2 or 3).
/// Tape `i` of `tapes` is on unit `20+i`; the output is on unit
/// `20+tapes.len()`.
pub fn select_materials(tapes: &[&Tape], sel: &SelectOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    assert!(tapes.len() <= 70, "select_materials: more than 70 tapes");
    let out = unit(20 + tapes.len() as i32, sel.output);
    let kind = match sel.kind {
        DataKind::Endf => 1,
        DataKind::Gendf => 2,
        DataKind::Covariance => 3,
    };
    let mut cards = format!("{} {}/\n{}/\n", kind, out, quoted(&sel.label));
    for &(i, mat) in &sel.materials {
        let t = tapes.get(i).unwrap_or_else(|| panic!("select_materials: no tape {}", i));
        cards.push_str(&format!("{} {}/\n", unit(20 + i as i32, t.mode), mat));
    }
    cards.push_str("0/\n");
    run("moder", &cards, tapes, out, opts)
}

// ---------------------------------------------------------------------------
// reconr

/// Options for [`reconr`] (the NJOY input cards 2 to 6, for one material).
#[derive(Clone, Debug)]
pub struct ReconrOpts {
    /// The material to reconstruct.
    pub mat: i32,
    /// The fractional reconstruction tolerance.
    pub err: f64,
    /// The label of the new PENDF tape (66 characters).
    pub label: String,
    /// The reconstruction temperature in K (NJOY default 0).
    pub tempr: Option<f64>,
    /// The tolerance when the resonance-integral criterion is satisfied
    /// (NJOY default `10*err`).
    pub errmax: Option<f64>,
    /// The maximum resonance-integral error per grid point, in barns (NJOY
    /// default `err/20000`).
    pub errint: Option<f64>,
    /// Descriptive cards for MF1/MT451 (66 characters each).
    pub cards: Vec<String>,
    /// Energy grid points to add.
    pub grid: Vec<f64>,
    /// The mode of the output PENDF tape.
    pub output: Mode,
}

impl ReconrOpts {
    /// The options for `mat` with the tolerance `err`, a blank label and a
    /// binary output tape; the other values are the NJOY defaults.
    pub fn new(mat: i32, err: f64) -> ReconrOpts {
        ReconrOpts {
            mat,
            err,
            label: String::new(),
            tempr: None,
            errmax: None,
            errint: None,
            cards: Vec::new(),
            grid: Vec::new(),
            output: Mode::Binary,
        }
    }
}

/// Reconstruct pointwise cross sections from the ENDF tape (unit 20); the
/// PENDF tape is on unit 21.
pub fn reconr(endf: &Tape, o: &ReconrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let out = unit(21, o.output);
    let mut cards = format!("{} {}/\n{}/\n", unit(20, endf.mode), out, quoted(&o.label));
    cards.push_str(&card(&[int(o.mat), int(o.cards.len() as i32), int(o.grid.len() as i32)]));
    cards.push_str(&card(&[Some(real(o.err)), opt_real(o.tempr), opt_real(o.errmax), opt_real(o.errint)]));
    for c in &o.cards {
        cards.push_str(&format!("{}/\n", quoted(c)));
    }
    if !o.grid.is_empty() {
        cards.push_str(&reals(&o.grid));
    }
    cards.push_str("0/\n");
    run("reconr", &cards, &[endf], out, opts)
}

// ---------------------------------------------------------------------------
// broadr

/// Options for [`broadr`] (the NJOY input cards 2 to 4, for one material).
#[derive(Clone, Debug)]
pub struct BroadrOpts {
    /// The material to broaden and thin.
    pub mat: i32,
    /// The final temperatures in K.
    pub temperatures: Vec<f64>,
    /// The fractional tolerance for thinning.
    pub errthn: f64,
    /// Continue to broaden an existing PENDF tape (`istart`).
    pub restart: bool,
    /// Broaden each temperature from the one before it (`istrap`).
    pub bootstrap: bool,
    /// The starting temperature on the input PENDF tape, in K (NJOY
    /// default 0).
    pub temp1: Option<f64>,
    /// The maximum energy for broadening and thinning (NJOY default: see
    /// the NJOY manual).
    pub thnmax: Option<f64>,
    /// The tolerance when the integral criterion is satisfied (NJOY default
    /// `10*errthn`).
    pub errmax: Option<f64>,
    /// The integral thinning parameter (NJOY default `errthn/20000`).
    pub errint: Option<f64>,
}

impl BroadrOpts {
    /// The options for `mat` at `temperatures` with the tolerance `errthn`;
    /// the other values are the NJOY defaults.
    pub fn new(mat: i32, temperatures: &[f64], errthn: f64) -> BroadrOpts {
        BroadrOpts {
            mat,
            temperatures: temperatures.to_vec(),
            errthn,
            restart: false,
            bootstrap: false,
            temp1: None,
            thnmax: None,
            errmax: None,
            errint: None,
        }
    }
}

/// Doppler-broaden and thin the PENDF tape (unit 21; the ENDF tape is on
/// unit 20). The output PENDF tape (unit 22) has the mode of the input
/// PENDF tape.
pub fn broadr(endf: &Tape, pendf: &Tape, o: &BroadrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let out = unit(22, pendf.mode);
    let mut cards = format!("{} {} {}/\n", unit(20, endf.mode), unit(21, pendf.mode), out);
    cards.push_str(&card(&[
        int(o.mat),
        int(o.temperatures.len() as i32),
        int(o.restart as i32),
        int(o.bootstrap as i32),
        opt_real(o.temp1),
    ]));
    cards.push_str(&card(&[Some(real(o.errthn)), opt_real(o.thnmax), opt_real(o.errmax), opt_real(o.errint)]));
    cards.push_str(&reals(&o.temperatures));
    cards.push_str("0/\n");
    run("broadr", &cards, &[endf, pendf], out, opts)
}

// ---------------------------------------------------------------------------
// unresr

/// Options for [`unresr`] (the NJOY input cards 2 to 4, for one material).
#[derive(Clone, Debug)]
pub struct UnresrOpts {
    /// The material to process.
    pub mat: i32,
    /// The temperatures in K.
    pub temperatures: Vec<f64>,
    /// The sigma zero values in barns (including infinity, for example
    /// `1e10`).
    pub sigma_zeros: Vec<f64>,
    /// Print more in the listing (`iprint=1`).
    pub print: bool,
}

impl UnresrOpts {
    pub fn new(mat: i32, temperatures: &[f64], sigma_zeros: &[f64]) -> UnresrOpts {
        UnresrOpts { mat, temperatures: temperatures.to_vec(), sigma_zeros: sigma_zeros.to_vec(), print: false }
    }
}

/// Unresolved-resonance self-shielded cross sections (the ENDF tape is on
/// unit 20, the PENDF tape on unit 21). The output PENDF tape (unit 22) has
/// the mode of the input PENDF tape.
pub fn unresr(endf: &Tape, pendf: &Tape, o: &UnresrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let out = unit(22, pendf.mode);
    let mut cards = format!("{} {} {}/\n", unit(20, endf.mode), unit(21, pendf.mode), out);
    cards.push_str(&card(&[
        int(o.mat),
        int(o.temperatures.len() as i32),
        int(o.sigma_zeros.len() as i32),
        int(o.print as i32),
    ]));
    cards.push_str(&reals(&o.temperatures));
    cards.push_str(&reals(&o.sigma_zeros));
    cards.push_str("0/\n");
    run("unresr", &cards, &[endf, pendf], out, opts)
}

// ---------------------------------------------------------------------------
// heatr

/// Options for [`heatr`] (the NJOY input cards 2 to 5).
#[derive(Clone, Debug)]
pub struct HeatrOpts {
    /// The material to process.
    pub mat: i32,
    /// The MT numbers of the partial kermas (`mtk`: 302, 303, 304, 318,
    /// 401, 442 to 447, ...). The total (MT301) is always given.
    pub partial_kermas: Vec<i32>,
    /// User Q values: (MT, Q in eV). A variable Q (Q >= 99e6, with a TAB1
    /// card) is not supported here.
    pub q_values: Vec<(i32, f64)>,
    /// The number of temperatures to process (0: all on the PENDF tape).
    pub ntemp: i32,
    /// Gamma rays are deposited locally (`local=1`), not transported.
    pub local: bool,
    /// The print option: 0 min, 1 max, 2 check.
    pub iprint: i32,
    /// The displacement energy for damage, in eV (NJOY default: from a
    /// table).
    pub ed: Option<f64>,
    /// Write the graphical check output (`nplot`, unit 23, text).
    pub plot: bool,
}

impl HeatrOpts {
    /// The options for `mat` with the partial kermas `partial_kermas`; the
    /// other values are the NJOY defaults.
    pub fn new(mat: i32, partial_kermas: &[i32]) -> HeatrOpts {
        HeatrOpts {
            mat,
            partial_kermas: partial_kermas.to_vec(),
            q_values: Vec::new(),
            ntemp: 0,
            local: false,
            iprint: 0,
            ed: None,
            plot: false,
        }
    }
}

/// The result of [`heatr`].
#[derive(Clone, Debug)]
pub struct HeatrOutput {
    /// The output PENDF tape.
    pub tape: Tape,
    /// The graphical check output (when `HeatrOpts::plot` is set).
    pub plot: Option<Tape>,
    /// The listing, without the banner.
    pub listing: Vec<u8>,
    /// The terminal output.
    pub terminal: Vec<u8>,
}

/// Heating (KERMA) and damage energy production (the ENDF tape is on unit
/// 20, the PENDF tape on unit 21). The output PENDF tape (unit 22) has the
/// mode of the input PENDF tape.
pub fn heatr(endf: &Tape, pendf: &Tape, o: &HeatrOpts, opts: &Options) -> Result<HeatrOutput, NjoyError> {
    assert!(o.q_values.iter().all(|&(_, q)| q < 99e6), "heatr: a variable Q value is not supported");
    let out = unit(22, pendf.mode);
    let nplot = if o.plot { 23 } else { 0 };
    let mut cards = format!("{} {} {} {}/\n", unit(20, endf.mode), unit(21, pendf.mode), out, nplot);
    cards.push_str(&card(&[
        int(o.mat),
        int(o.partial_kermas.len() as i32),
        int(o.q_values.len() as i32),
        int(o.ntemp),
        int(o.local as i32),
        int(o.iprint),
        opt_real(o.ed),
    ]));
    if !o.partial_kermas.is_empty() {
        let mts: Vec<String> = o.partial_kermas.iter().map(|m| m.to_string()).collect();
        cards.push_str(&format!("{}/\n", mts.join(" ")));
    }
    if !o.q_values.is_empty() {
        let mts: Vec<String> = o.q_values.iter().map(|(m, _)| m.to_string()).collect();
        cards.push_str(&format!("{}/\n", mts.join(" ")));
        let qs: Vec<f64> = o.q_values.iter().map(|&(_, q)| q).collect();
        cards.push_str(&reals(&qs));
    }
    let mut r = run_all("heatr", &cards, &[endf, pendf], opts)?;
    let tape = take(&mut r, out);
    let plot = if o.plot { Some(take(&mut r, nplot)) } else { None };
    Ok(HeatrOutput { tape, plot, listing: r.listing, terminal: r.terminal })
}

// ---------------------------------------------------------------------------
// gaspr

/// Gas production (MT203 to MT207) (the ENDF tape is on unit 20, the PENDF
/// tape on unit 21). The output PENDF tape (unit 22) has the mode of the
/// input PENDF tape.
pub fn gaspr(endf: &Tape, pendf: &Tape, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let out = unit(22, pendf.mode);
    let cards = format!("{} {} {}/\n", unit(20, endf.mode), unit(21, pendf.mode), out);
    run("gaspr", &cards, &[endf, pendf], out, opts)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reals_read_back_the_same() {
        let xs = [0.001, 0.02, 293.6, 900.0, 1e10, 1e-6, 0.1 + 0.2, 2.5e-5, 6.5e6, 1.0 / 3.0, 5e-324, 1.7976931348623157e308];
        for x in xs {
            let s = real(x);
            assert_eq!(crate::ffmt::read_f(s.as_bytes(), 0).unwrap(), x, "{}", s);
            assert_eq!(crate::ffmt::read_f(real(-x).as_bytes(), 0).unwrap(), -x, "{}", s);
        }
    }

    #[test]
    fn cards_with_nulls() {
        assert_eq!(card(&[int(5), None, Some("x".into()), None]), "5,,x/\n");
        assert_eq!(card(&[int(5), None]), "5/\n");
        assert_eq!(quoted("it's"), "'it''s'");
        assert_eq!(reals(&[1.0, 2.0, 3.0, 4.0, 5.0, 6.0]), "1e0 2e0 3e0 4e0 5e0\n6e0/\n");
    }
}
