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
    let units: Vec<(i32, &Tape)> = inputs.iter().enumerate().map(|(i, t)| (20 + i as i32, *t)).collect();
    run_units(module, cards, &units, opts)
}

/// Run `module` with `cards` on `inputs` (unit number, tape).
fn run_units(module: &str, cards: &str, inputs: &[(i32, &Tape)], opts: &Options) -> Result<Output, NjoyError> {
    let tapes = inputs.iter().map(|(u, t)| (format!("tape{}", u), (*t).clone()));
    deck::run_module(module, cards, tapes, opts)
}

/// A list of integers on one card, ended with `/`.
fn ints(values: &[i32]) -> String {
    let v: Vec<String> = values.iter().map(|i| i.to_string()).collect();
    format!("{}/\n", v.join(" "))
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

// ---------------------------------------------------------------------------
// thermr

/// Options for [`thermr`] (the NJOY input cards 2 to 4). There is no `new`:
/// give the fields that NJOY needs and take the others from `Default`
/// (`..Default::default()`).
#[derive(Clone, Debug, Default)]
pub struct ThermrOpts {
    /// The material on the thermal scattering tape (`matde`; 0 when there
    /// is no thermal tape, for example for a free gas).
    pub mat_thermal: i32,
    /// The material on the PENDF tape (`matdp`).
    pub mat: i32,
    /// The number of equi-probable angles (`nbin`).
    pub nbin: i32,
    /// The temperatures in K.
    pub temperatures: Vec<f64>,
    /// Inelastic option (`iin`): 0 none, 1 free gas, 2 S(alpha,beta).
    pub iinc: i32,
    /// Elastic option (`icoh`): 0 none, 1 from the ENDF-6 data (and the
    /// older values of the NJOY manual).
    pub icoh: i32,
    /// Output format (`iform`): 0 E-mu-E', 1 E-E'-mu.
    pub iform: Option<i32>,
    /// The number of principal atoms (`natom`).
    pub natom: Option<i32>,
    /// The MT number for the inelastic reaction (`mtref`, 221 to 250).
    pub mtref: i32,
    /// The print option: 0 min, 1 max, 2 max and intermediate results.
    pub iprint: i32,
    /// The tolerance.
    pub tol: f64,
    /// The maximum energy for thermal treatment, in eV.
    pub emax: f64,
}

/// Thermal scattering cross sections and distributions. The thermal
/// scattering tape (MF7, for example from [`leapr`]) is on unit 20, or
/// `None` (unit 0, for a free gas); the PENDF tape is on unit 21. The output
/// PENDF tape (unit 22) has the mode of the input PENDF tape.
pub fn thermr(thermal: Option<&Tape>, pendf: &Tape, o: &ThermrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let out = unit(22, pendf.mode);
    let nendf = thermal.map_or(0, |t| unit(20, t.mode));
    let mut cards = format!("{} {} {}/\n", nendf, unit(21, pendf.mode), out);
    cards.push_str(&card(&[
        int(o.mat_thermal),
        int(o.mat),
        int(o.nbin),
        int(o.temperatures.len() as i32),
        int(o.iinc),
        int(o.icoh),
        o.iform.map(|i| i.to_string()),
        o.natom.map(|i| i.to_string()),
        int(o.mtref),
        int(o.iprint),
    ]));
    cards.push_str(&reals(&o.temperatures));
    cards.push_str(&card(&[Some(real(o.tol)), Some(real(o.emax))]));
    let mut inputs: Vec<(i32, &Tape)> = Vec::new();
    if let Some(t) = thermal {
        inputs.push((20, t));
    }
    inputs.push((21, pendf));
    let mut r = run_units("thermr", &cards, &inputs, opts)?;
    let tape = take(&mut r, out);
    Ok(TapeOutput { tape, listing: r.listing, terminal: r.terminal })
}

// ---------------------------------------------------------------------------
// purr

/// Options for [`purr`] (the NJOY input cards 2 to 4, for one material).
#[derive(Clone, Debug)]
pub struct PurrOpts {
    /// The material to process.
    pub mat: i32,
    /// The temperatures in K.
    pub temperatures: Vec<f64>,
    /// The sigma zero values in barns (including infinity, for example
    /// `1e10`).
    pub sigma_zeros: Vec<f64>,
    /// The number of probability bins.
    pub nbin: i32,
    /// The number of resonance ladders.
    pub nladr: i32,
    /// The print option: 0 min, 1 max (NJOY default 1).
    pub iprint: i32,
    /// The number of energy points (0: all, the NJOY default).
    pub nunx: i32,
}

impl PurrOpts {
    /// The options for `mat`; `iprint` and `nunx` are the NJOY defaults.
    pub fn new(mat: i32, temperatures: &[f64], sigma_zeros: &[f64], nbin: i32, nladr: i32) -> PurrOpts {
        PurrOpts {
            mat,
            temperatures: temperatures.to_vec(),
            sigma_zeros: sigma_zeros.to_vec(),
            nbin,
            nladr,
            iprint: 1,
            nunx: 0,
        }
    }
}

/// Probability tables for the unresolved range (the ENDF tape is on unit
/// 20, the PENDF tape on unit 21). The output PENDF tape (unit 22) has the
/// mode of the input PENDF tape.
pub fn purr(endf: &Tape, pendf: &Tape, o: &PurrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let out = unit(22, pendf.mode);
    let mut cards = format!("{} {} {}/\n", unit(20, endf.mode), unit(21, pendf.mode), out);
    cards.push_str(&card(&[
        int(o.mat),
        int(o.temperatures.len() as i32),
        int(o.sigma_zeros.len() as i32),
        int(o.nbin),
        int(o.nladr),
        int(o.iprint),
        int(o.nunx),
    ]));
    cards.push_str(&reals(&o.temperatures));
    cards.push_str(&reals(&o.sigma_zeros));
    cards.push_str("0/\n");
    run("purr", &cards, &[endf, pendf], out, opts)
}

// ---------------------------------------------------------------------------
// leapr

/// The data for one temperature of [`leapr`] (the NJOY input cards 10 to
/// 19).
#[derive(Clone, Debug, Default)]
pub struct LeaprTemp {
    /// The temperature in K. A negative value (not for the first
    /// temperature) uses the data of the temperature before it; then the
    /// other fields are not used.
    pub temperature: f64,
    /// The energy interval of the frequency spectrum rho, in eV.
    pub delta: f64,
    /// The frequency spectrum rho.
    pub rho: Vec<f64>,
    /// The translational weight.
    pub twt: f64,
    /// The diffusion constant (0 for a free gas).
    pub c: f64,
    /// The weight of the continuous distribution.
    pub tbeta: f64,
    /// The discrete oscillators: (energy in eV, weight).
    pub oscillators: Vec<(f64, f64)>,
    /// The interval of `ska` in kappa, in inverse angstroms (used when
    /// `nsk > 0` or `ncold > 0`).
    pub dka: f64,
    /// The static structure factor S(kappa) (used when `nsk > 0` or
    /// `ncold > 0`).
    pub ska: Vec<f64>,
    /// The coherent fraction (used when `nsk > 0`).
    pub cfrac: f64,
}

/// The secondary scatterer of [`leapr`] (NJOY input card 6).
#[derive(Clone, Debug, Default)]
pub struct LeaprSecondary {
    /// The type (`b7`): 0 S(alpha,beta) from `temperatures`, 1 free gas,
    /// 2 diffusion.
    pub b7: f64,
    /// The mass ratio (awr) of the secondary scatterer.
    pub aws: f64,
    /// The free cross section of the secondary scatterer, in barns.
    pub sps: f64,
    /// The number of secondary atoms in the molecule.
    pub mss: i32,
    /// The data for each temperature (when `b7` is 0; the same number as
    /// for the principal scatterer).
    pub temperatures: Vec<LeaprTemp>,
}

/// Options for [`leapr`] (the NJOY input cards 2 to 20). There is no
/// `new`: give the fields that NJOY needs and take the others from
/// `Default` (`..Default::default()`, which has the NJOY defaults).
#[derive(Clone, Debug)]
pub struct LeaprOpts {
    /// The title (80 characters).
    pub title: String,
    /// The print option: 0 min, 1 more, 2 most (NJOY default 1).
    pub iprint: i32,
    /// The order of the phonon expansion (NJOY default 100).
    pub nphon: i32,
    /// The ENDF material number.
    pub mat: i32,
    /// The ZA of the material.
    pub za: f64,
    /// Write S(alpha,beta) (0, the NJOY default) or the asymmetric
    /// S(alpha,-beta) (1).
    pub isabt: i32,
    /// Write S (0, the NJOY default) or log(S) (1).
    pub ilog: i32,
    /// The smallest S value to keep (NJOY default 1e-75).
    pub smin: f64,
    /// The mass ratio (awr) of the principal scatterer.
    pub awr: f64,
    /// The free cross section of the principal scatterer, in barns.
    pub spr: f64,
    /// The number of principal atoms in the molecule.
    pub npr: i32,
    /// The coherent elastic option (0 none, 1 graphite, ...).
    pub iel: i32,
    /// The cold hydrogen and deuterium option (0 none, 1 to 4).
    pub ncold: i32,
    /// The S(kappa) option: 0 none, 1 Vineyard, 2 Skold.
    pub nsk: i32,
    /// The secondary scatterer (`nss=1`), or none.
    pub secondary: Option<LeaprSecondary>,
    /// The alpha values.
    pub alpha: Vec<f64>,
    /// The beta values.
    pub beta: Vec<f64>,
    /// The alpha and beta values are for room temperature (1) or not (0).
    pub lat: i32,
    /// The data for each temperature of the principal scatterer.
    pub temperatures: Vec<LeaprTemp>,
    /// The comment cards for MF1/MT451 (66 characters each; a card "$"
    /// would end the list).
    pub comments: Vec<String>,
    /// The mode of the output tape.
    pub output: Mode,
}

impl Default for LeaprOpts {
    fn default() -> LeaprOpts {
        LeaprOpts {
            title: String::new(),
            iprint: 1,
            nphon: 100,
            mat: 0,
            za: 0.0,
            isabt: 0,
            ilog: 0,
            smin: 1.0e-75,
            awr: 0.0,
            spr: 0.0,
            npr: 0,
            iel: 0,
            ncold: 0,
            nsk: 0,
            secondary: None,
            alpha: Vec::new(),
            beta: Vec::new(),
            lat: 0,
            temperatures: Vec::new(),
            comments: Vec::new(),
            output: Mode::Binary,
        }
    }
}

/// The cards of the temperatures `temps` of one scatterer (cards 10 to 19,
/// as `leapr` reads them).
fn leapr_temps(cards: &mut String, o: &LeaprOpts, temps: &[LeaprTemp]) {
    for (i, t) in temps.iter().enumerate() {
        cards.push_str(&format!("{}/\n", real(t.temperature)));
        if i > 0 && t.temperature < 0.0 {
            continue;
        }
        cards.push_str(&card(&[Some(real(t.delta)), int(t.rho.len() as i32)]));
        cards.push_str(&reals(&t.rho));
        cards.push_str(&card(&[Some(real(t.twt)), Some(real(t.c)), Some(real(t.tbeta))]));
        cards.push_str(&format!("{}/\n", t.oscillators.len()));
        if !t.oscillators.is_empty() {
            let e: Vec<f64> = t.oscillators.iter().map(|&(e, _)| e).collect();
            let w: Vec<f64> = t.oscillators.iter().map(|&(_, w)| w).collect();
            cards.push_str(&reals(&e));
            cards.push_str(&reals(&w));
        }
        if o.nsk > 0 || o.ncold > 0 {
            cards.push_str(&card(&[int(t.ska.len() as i32), Some(real(t.dka))]));
            cards.push_str(&reals(&t.ska));
        }
        if o.nsk > 0 {
            cards.push_str(&format!("{}/\n", real(t.cfrac)));
        }
    }
}

/// Compute the thermal scattering law S(alpha,beta) and write it as an ENDF
/// File 7 tape (unit 20). LEAPR reads no tape.
pub fn leapr(o: &LeaprOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let ntemp = o.temperatures.len();
    if let Some(s) = &o.secondary {
        assert!(
            s.b7 > 0.0 || s.temperatures.len() == ntemp,
            "leapr: the secondary scatterer needs the same number of temperatures"
        );
    }
    let out = unit(20, o.output);
    let mut cards = format!("{}/\n{}/\n", out, quoted(&o.title));
    cards.push_str(&card(&[int(ntemp as i32), int(o.iprint), int(o.nphon)]));
    cards.push_str(&card(&[int(o.mat), Some(real(o.za)), int(o.isabt), int(o.ilog), Some(real(o.smin))]));
    cards.push_str(&card(&[
        Some(real(o.awr)),
        Some(real(o.spr)),
        int(o.npr),
        int(o.iel),
        int(o.ncold),
        int(o.nsk),
    ]));
    match &o.secondary {
        None => cards.push_str("0/\n"),
        Some(s) => cards.push_str(&card(&[
            int(1),
            Some(real(s.b7)),
            Some(real(s.aws)),
            Some(real(s.sps)),
            int(s.mss),
        ])),
    }
    cards.push_str(&card(&[int(o.alpha.len() as i32), int(o.beta.len() as i32), int(o.lat)]));
    cards.push_str(&reals(&o.alpha));
    cards.push_str(&reals(&o.beta));
    leapr_temps(&mut cards, o, &o.temperatures);
    if let Some(s) = &o.secondary {
        if !(s.b7 > 0.0) {
            leapr_temps(&mut cards, o, &s.temperatures);
        }
    }
    for c in &o.comments {
        cards.push_str(&format!("{}/\n", quoted(c)));
    }
    cards.push_str("/\n");
    run("leapr", &cards, &[], out, opts)
}

// ---------------------------------------------------------------------------
// mixr

/// Options for [`mixr`] (the NJOY input cards 2 to 6). There is no `new`:
/// give all the fields (`output` can come from `Default`: binary).
#[derive(Clone, Debug)]
pub struct MixrOpts {
    /// The MT numbers to mix (at most 20).
    pub mts: Vec<i32>,
    /// For each input tape, in order: the material and its weight.
    pub materials: Vec<(i32, f64)>,
    /// The temperature in K.
    pub temperature: f64,
    /// The material number of the mixture.
    pub mat: i32,
    /// The ZA of the mixture.
    pub za: f64,
    /// The awr of the mixture.
    pub awr: f64,
    /// The description (66 characters).
    pub description: String,
    /// The mode of the output tape.
    pub output: Mode,
}

impl Default for MixrOpts {
    fn default() -> MixrOpts {
        MixrOpts {
            mts: Vec::new(),
            materials: Vec::new(),
            temperature: 0.0,
            mat: 0,
            za: 0.0,
            awr: 0.0,
            description: String::new(),
            output: Mode::Binary,
        }
    }
}

/// Mix the cross sections of materials on PENDF tapes. Tape `i` of `tapes`
/// is on unit `20+i` and holds material `materials[i]`; the output is on
/// unit `20+tapes.len()`.
pub fn mixr(tapes: &[&Tape], o: &MixrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    assert!(!tapes.is_empty() && tapes.len() <= 10, "mixr: 1 to 10 tapes");
    assert!(o.materials.len() == tapes.len(), "mixr: one material for each tape");
    assert!(!o.mts.is_empty() && o.mts.len() <= 20, "mixr: 1 to 20 MT numbers");
    let out = unit(20 + tapes.len() as i32, o.output);
    let mut first = vec![out];
    first.extend(tapes.iter().enumerate().map(|(i, t)| unit(20 + i as i32, t.mode)));
    let mut cards = ints(&first);
    cards.push_str(&ints(&o.mts));
    let pairs: Vec<String> = o.materials.iter().map(|&(m, w)| format!("{} {}", m, real(w))).collect();
    cards.push_str(&format!("{}/\n", pairs.join(" ")));
    cards.push_str(&format!("{}/\n", real(o.temperature)));
    cards.push_str(&card(&[int(o.mat), Some(real(o.za)), Some(real(o.awr))]));
    cards.push_str(&format!("{}/\n", quoted(&o.description)));
    run("mixr", &cards, tapes, out, opts)
}

// ---------------------------------------------------------------------------
// resxsr

/// Options for [`resxsr`] (the NJOY input cards 2 to 5). There is no `new`:
/// give all the fields.
#[derive(Clone, Debug, Default)]
pub struct ResxsrOpts {
    /// The materials, in order: (name, 8 characters; MAT; index in
    /// `tapes`).
    pub materials: Vec<(String, i32, usize)>,
    /// The maximum number of temperatures.
    pub maxt: i32,
    /// The lowest energy, in eV.
    pub efirst: f64,
    /// The highest energy, in eV.
    pub elast: f64,
    /// The thinning tolerance.
    pub eps: f64,
    /// The user identification (12 characters).
    pub user: String,
    /// The file version number.
    pub version: i32,
    /// The descriptive cards (72 characters each; read, but not written to
    /// the file).
    pub text: Vec<String>,
}

/// A RESXS resonance cross section file (CCCC format, binary) from the
/// materials on PENDF tapes. Tape `i` of `tapes` is on unit `20+i`; the
/// output is on unit `20+tapes.len()`.
pub fn resxsr(tapes: &[&Tape], o: &ResxsrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    // resxsr always writes a binary file; its card has a positive unit.
    let out = 20 + tapes.len() as i32;
    let mut cards = format!("{}/\n", out);
    cards.push_str(&card(&[
        int(o.materials.len() as i32),
        int(o.maxt),
        int(o.text.len() as i32),
        Some(real(o.efirst)),
        Some(real(o.elast)),
        Some(real(o.eps)),
    ]));
    cards.push_str(&format!("{} {}/\n", quoted(&o.user), o.version));
    for t in &o.text {
        cards.push_str(&format!("{}/\n", quoted(t)));
    }
    for (name, mat, i) in &o.materials {
        let t = tapes.get(*i).unwrap_or_else(|| panic!("resxsr: no tape {}", i));
        cards.push_str(&format!("{} {} {}/\n", quoted(name), mat, unit(20 + *i as i32, t.mode)));
    }
    run("resxsr", &cards, tapes, -out, opts)
}

// ---------------------------------------------------------------------------
// gaminr

/// Options for [`gaminr`] (the NJOY input cards 2 to 7). There is no `new`:
/// give the fields that you need with `..Default::default()`.
#[derive(Clone, Debug)]
pub struct GaminrOpts {
    /// The materials to process, in order. Each one uses the same reaction
    /// list.
    pub materials: Vec<i32>,
    /// The gamma group structure option (1: `groups`, 2 to 10: built in).
    pub igg: i32,
    /// The weight function option (1: `weight`, 2: constant, 3: 1/E with
    /// roll-offs).
    pub iwt: i32,
    /// The Legendre order.
    pub lord: i32,
    /// The print option: 0 min, 1 max (NJOY default 1).
    pub iprint: i32,
    /// The run title (66 characters).
    pub title: String,
    /// The group bounds in eV, for `igg` 1 (the number of groups plus one
    /// values).
    pub groups: Vec<f64>,
    /// The weight function as the values of a TAB1 record, for `iwt` 1.
    pub weight: Vec<f64>,
    /// The reactions to process: (MF, MT, name). After this list, `auto`
    /// processes all the standard reactions.
    pub reactions: Vec<(i32, i32, String)>,
    /// Process all the standard reactions after `reactions` (the card
    /// `-1/`; the default).
    pub auto: bool,
    /// The mode of the output GENDF tape.
    pub output: Mode,
}

impl Default for GaminrOpts {
    fn default() -> GaminrOpts {
        GaminrOpts {
            materials: Vec::new(),
            igg: 0,
            iwt: 0,
            lord: 0,
            iprint: 1,
            title: String::new(),
            groups: Vec::new(),
            weight: Vec::new(),
            reactions: Vec::new(),
            auto: true,
            output: Mode::Binary,
        }
    }
}

/// Multigroup photon interaction cross sections (the photon ENDF tape is on
/// unit 20, its PENDF tape on unit 21; the output GENDF tape is on unit 22).
pub fn gaminr(endf: &Tape, pendf: &Tape, o: &GaminrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    assert!(!o.materials.is_empty(), "gaminr: no material");
    assert!(o.materials.iter().all(|&m| m > 0), "gaminr: a material must be positive");
    assert!(o.reactions.iter().all(|r| r.0 > 0), "gaminr: a reaction MF must be positive");
    let out = unit(22, o.output);
    let mut cards = ints(&[unit(20, endf.mode), unit(21, pendf.mode), 0, out]);
    cards.push_str(&ints(&[o.materials[0], o.igg, o.iwt, o.lord, o.iprint]));
    cards.push_str(&format!("{}/\n", quoted(&o.title)));
    if o.igg == 1 {
        cards.push_str(&format!("{}/\n", o.groups.len() as i32 - 1));
        cards.push_str(&reals(&o.groups));
    }
    if o.iwt == 1 {
        cards.push_str(&reals(&o.weight));
    }
    for (i, _) in o.materials.iter().enumerate() {
        for (mf, mt, name) in &o.reactions {
            cards.push_str(&format!("{} {} {}/\n", mf, mt, quoted(name)));
        }
        cards.push_str(if o.auto { "-1/\n" } else { "0/\n" });
        cards.push_str(&format!("{}/\n", o.materials.get(i + 1).copied().unwrap_or(0)));
    }
    run("gaminr", &cards, &[endf, pendf], out, opts)
}

// ---------------------------------------------------------------------------
// groupr

/// The flux calculator input of [`groupr`] (NJOY card 8a; used when `iwt`
/// is negative). The flux is not written to a tape (`ninwt` 0).
#[derive(Clone, Debug)]
pub struct GrouprFlux {
    /// The upper energy limit of the calculation, in eV.
    pub fehi: f64,
    /// The potential scattering cross section, in barns.
    pub sigpot: f64,
    /// The maximum number of points in the flux.
    pub nflmax: i32,
    /// The sigma zero index to use (NJOY default 1).
    pub jsigz: i32,
    /// The alpha of an admixed moderator (0: none).
    pub alpha2: f64,
    /// The cross section of the admixed moderator.
    pub sam: f64,
    /// The heterogeneity parameter.
    pub beta: f64,
    /// The alpha of an external moderator (0: none).
    pub alpha3: f64,
    /// The fraction of the external moderator.
    pub gamma: f64,
}

impl Default for GrouprFlux {
    fn default() -> GrouprFlux {
        GrouprFlux { fehi: 0.0, sigpot: 0.0, nflmax: 0, jsigz: 1, alpha2: 0.0, sam: 0.0, beta: 0.0, alpha3: 0.0, gamma: 0.0 }
    }
}

/// Options for [`groupr`] (the NJOY input cards 2 to 9, for one material).
/// There is no `new`: give the fields that you need with
/// `..Default::default()`.
#[derive(Clone, Debug)]
pub struct GrouprOpts {
    /// The material to process.
    pub mat: i32,
    /// The neutron group structure option (1: `neutron_groups`, 2 to 34:
    /// built in).
    pub ign: i32,
    /// The gamma group structure option (0: none, 1: `gamma_groups`, 2 to
    /// 10: built in).
    pub igg: i32,
    /// The weight function option (1: `weight` as a TAB1 record, 4:
    /// `weight` is `eb tb ec tc`, 2, 3 and 5 to 12: built in; negative:
    /// the flux calculator with `flux`). 0 (the flux from a tape) is not
    /// supported.
    pub iwt: i32,
    /// The Legendre order.
    pub lord: i32,
    /// The print option: 0 min, 1 max (NJOY default 1).
    pub iprint: i32,
    /// The smoothing option: 0 off, 1 on (NJOY default 1).
    pub ismooth: i32,
    /// The run title (66 characters).
    pub title: String,
    /// The temperatures in K.
    pub temperatures: Vec<f64>,
    /// The sigma zero values in barns (groupr uses infinity for the first
    /// one).
    pub sigma_zeros: Vec<f64>,
    /// The neutron group bounds in eV, for `ign` 1.
    pub neutron_groups: Vec<f64>,
    /// The gamma group bounds in eV, for `igg` 1.
    pub gamma_groups: Vec<f64>,
    /// The weight function values, for `iwt` 1 and 4 (and -1 and -4).
    pub weight: Vec<f64>,
    /// The flux calculator input, for a negative `iwt`.
    pub flux: Option<GrouprFlux>,
    /// The reactions to process at each temperature: (MF, MT, name). An MT
    /// of `None` processes all the reactions of that MF.
    pub reactions: Vec<(i32, Option<i32>, String)>,
    /// The mode of the output GENDF tape.
    pub output: Mode,
}

impl Default for GrouprOpts {
    fn default() -> GrouprOpts {
        GrouprOpts {
            mat: 0,
            ign: 0,
            igg: 0,
            iwt: 0,
            lord: 0,
            iprint: 1,
            ismooth: 1,
            title: String::new(),
            temperatures: Vec::new(),
            sigma_zeros: Vec::new(),
            neutron_groups: Vec::new(),
            gamma_groups: Vec::new(),
            weight: Vec::new(),
            flux: None,
            reactions: Vec::new(),
            output: Mode::Binary,
        }
    }
}

/// Multigroup cross sections (GENDF) from the ENDF tape (unit 20) and the
/// PENDF tape (unit 21); the output GENDF tape is on unit 22.
pub fn groupr(endf: &Tape, pendf: &Tape, o: &GrouprOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    assert!(o.mat > 0, "groupr: the material must be positive");
    assert!(o.iwt != 0, "groupr: iwt 0 (the flux from a tape) is not supported");
    assert!((o.iwt < 0) == o.flux.is_some(), "groupr: flux is needed when (and only when) iwt is negative");
    assert!(!o.temperatures.is_empty() && !o.sigma_zeros.is_empty(), "groupr: no temperature or sigma zero");
    assert!(o.reactions.iter().all(|r| r.0 > 0), "groupr: a reaction MF must be positive");
    let out = unit(22, o.output);
    let mut cards = ints(&[unit(20, endf.mode), unit(21, pendf.mode), 0, out]);
    cards.push_str(&ints(&[
        o.mat,
        o.ign,
        o.igg,
        o.iwt,
        o.lord,
        o.temperatures.len() as i32,
        o.sigma_zeros.len() as i32,
        o.iprint,
        o.ismooth,
    ]));
    cards.push_str(&format!("{}/\n", quoted(&o.title)));
    cards.push_str(&reals(&o.temperatures));
    cards.push_str(&reals(&o.sigma_zeros));
    if o.ign.abs() == 1 {
        cards.push_str(&format!("{}/\n", o.neutron_groups.len() as i32 - 1));
        cards.push_str(&reals(&o.neutron_groups));
    }
    if o.igg == 1 {
        cards.push_str(&format!("{}/\n", o.gamma_groups.len() as i32 - 1));
        cards.push_str(&reals(&o.gamma_groups));
    }
    if let Some(f) = &o.flux {
        cards.push_str(&card(&[
            Some(real(f.fehi)),
            Some(real(f.sigpot)),
            int(f.nflmax),
            int(0),
            int(f.jsigz),
            Some(real(f.alpha2)),
            Some(real(f.sam)),
            Some(real(f.beta)),
            Some(real(f.alpha3)),
            Some(real(f.gamma)),
        ]));
    }
    if o.iwt.abs() == 1 || o.iwt.abs() == 4 {
        cards.push_str(&reals(&o.weight));
    }
    for _ in &o.temperatures {
        for (mf, mt, name) in &o.reactions {
            match mt {
                Some(mt) => cards.push_str(&format!("{} {} {}/\n", mf, mt, quoted(name))),
                None => cards.push_str(&format!("{}/\n", mf)),
            }
        }
        cards.push_str("0/\n");
    }
    cards.push_str("0/\n");
    run("groupr", &cards, &[endf, pendf], out, opts)
}

// ---------------------------------------------------------------------------
// dtfr

/// Options for [`dtfr`] (the NJOY input cards 2 to 7). There is no `new`:
/// give the fields that you need with `..Default::default()`.
#[derive(Clone, Debug, Default)]
pub struct DtfrOpts {
    /// The print option: 0 min, 1 max.
    pub iprint: i32,
    /// The plot option: 0 none, 1 one plot a page, 2 four plots a page
    /// (used when `plot` is set).
    pub ifilm: i32,
    /// The edit option: 0 the table layout below, 1 CLAW (only `nlmax`
    /// and `ng`).
    pub iedit: i32,
    /// The number of neutron tables.
    pub nlmax: i32,
    /// The number of neutron groups.
    pub ng: i32,
    /// The position of the total cross section.
    pub iptotl: i32,
    /// The position of the in-group scattering.
    pub ipingp: i32,
    /// The table length.
    pub itabl: i32,
    /// The number of thermal groups (0: none; then `mti`, `mtc` and `nlc`
    /// are used).
    pub nthrm: i32,
    /// The thermal incoherent MT.
    pub mti: i32,
    /// The thermal coherent MT.
    pub mtc: i32,
    /// The number of coherent Legendre orders.
    pub nlc: i32,
    /// The names of the edits (6 characters; `iptotl - 3` names).
    pub edit_names: Vec<String>,
    /// The edits: (position, MT, multiplicity).
    pub edits: Vec<(i32, i32, i32)>,
    /// The number of photon tables.
    pub nptabl: i32,
    /// The number of photon groups.
    pub ngp: i32,
    /// The materials: (name, 6 characters; MAT; sigma zero index;
    /// temperature in K).
    pub materials: Vec<(String, i32, i32, f64)>,
    /// Write the plot tape (`DtfrOutput::plot`).
    pub plot: bool,
}

/// The result of [`dtfr`].
#[derive(Clone, Debug)]
pub struct DtfrOutput {
    /// The output tape (DTF tables, text).
    pub tape: Tape,
    /// The plot tape (when `DtfrOpts::plot` is set).
    pub plot: Option<Tape>,
    /// The listing, without the banner.
    pub listing: Vec<u8>,
    /// The terminal output.
    pub terminal: Vec<u8>,
}

/// DTF format tables from the GENDF tape (unit 20; the PENDF tape, if
/// any, is on unit 21). The output tape is on unit 22 (text), the plot tape
/// on unit 23.
pub fn dtfr(gendf: &Tape, pendf: Option<&Tape>, o: &DtfrOpts, opts: &Options) -> Result<DtfrOutput, NjoyError> {
    assert!(o.materials.iter().all(|m| m.1 != 0), "dtfr: a material must not be 0");
    let npend = pendf.map_or(0, |t| unit(21, t.mode));
    let nplot = if o.plot { 23 } else { 0 };
    let mut cards = ints(&[unit(20, gendf.mode), 22, npend, nplot]);
    cards.push_str(&ints(&[o.iprint, o.ifilm, o.iedit]));
    if o.iedit == 0 {
        cards.push_str(&ints(&[o.nlmax, o.ng, o.iptotl, o.ipingp, o.itabl, o.edits.len() as i32, o.nthrm]));
        if o.nthrm != 0 {
            cards.push_str(&ints(&[o.mti, o.mtc, o.nlc]));
        }
        if o.nlmax > 0 && !o.edits.is_empty() {
            if o.iptotl - 3 != 0 {
                let names: Vec<String> = o.edit_names.iter().map(|s| quoted(s)).collect();
                cards.push_str(&format!("{}/\n", names.join(" ")));
            }
            let v: Vec<i32> = o.edits.iter().flat_map(|&(p, mt, m)| [p, mt, m]).collect();
            cards.push_str(&ints(&v));
        }
    } else {
        cards.push_str(&ints(&[o.nlmax, o.ng]));
    }
    cards.push_str(&ints(&[o.nptabl, o.ngp]));
    for (name, mat, jsigz, temp) in &o.materials {
        cards.push_str(&format!("{} {} {} {}/\n", quoted(name), mat, jsigz, real(*temp)));
    }
    cards.push_str("/\n");
    let mut inputs: Vec<(i32, &Tape)> = vec![(20, gendf)];
    if let Some(t) = pendf {
        inputs.push((21, t));
    }
    let mut r = run_units("dtfr", &cards, &inputs, opts)?;
    let tape = take(&mut r, 22);
    let plot = if o.plot { Some(take(&mut r, nplot)) } else { None };
    Ok(DtfrOutput { tape, plot, listing: r.listing, terminal: r.terminal })
}

// ---------------------------------------------------------------------------
// powr

/// A material of the fast library of [`powr`] (lib 1; NJOY cards 3 to 5).
#[derive(Clone, Debug)]
pub struct PowrFast {
    /// The material.
    pub mat: i32,
    /// The reference temperature in K (NJOY default 300).
    pub rtemp: f64,
    /// The f-factor option: 0 no, 1 yes (NJOY default 1).
    pub iff: i32,
    /// The maximum number of sigma zeros (0: all, the NJOY default).
    pub nsgz: i32,
    /// The index of the reference sigma zero (NJOY default 1).
    pub izref: i32,
    /// The name of the nuclide (12 characters).
    pub name: String,
    /// The name of the fission spectrum (40 characters).
    pub fission_spectrum: String,
}

impl Default for PowrFast {
    fn default() -> PowrFast {
        PowrFast { mat: 0, rtemp: 300.0, iff: 1, nsgz: 0, izref: 1, name: String::new(), fission_spectrum: String::new() }
    }
}

/// A material of the thermal library of [`powr`] (lib 2; NJOY cards 3 to
/// 5).
#[derive(Clone, Debug)]
pub struct PowrThermal {
    /// The material.
    pub mat: i32,
    /// The temperature identifier (NJOY default 300).
    pub idtemp: i32,
    /// The isotope name (12 characters).
    pub name: String,
    /// The transport correction option: 0 no, 1 yes.
    pub itrc: i32,
    /// The thermal inelastic MT.
    pub mti: i32,
    /// The thermal elastic MT.
    pub mtc: i32,
    /// Up to 8 values: xi, alpha, mubar, nu, kappa fission, kappa capture,
    /// lambda, sigma s (the values that are not given are 0).
    pub values: Vec<f64>,
}

impl Default for PowrThermal {
    fn default() -> PowrThermal {
        PowrThermal { mat: 0, idtemp: 300, name: String::new(), itrc: 0, mti: 0, mtc: 0, values: Vec::new() }
    }
}

/// The library that [`powr`] makes.
#[derive(Clone, Debug)]
pub enum PowrLib {
    /// lib 1: the EPRI-CELL fast library (GAMTAP input).
    Fast(Vec<PowrFast>),
    /// lib 2: the EPRI-CELL thermal library (LIBRAR input).
    Thermal(Vec<PowrThermal>),
    /// lib 3: the EPRI-CPM library (CLIB input). The cards after card 2,
    /// as in a deck: which cards follow depends on the values on the cards
    /// and on the data on the GENDF tape.
    Cpm(String),
}

/// Options for [`powr`].
#[derive(Clone, Debug)]
pub struct PowrOpts {
    /// The library and its input.
    pub lib: PowrLib,
    /// The print option: 0 min, 1 max.
    pub iprint: i32,
    /// The group collapse option: 0 yes, 1 no.
    pub iclaps: i32,
}

/// Input for the EPRI-CELL and EPRI-CPM codes from the GENDF tape (unit
/// 20); the output tape is on unit 21 (text).
pub fn powr(gendf: &Tape, o: &PowrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let lib = match &o.lib {
        PowrLib::Fast(_) => 1,
        PowrLib::Thermal(_) => 2,
        PowrLib::Cpm(_) => 3,
    };
    let mut cards = ints(&[unit(20, gendf.mode), 21]);
    cards.push_str(&ints(&[lib, o.iprint, o.iclaps]));
    match &o.lib {
        PowrLib::Fast(mats) => {
            assert!(mats.iter().all(|m| m.mat > 0), "powr: a material must be positive");
            for m in mats {
                cards.push_str(&card(&[int(m.mat), Some(real(m.rtemp)), int(m.iff), int(m.nsgz), int(m.izref)]));
                cards.push_str(&format!("{}/\n{}/\n", quoted(&m.name), quoted(&m.fission_spectrum)));
            }
            cards.push_str("0/\n");
        }
        PowrLib::Thermal(mats) => {
            assert!(mats.iter().all(|m| m.mat != 0), "powr: a material must not be 0");
            assert!(mats.iter().all(|m| m.values.len() <= 8), "powr: more than 8 values");
            for m in mats {
                cards.push_str(&format!("{} {} {}/\n", m.mat, m.idtemp, quoted(&m.name)));
                cards.push_str(&ints(&[m.itrc, m.mti, m.mtc]));
                cards.push_str(&reals(&m.values));
            }
            cards.push_str("0/\n");
        }
        PowrLib::Cpm(c) => {
            cards.push_str(c);
            if !c.is_empty() && !c.ends_with('\n') {
                cards.push('\n');
            }
        }
    }
    run("powr", &cards, &[gendf], 21, opts)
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
