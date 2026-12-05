//! Python bindings of the rustjoy library API (`rustjoy::api`).
//!
//! * `Tape`: one NJOY tape in memory (text or binary).
//! * One function for each typed function of `rustjoy::api`, with keyword
//!   arguments. Each returns new tapes and never changes its input tapes.
//! * `NjoyError`: the error of a module (`rustjoy::deck::NjoyError`).
//!
//! A module runs without the GIL, so Python threads can run modules at the
//! same time.

use pyo3::exceptions::{PyException, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyDict};

use njoy::api::{
    self, BroadrOpts, DataKind, DtfrOpts, GaminrOpts, GrouprFlux, GrouprOpts, HeatrOpts, LeaprOpts, LeaprSecondary,
    LeaprTemp, MixrOpts, PowrFast, PowrLib, PowrOpts, PowrThermal, PurrOpts, ReconrOpts, ResxsrOpts, SelectOpts,
    TapeOutput, ThermrOpts, UnresrOpts,
};
use njoy::deck::{self, Options};
use njoy::tape::{self, Mode};

pyo3::create_exception!(
    rustjoy,
    NjoyError,
    PyException,
    "An error that stopped an NJOY module. Attributes: module, message, \
     exit_code (77: NJOY error, 2: Fortran run-time error), listing, terminal \
     and tapes (the tapes that the module wrote before the error, by file name)."
);

// ---------------------------------------------------------------------------
// Tape

/// One NJOY tape in memory: its mode ("text" or "binary") and its records.
///
/// The bytes of a tape are the bytes of the file that NJOY2016 (gfortran)
/// writes. A tape made by a module also holds the listing and the terminal
/// output of that module run.
#[pyclass(module = "rustjoy", frozen)]
#[derive(Clone)]
struct Tape {
    tape: tape::Tape,
    listing: Option<String>,
    terminal: Option<String>,
}

fn parse_mode(mode: &str) -> PyResult<Mode> {
    match mode {
        "text" => Ok(Mode::Text),
        "binary" => Ok(Mode::Binary),
        _ => Err(PyValueError::new_err(format!("mode must be \"text\" or \"binary\", not {:?}", mode))),
    }
}

fn mode_name(mode: Mode) -> &'static str {
    match mode {
        Mode::Text => "text",
        Mode::Binary => "binary",
    }
}

/// The mode of a file's bytes: binary if the bytes start with a record
/// between two equal 4-byte length markers, else text.
fn guess_mode(b: &[u8]) -> Mode {
    if b.len() >= 8 {
        let n = i32::from_le_bytes([b[0], b[1], b[2], b[3]]);
        if n > 0 && (n as usize) + 8 <= b.len() && b[4 + n as usize..8 + n as usize] == b[..4] {
            return Mode::Binary;
        }
    }
    Mode::Text
}

impl Tape {
    fn new(tape: tape::Tape) -> Tape {
        Tape { tape, listing: None, terminal: None }
    }

    fn from_run(tape: tape::Tape, listing: &[u8], terminal: &[u8]) -> Tape {
        Tape {
            tape,
            listing: Some(String::from_utf8_lossy(listing).into_owned()),
            terminal: Some(String::from_utf8_lossy(terminal).into_owned()),
        }
    }

    fn from_output(o: TapeOutput) -> Tape {
        Tape::from_run(o.tape, &o.listing, &o.terminal)
    }

    fn read(bytes: &[u8], mode: Option<&str>) -> PyResult<Tape> {
        let mode = match mode {
            Some(m) => parse_mode(m)?,
            None => guess_mode(bytes),
        };
        Ok(Tape::new(tape::Tape::from_bytes(mode, bytes)))
    }
}

#[pymethods]
impl Tape {
    /// Read a tape file. `mode` is "text" or "binary"; if it is not given,
    /// it comes from the bytes of the file.
    #[staticmethod]
    #[pyo3(signature = (path, mode=None))]
    fn from_file(path: std::path::PathBuf, mode: Option<&str>) -> PyResult<Tape> {
        let bytes = std::fs::read(&path)?;
        Tape::read(&bytes, mode)
    }

    /// A tape from the bytes of a tape file. `mode` is "text" or "binary";
    /// if it is not given, it comes from the bytes.
    #[staticmethod]
    #[pyo3(signature = (data, mode=None))]
    fn from_bytes(data: &[u8], mode: Option<&str>) -> PyResult<Tape> {
        Tape::read(data, mode)
    }

    /// The bytes of the tape file.
    fn to_bytes<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, &self.tape.to_bytes())
    }

    /// Write the tape file.
    fn to_file(&self, path: std::path::PathBuf) -> PyResult<()> {
        Ok(self.tape.to_file(path)?)
    }

    /// "text" or "binary".
    #[getter]
    fn mode(&self) -> &'static str {
        mode_name(self.tape.mode)
    }

    /// The listing of the module run that made this tape (None for a tape
    /// that was read).
    #[getter]
    fn listing(&self) -> Option<&str> {
        self.listing.as_deref()
    }

    /// The terminal output of the module run that made this tape (None for
    /// a tape that was read).
    #[getter]
    fn terminal(&self) -> Option<&str> {
        self.terminal.as_deref()
    }

    /// The MAT numbers on the tape, in the order of the tape.
    fn materials(&self) -> Vec<i32> {
        let mut mats: Vec<i32> = Vec::new();
        // the first record is the tape label
        for r in self.tape.records.iter().skip(1) {
            let mat = match self.tape.mode {
                // columns 67 to 70
                Mode::Text => r.get(66..70).and_then(|f| std::str::from_utf8(f).ok()?.trim().parse().ok()),
                // the first word of a binary record
                Mode::Binary => r.get(0..4).map(|f| i32::from_le_bytes([f[0], f[1], f[2], f[3]])),
            };
            if let Some(m) = mat {
                if m > 0 && !mats.contains(&m) {
                    mats.push(m);
                }
            }
        }
        mats
    }

    /// The number of records.
    fn __len__(&self) -> usize {
        self.tape.records.len()
    }

    /// Two tapes are equal if they have the same mode and records.
    fn __eq__(&self, other: &Bound<'_, PyAny>) -> bool {
        match other.cast::<Tape>() {
            Ok(o) => self.tape == o.get().tape,
            Err(_) => false,
        }
    }

    fn __repr__(&self) -> String {
        format!("<rustjoy.Tape {} records={}>", mode_name(self.tape.mode), self.tape.records.len())
    }
}

// ---------------------------------------------------------------------------
// Running

fn options(threads: Option<usize>) -> PyResult<Options> {
    match threads {
        None => Ok(Options::default()),
        Some(0) => Err(PyValueError::new_err("threads must be 1 or more")),
        Some(n) => Ok(Options { threads: n }),
    }
}

/// A Python `NjoyError` with the fields of `e`.
fn njoy_error(py: Python<'_>, e: deck::NjoyError) -> PyErr {
    let err = NjoyError::new_err(e.to_string());
    let set = || -> PyResult<()> {
        let v = err.value(py);
        v.setattr("module", &e.module)?;
        v.setattr("message", &e.message)?;
        v.setattr("exit_code", e.exit_code)?;
        v.setattr("listing", String::from_utf8_lossy(&e.listing))?;
        v.setattr("terminal", String::from_utf8_lossy(&e.terminal))?;
        let tapes = PyDict::new(py);
        for (name, t) in e.tapes {
            tapes.set_item(name, Tape::new(t))?;
        }
        v.setattr("tapes", tapes)
    };
    match set() {
        Ok(()) => err,
        Err(e) => e,
    }
}

/// Run `f` without the GIL; a module error becomes `NjoyError`.
fn run<T: Send>(
    py: Python<'_>,
    f: impl FnOnce() -> Result<T, deck::NjoyError> + Send,
) -> PyResult<T> {
    py.detach(f).map_err(|e| njoy_error(py, e))
}

/// The tape out of a Python argument.
fn get(t: &Bound<'_, Tape>) -> tape::Tape {
    t.get().tape.clone()
}

// ---------------------------------------------------------------------------
// moder

/// The tape as a binary tape (moder 20 -21).
#[pyfunction]
#[pyo3(signature = (tape, *, threads=None))]
fn to_binary(py: Python<'_>, tape: &Bound<'_, Tape>, threads: Option<usize>) -> PyResult<Tape> {
    let (t, o) = (get(tape), options(threads)?);
    run(py, || api::to_binary(&t, &o)).map(Tape::from_output)
}

/// The tape as a text (ENDF format) tape (moder 20 21).
#[pyfunction]
#[pyo3(signature = (tape, *, threads=None))]
fn to_text(py: Python<'_>, tape: &Bound<'_, Tape>, threads: Option<usize>) -> PyResult<Tape> {
    let (t, o) = (get(tape), options(threads)?);
    run(py, || api::to_text(&t, &o)).map(Tape::from_output)
}

/// Copy materials from one or more tapes to a new tape (moder with nin 1,
/// 2 or 3). `materials` is a list of (index in `tapes`, MAT); for ENDF data
/// the MAT numbers must increase. `kind` is "endf", "gendf" or
/// "covariance".
#[pyfunction]
#[pyo3(signature = (tapes, materials, *, kind="endf", label="", output="binary", threads=None))]
fn select_materials(
    py: Python<'_>,
    tapes: Vec<Bound<'_, Tape>>,
    materials: Vec<(usize, i32)>,
    kind: &str,
    label: &str,
    output: &str,
    threads: Option<usize>,
) -> PyResult<Tape> {
    let kind = match kind {
        "endf" => DataKind::Endf,
        "gendf" => DataKind::Gendf,
        "covariance" => DataKind::Covariance,
        _ => return Err(PyValueError::new_err(format!("kind must be \"endf\", \"gendf\" or \"covariance\", not {:?}", kind))),
    };
    if tapes.len() > 70 {
        return Err(PyValueError::new_err("select_materials: more than 70 tapes"));
    }
    if let Some(&(i, _)) = materials.iter().find(|&&(i, _)| i >= tapes.len()) {
        return Err(PyValueError::new_err(format!("select_materials: no tape {}", i)));
    }
    let ts: Vec<tape::Tape> = tapes.iter().map(get).collect();
    let sel = SelectOpts { kind, label: label.to_string(), materials, output: parse_mode(output)? };
    let o = options(threads)?;
    run(py, || {
        let refs: Vec<&tape::Tape> = ts.iter().collect();
        api::select_materials(&refs, &sel, &o)
    })
    .map(Tape::from_output)
}

// ---------------------------------------------------------------------------
// reconr, broadr, unresr

/// Reconstruct pointwise cross sections from the ENDF tape. Returns the
/// PENDF tape. An option that is None takes the NJOY default.
#[pyfunction]
#[pyo3(signature = (endf, *, mat, err, label="", tempr=None, errmax=None, errint=None,
                    cards=Vec::new(), grid=Vec::new(), output="binary", threads=None))]
#[allow(clippy::too_many_arguments)]
fn reconr(
    py: Python<'_>,
    endf: &Bound<'_, Tape>,
    mat: i32,
    err: f64,
    label: &str,
    tempr: Option<f64>,
    errmax: Option<f64>,
    errint: Option<f64>,
    cards: Vec<String>,
    grid: Vec<f64>,
    output: &str,
    threads: Option<usize>,
) -> PyResult<Tape> {
    let r = ReconrOpts {
        mat,
        err,
        label: label.to_string(),
        tempr,
        errmax,
        errint,
        cards,
        grid,
        output: parse_mode(output)?,
    };
    let (e, o) = (get(endf), options(threads)?);
    run(py, || api::reconr(&e, &r, &o)).map(Tape::from_output)
}

/// Doppler-broaden and thin the PENDF tape. The output PENDF tape has the
/// mode of the input PENDF tape.
#[pyfunction]
#[pyo3(signature = (endf, pendf, *, mat, temperatures, errthn, restart=false, bootstrap=false,
                    temp1=None, thnmax=None, errmax=None, errint=None, threads=None))]
#[allow(clippy::too_many_arguments)]
fn broadr(
    py: Python<'_>,
    endf: &Bound<'_, Tape>,
    pendf: &Bound<'_, Tape>,
    mat: i32,
    temperatures: Vec<f64>,
    errthn: f64,
    restart: bool,
    bootstrap: bool,
    temp1: Option<f64>,
    thnmax: Option<f64>,
    errmax: Option<f64>,
    errint: Option<f64>,
    threads: Option<usize>,
) -> PyResult<Tape> {
    let b = BroadrOpts { mat, temperatures, errthn, restart, bootstrap, temp1, thnmax, errmax, errint };
    let (e, p, o) = (get(endf), get(pendf), options(threads)?);
    run(py, || api::broadr(&e, &p, &b, &o)).map(Tape::from_output)
}

/// Unresolved-resonance self-shielded cross sections. The output PENDF
/// tape has the mode of the input PENDF tape.
#[pyfunction]
#[pyo3(signature = (endf, pendf, *, mat, temperatures, sigma_zeros, print=false, threads=None))]
#[allow(clippy::too_many_arguments)]
fn unresr(
    py: Python<'_>,
    endf: &Bound<'_, Tape>,
    pendf: &Bound<'_, Tape>,
    mat: i32,
    temperatures: Vec<f64>,
    sigma_zeros: Vec<f64>,
    print: bool,
    threads: Option<usize>,
) -> PyResult<Tape> {
    let u = UnresrOpts { mat, temperatures, sigma_zeros, print };
    let (e, p, o) = (get(endf), get(pendf), options(threads)?);
    run(py, || api::unresr(&e, &p, &u, &o)).map(Tape::from_output)
}

// ---------------------------------------------------------------------------
// heatr, gaspr

/// Heating (KERMA) and damage energy production. Returns the output PENDF
/// tape (in the mode of the input PENDF tape), or, with `plot=True`, the
/// tuple (PENDF tape, plot tape). `q_values` is a list of (MT, Q in eV).
#[pyfunction]
#[pyo3(signature = (endf, pendf, *, mat, partial_kermas=Vec::new(), q_values=Vec::new(), ntemp=0,
                    local=false, iprint=0, ed=None, plot=false, threads=None))]
#[allow(clippy::too_many_arguments)]
fn heatr<'py>(
    py: Python<'py>,
    endf: &Bound<'py, Tape>,
    pendf: &Bound<'py, Tape>,
    mat: i32,
    partial_kermas: Vec<i32>,
    q_values: Vec<(i32, f64)>,
    ntemp: i32,
    local: bool,
    iprint: i32,
    ed: Option<f64>,
    plot: bool,
    threads: Option<usize>,
) -> PyResult<Bound<'py, PyAny>> {
    if q_values.iter().any(|&(_, q)| !(q < 99e6)) {
        return Err(PyValueError::new_err("heatr: a variable Q value (Q >= 99e6) is not supported"));
    }
    let h = HeatrOpts { mat, partial_kermas, q_values, ntemp, local, iprint, ed, plot };
    let (e, p, o) = (get(endf), get(pendf), options(threads)?);
    let r = run(py, || api::heatr(&e, &p, &h, &o))?;
    let tape = Tape::from_run(r.tape, &r.listing, &r.terminal);
    match r.plot {
        Some(pl) => Ok((tape, Tape::from_run(pl, &r.listing, &r.terminal)).into_pyobject(py)?.into_any()),
        None => Ok(Bound::new(py, tape)?.into_any()),
    }
}

/// Gas production (MT203 to MT207). The output PENDF tape has the mode of
/// the input PENDF tape.
#[pyfunction]
#[pyo3(signature = (endf, pendf, *, threads=None))]
fn gaspr(py: Python<'_>, endf: &Bound<'_, Tape>, pendf: &Bound<'_, Tape>, threads: Option<usize>) -> PyResult<Tape> {
    let (e, p, o) = (get(endf), get(pendf), options(threads)?);
    run(py, || api::gaspr(&e, &p, &o)).map(Tape::from_output)
}

// ---------------------------------------------------------------------------
// thermr, purr

/// Thermal scattering cross sections and distributions. `thermal` is the
/// thermal scattering tape (MF7, for example from `leapr`), or None (for a
/// free gas). The output PENDF tape has the mode of the input PENDF tape.
#[pyfunction]
#[pyo3(signature = (thermal, pendf, *, mat, temperatures, nbin, iinc, mtref, tol, emax, mat_thermal=0,
                    icoh=0, iform=None, natom=None, iprint=0, threads=None))]
#[allow(clippy::too_many_arguments)]
fn thermr(
    py: Python<'_>,
    thermal: Option<Bound<'_, Tape>>,
    pendf: &Bound<'_, Tape>,
    mat: i32,
    temperatures: Vec<f64>,
    nbin: i32,
    iinc: i32,
    mtref: i32,
    tol: f64,
    emax: f64,
    mat_thermal: i32,
    icoh: i32,
    iform: Option<i32>,
    natom: Option<i32>,
    iprint: i32,
    threads: Option<usize>,
) -> PyResult<Tape> {
    let t = ThermrOpts { mat_thermal, mat, nbin, temperatures, iinc, icoh, iform, natom, mtref, iprint, tol, emax };
    let (th, p, o) = (thermal.as_ref().map(get), get(pendf), options(threads)?);
    run(py, || api::thermr(th.as_ref(), &p, &t, &o)).map(Tape::from_output)
}

/// Probability tables for the unresolved range. The output PENDF tape has
/// the mode of the input PENDF tape.
#[pyfunction]
#[pyo3(signature = (endf, pendf, *, mat, temperatures, sigma_zeros, nbin, nladr, iprint=1, nunx=0,
                    threads=None))]
#[allow(clippy::too_many_arguments)]
fn purr(
    py: Python<'_>,
    endf: &Bound<'_, Tape>,
    pendf: &Bound<'_, Tape>,
    mat: i32,
    temperatures: Vec<f64>,
    sigma_zeros: Vec<f64>,
    nbin: i32,
    nladr: i32,
    iprint: i32,
    nunx: i32,
    threads: Option<usize>,
) -> PyResult<Tape> {
    let u = PurrOpts { mat, temperatures, sigma_zeros, nbin, nladr, iprint, nunx };
    let (e, p, o) = (get(endf), get(pendf), options(threads)?);
    run(py, || api::purr(&e, &p, &u, &o)).map(Tape::from_output)
}

// ---------------------------------------------------------------------------
// leapr

/// A leapr temperature from a dict (the keys are the `LeaprTemp` fields).
fn leapr_temp(d: &Bound<'_, PyAny>) -> PyResult<LeaprTemp> {
    let d = d.cast::<PyDict>().map_err(|_| PyValueError::new_err("leapr: a temperature must be a dict"))?;
    let mut t = LeaprTemp::default();
    let mut has_temperature = false;
    for (k, v) in d.iter() {
        let k: String = k.extract()?;
        match k.as_str() {
            "temperature" => {
                t.temperature = v.extract()?;
                has_temperature = true;
            }
            "delta" => t.delta = v.extract()?,
            "rho" => t.rho = v.extract()?,
            "twt" => t.twt = v.extract()?,
            "c" => t.c = v.extract()?,
            "tbeta" => t.tbeta = v.extract()?,
            "oscillators" => t.oscillators = v.extract()?,
            "dka" => t.dka = v.extract()?,
            "ska" => t.ska = v.extract()?,
            "cfrac" => t.cfrac = v.extract()?,
            _ => return Err(PyValueError::new_err(format!("leapr: unknown temperature key {:?}", k))),
        }
    }
    if !has_temperature {
        return Err(PyValueError::new_err("leapr: a temperature dict needs the key \"temperature\""));
    }
    Ok(t)
}

fn leapr_temps(l: &Bound<'_, PyAny>) -> PyResult<Vec<LeaprTemp>> {
    l.try_iter()?.map(|d| leapr_temp(&d?)).collect()
}

/// The leapr secondary scatterer from a dict (the keys are the
/// `LeaprSecondary` fields).
fn leapr_secondary(d: &Bound<'_, PyAny>) -> PyResult<LeaprSecondary> {
    let d = d.cast::<PyDict>().map_err(|_| PyValueError::new_err("leapr: secondary must be a dict"))?;
    let mut s = LeaprSecondary::default();
    for (k, v) in d.iter() {
        let k: String = k.extract()?;
        match k.as_str() {
            "b7" => s.b7 = v.extract()?,
            "aws" => s.aws = v.extract()?,
            "sps" => s.sps = v.extract()?,
            "mss" => s.mss = v.extract()?,
            "temperatures" => s.temperatures = leapr_temps(&v)?,
            _ => return Err(PyValueError::new_err(format!("leapr: unknown secondary key {:?}", k))),
        }
    }
    Ok(s)
}

/// Compute the thermal scattering law S(alpha,beta). Returns the ENDF File 7
/// tape. `temperatures` is a list of dicts with the keys temperature,
/// delta, rho, twt, c, tbeta, oscillators (a list of (energy, weight)), dka,
/// ska and cfrac (all but temperature are 0 or empty if not given).
/// `secondary` is None or a dict with the keys b7, aws, sps, mss and
/// temperatures.
#[pyfunction]
#[pyo3(signature = (*, mat, za, awr, spr, npr, alpha, beta, temperatures, title="", iprint=1, nphon=100,
                    isabt=0, ilog=0, smin=1.0e-75, iel=0, ncold=0, nsk=0, secondary=None, lat=0,
                    comments=Vec::new(), output="binary", threads=None))]
#[allow(clippy::too_many_arguments)]
fn leapr(
    py: Python<'_>,
    mat: i32,
    za: f64,
    awr: f64,
    spr: f64,
    npr: i32,
    alpha: Vec<f64>,
    beta: Vec<f64>,
    temperatures: &Bound<'_, PyAny>,
    title: &str,
    iprint: i32,
    nphon: i32,
    isabt: i32,
    ilog: i32,
    smin: f64,
    iel: i32,
    ncold: i32,
    nsk: i32,
    secondary: Option<&Bound<'_, PyAny>>,
    lat: i32,
    comments: Vec<String>,
    output: &str,
    threads: Option<usize>,
) -> PyResult<Tape> {
    let temperatures = leapr_temps(temperatures)?;
    let secondary = secondary.map(leapr_secondary).transpose()?;
    if let Some(s) = &secondary {
        if !(s.b7 > 0.0) && s.temperatures.len() != temperatures.len() {
            return Err(PyValueError::new_err(
                "leapr: the secondary scatterer needs the same number of temperatures",
            ));
        }
    }
    let l = LeaprOpts {
        title: title.to_string(),
        iprint,
        nphon,
        mat,
        za,
        isabt,
        ilog,
        smin,
        awr,
        spr,
        npr,
        iel,
        ncold,
        nsk,
        secondary,
        alpha,
        beta,
        lat,
        temperatures,
        comments,
        output: parse_mode(output)?,
    };
    let o = options(threads)?;
    run(py, || api::leapr(&l, &o)).map(Tape::from_output)
}

// ---------------------------------------------------------------------------
// mixr, resxsr

/// Mix the cross sections of materials on PENDF tapes. `materials` has one
/// (MAT, weight) for each tape, in order; `mts` are the MT numbers to mix.
#[pyfunction]
#[pyo3(signature = (tapes, *, materials, mts, temperature, mat, za, awr, description="", output="binary",
                    threads=None))]
#[allow(clippy::too_many_arguments)]
fn mixr(
    py: Python<'_>,
    tapes: Vec<Bound<'_, Tape>>,
    materials: Vec<(i32, f64)>,
    mts: Vec<i32>,
    temperature: f64,
    mat: i32,
    za: f64,
    awr: f64,
    description: &str,
    output: &str,
    threads: Option<usize>,
) -> PyResult<Tape> {
    if tapes.is_empty() || tapes.len() > 10 {
        return Err(PyValueError::new_err("mixr: 1 to 10 tapes"));
    }
    if materials.len() != tapes.len() {
        return Err(PyValueError::new_err("mixr: one material for each tape"));
    }
    if mts.is_empty() || mts.len() > 20 {
        return Err(PyValueError::new_err("mixr: 1 to 20 MT numbers"));
    }
    let m = MixrOpts {
        mts,
        materials,
        temperature,
        mat,
        za,
        awr,
        description: description.to_string(),
        output: parse_mode(output)?,
    };
    let ts: Vec<tape::Tape> = tapes.iter().map(get).collect();
    let o = options(threads)?;
    run(py, || {
        let refs: Vec<&tape::Tape> = ts.iter().collect();
        api::mixr(&refs, &m, &o)
    })
    .map(Tape::from_output)
}

/// A RESXS resonance cross section file (CCCC format, a binary tape).
/// `materials` is a list of (name, MAT, index in `tapes`).
#[pyfunction]
#[pyo3(signature = (tapes, *, materials, maxt, efirst, elast, eps, user="", version=0, text=Vec::new(),
                    threads=None))]
#[allow(clippy::too_many_arguments)]
fn resxsr(
    py: Python<'_>,
    tapes: Vec<Bound<'_, Tape>>,
    materials: Vec<(String, i32, usize)>,
    maxt: i32,
    efirst: f64,
    elast: f64,
    eps: f64,
    user: &str,
    version: i32,
    text: Vec<String>,
    threads: Option<usize>,
) -> PyResult<Tape> {
    if let Some((_, _, i)) = materials.iter().find(|m| m.2 >= tapes.len()) {
        return Err(PyValueError::new_err(format!("resxsr: no tape {}", i)));
    }
    let x = ResxsrOpts { materials, maxt, efirst, elast, eps, user: user.to_string(), version, text };
    let ts: Vec<tape::Tape> = tapes.iter().map(get).collect();
    let o = options(threads)?;
    run(py, || {
        let refs: Vec<&tape::Tape> = ts.iter().collect();
        api::resxsr(&refs, &x, &o)
    })
    .map(Tape::from_output)
}

// ---------------------------------------------------------------------------
// gaminr, groupr

/// Multigroup photon interaction cross sections. `endf` is the photon ENDF
/// tape, `pendf` its PENDF tape. Each material in `materials` uses the
/// reaction list `reactions` (a list of (MF, MT, name)); with `auto=True`
/// all the standard reactions follow the list. Returns the GENDF tape.
#[pyfunction]
#[pyo3(signature = (endf, pendf, *, materials, igg, iwt, lord, title="", iprint=1, groups=Vec::new(),
                    weight=Vec::new(), reactions=Vec::new(), auto=true, output="binary", threads=None))]
#[allow(clippy::too_many_arguments)]
fn gaminr(
    py: Python<'_>,
    endf: &Bound<'_, Tape>,
    pendf: &Bound<'_, Tape>,
    materials: Vec<i32>,
    igg: i32,
    iwt: i32,
    lord: i32,
    title: &str,
    iprint: i32,
    groups: Vec<f64>,
    weight: Vec<f64>,
    reactions: Vec<(i32, i32, String)>,
    auto: bool,
    output: &str,
    threads: Option<usize>,
) -> PyResult<Tape> {
    if materials.is_empty() || materials.iter().any(|&m| m <= 0) {
        return Err(PyValueError::new_err("gaminr: one or more materials, each positive"));
    }
    if reactions.iter().any(|r| r.0 <= 0) {
        return Err(PyValueError::new_err("gaminr: a reaction MF must be positive"));
    }
    let g = GaminrOpts {
        materials,
        igg,
        iwt,
        lord,
        iprint,
        title: title.to_string(),
        groups,
        weight,
        reactions,
        auto,
        output: parse_mode(output)?,
    };
    let (e, p, o) = (get(endf), get(pendf), options(threads)?);
    run(py, || api::gaminr(&e, &p, &g, &o)).map(Tape::from_output)
}

/// The groupr flux calculator input from a dict (the keys are the
/// `GrouprFlux` fields).
fn groupr_flux(d: &Bound<'_, PyAny>) -> PyResult<GrouprFlux> {
    let d = d.cast::<PyDict>().map_err(|_| PyValueError::new_err("groupr: flux must be a dict"))?;
    let mut f = GrouprFlux::default();
    for (k, v) in d.iter() {
        let k: String = k.extract()?;
        match k.as_str() {
            "fehi" => f.fehi = v.extract()?,
            "sigpot" => f.sigpot = v.extract()?,
            "nflmax" => f.nflmax = v.extract()?,
            "jsigz" => f.jsigz = v.extract()?,
            "alpha2" => f.alpha2 = v.extract()?,
            "sam" => f.sam = v.extract()?,
            "beta" => f.beta = v.extract()?,
            "alpha3" => f.alpha3 = v.extract()?,
            "gamma" => f.gamma = v.extract()?,
            _ => return Err(PyValueError::new_err(format!("groupr: unknown flux key {:?}", k))),
        }
    }
    Ok(f)
}

/// Multigroup cross sections (GENDF) for one material. `reactions` is the
/// list of (MF, MT or None for all the reactions of MF, name) for each
/// temperature. `flux` (a dict with the keys fehi, sigpot, nflmax, jsigz,
/// alpha2, sam, beta, alpha3 and gamma) is needed when (and only when)
/// `iwt` is negative. Returns the GENDF tape.
#[pyfunction]
#[pyo3(signature = (endf, pendf, *, mat, ign, igg, iwt, lord, temperatures, sigma_zeros, reactions, title="",
                    iprint=1, ismooth=1, neutron_groups=Vec::new(), gamma_groups=Vec::new(),
                    weight=Vec::new(), flux=None, output="binary", threads=None))]
#[allow(clippy::too_many_arguments)]
fn groupr(
    py: Python<'_>,
    endf: &Bound<'_, Tape>,
    pendf: &Bound<'_, Tape>,
    mat: i32,
    ign: i32,
    igg: i32,
    iwt: i32,
    lord: i32,
    temperatures: Vec<f64>,
    sigma_zeros: Vec<f64>,
    reactions: Vec<(i32, Option<i32>, String)>,
    title: &str,
    iprint: i32,
    ismooth: i32,
    neutron_groups: Vec<f64>,
    gamma_groups: Vec<f64>,
    weight: Vec<f64>,
    flux: Option<Bound<'_, PyAny>>,
    output: &str,
    threads: Option<usize>,
) -> PyResult<Tape> {
    if mat <= 0 {
        return Err(PyValueError::new_err("groupr: the material must be positive"));
    }
    if iwt == 0 {
        return Err(PyValueError::new_err("groupr: iwt 0 (the flux from a tape) is not supported"));
    }
    if (iwt < 0) != flux.is_some() {
        return Err(PyValueError::new_err("groupr: flux is needed when (and only when) iwt is negative"));
    }
    if temperatures.is_empty() || sigma_zeros.is_empty() {
        return Err(PyValueError::new_err("groupr: no temperature or sigma zero"));
    }
    if reactions.iter().any(|r| r.0 <= 0) {
        return Err(PyValueError::new_err("groupr: a reaction MF must be positive"));
    }
    let g = GrouprOpts {
        mat,
        ign,
        igg,
        iwt,
        lord,
        iprint,
        ismooth,
        title: title.to_string(),
        temperatures,
        sigma_zeros,
        neutron_groups,
        gamma_groups,
        weight,
        flux: flux.as_ref().map(groupr_flux).transpose()?,
        reactions,
        output: parse_mode(output)?,
    };
    let (e, p, o) = (get(endf), get(pendf), options(threads)?);
    run(py, || api::groupr(&e, &p, &g, &o)).map(Tape::from_output)
}

// ---------------------------------------------------------------------------
// dtfr, powr

/// DTF format tables from a GENDF tape (`pendf` can be None). `edits` is a
/// list of (position, MT, multiplicity); `materials` is a list of (name,
/// MAT, sigma zero index, temperature). Returns the output tape (text), or,
/// with `plot=True`, the tuple (output tape, plot tape).
#[pyfunction]
#[pyo3(signature = (gendf, pendf, *, materials, iprint=0, ifilm=0, iedit=0, nlmax=0, ng=0, iptotl=0,
                    ipingp=0, itabl=0, nthrm=0, mti=0, mtc=0, nlc=0, edit_names=Vec::new(),
                    edits=Vec::new(), nptabl=0, ngp=0, plot=false, threads=None))]
#[allow(clippy::too_many_arguments)]
fn dtfr<'py>(
    py: Python<'py>,
    gendf: &Bound<'py, Tape>,
    pendf: Option<Bound<'py, Tape>>,
    materials: Vec<(String, i32, i32, f64)>,
    iprint: i32,
    ifilm: i32,
    iedit: i32,
    nlmax: i32,
    ng: i32,
    iptotl: i32,
    ipingp: i32,
    itabl: i32,
    nthrm: i32,
    mti: i32,
    mtc: i32,
    nlc: i32,
    edit_names: Vec<String>,
    edits: Vec<(i32, i32, i32)>,
    nptabl: i32,
    ngp: i32,
    plot: bool,
    threads: Option<usize>,
) -> PyResult<Bound<'py, PyAny>> {
    if materials.iter().any(|m| m.1 == 0) {
        return Err(PyValueError::new_err("dtfr: a material must not be 0"));
    }
    let d = DtfrOpts {
        iprint,
        ifilm,
        iedit,
        nlmax,
        ng,
        iptotl,
        ipingp,
        itabl,
        nthrm,
        mti,
        mtc,
        nlc,
        edit_names,
        edits,
        nptabl,
        ngp,
        materials,
        plot,
    };
    let (g, p, o) = (get(gendf), pendf.as_ref().map(get), options(threads)?);
    let r = run(py, || api::dtfr(&g, p.as_ref(), &d, &o))?;
    let tape = Tape::from_run(r.tape, &r.listing, &r.terminal);
    match r.plot {
        Some(pl) => Ok((tape, Tape::from_run(pl, &r.listing, &r.terminal)).into_pyobject(py)?.into_any()),
        None => Ok(Bound::new(py, tape)?.into_any()),
    }
}

/// A dict as a list of (key, value), with a check that the keys are in
/// `keys` and that `mat` is there.
fn powr_items<'py>(d: &Bound<'py, PyAny>, keys: &[&str]) -> PyResult<Vec<(String, Bound<'py, PyAny>)>> {
    let d = d.cast::<PyDict>().map_err(|_| PyValueError::new_err("powr: a material must be a dict"))?;
    let mut items = Vec::new();
    for (k, v) in d.iter() {
        let k: String = k.extract()?;
        if !keys.contains(&k.as_str()) {
            return Err(PyValueError::new_err(format!("powr: unknown material key {:?}", k)));
        }
        items.push((k, v));
    }
    if !items.iter().any(|(k, _)| k == "mat") {
        return Err(PyValueError::new_err("powr: a material dict needs the key \"mat\""));
    }
    Ok(items)
}

/// A powr fast library material from a dict (the keys are the `PowrFast`
/// fields).
fn powr_fast(d: &Bound<'_, PyAny>) -> PyResult<PowrFast> {
    let mut m = PowrFast::default();
    for (k, v) in powr_items(d, &["mat", "rtemp", "iff", "nsgz", "izref", "name", "fission_spectrum"])? {
        match k.as_str() {
            "mat" => m.mat = v.extract()?,
            "rtemp" => m.rtemp = v.extract()?,
            "iff" => m.iff = v.extract()?,
            "nsgz" => m.nsgz = v.extract()?,
            "izref" => m.izref = v.extract()?,
            "name" => m.name = v.extract()?,
            _ => m.fission_spectrum = v.extract()?,
        }
    }
    if m.mat <= 0 {
        return Err(PyValueError::new_err("powr: a material must be positive"));
    }
    Ok(m)
}

/// A powr thermal library material from a dict (the keys are the
/// `PowrThermal` fields).
fn powr_thermal(d: &Bound<'_, PyAny>) -> PyResult<PowrThermal> {
    let mut m = PowrThermal::default();
    for (k, v) in powr_items(d, &["mat", "idtemp", "name", "itrc", "mti", "mtc", "values"])? {
        match k.as_str() {
            "mat" => m.mat = v.extract()?,
            "idtemp" => m.idtemp = v.extract()?,
            "name" => m.name = v.extract()?,
            "itrc" => m.itrc = v.extract()?,
            "mti" => m.mti = v.extract()?,
            "mtc" => m.mtc = v.extract()?,
            _ => m.values = v.extract()?,
        }
    }
    if m.mat == 0 {
        return Err(PyValueError::new_err("powr: a material must not be 0"));
    }
    if m.values.len() > 8 {
        return Err(PyValueError::new_err("powr: more than 8 values"));
    }
    Ok(m)
}

/// The materials of powr lib 1 or 2, made with `f`.
fn powr_list<T>(
    materials: &Option<Bound<'_, PyAny>>,
    cards: &Option<String>,
    f: fn(&Bound<'_, PyAny>) -> PyResult<T>,
) -> PyResult<Vec<T>> {
    match (materials, cards) {
        (Some(m), None) => m.try_iter()?.map(|d| f(&d?)).collect(),
        _ => Err(PyValueError::new_err("powr: lib 1 and 2 take materials (and no cards)")),
    }
}

/// Input for the EPRI-CELL and EPRI-CPM codes from a GENDF tape. `lib` 1
/// (fast) and 2 (thermal) take `materials`, a list of dicts (lib 1 keys:
/// mat, rtemp, iff, nsgz, izref, name, fission_spectrum; lib 2 keys: mat,
/// idtemp, name, itrc, mti, mtc, values). `lib` 3 (CPM) takes `cards`, the
/// deck cards after card 2. Returns the output tape (text).
#[pyfunction]
#[pyo3(signature = (gendf, *, lib, materials=None, cards=None, iprint=0, iclaps=0, threads=None))]
#[allow(clippy::too_many_arguments)]
fn powr(
    py: Python<'_>,
    gendf: &Bound<'_, Tape>,
    lib: i32,
    materials: Option<Bound<'_, PyAny>>,
    cards: Option<String>,
    iprint: i32,
    iclaps: i32,
    threads: Option<usize>,
) -> PyResult<Tape> {
    let lib = match lib {
        1 => PowrLib::Fast(powr_list(&materials, &cards, powr_fast)?),
        2 => PowrLib::Thermal(powr_list(&materials, &cards, powr_thermal)?),
        3 => match (&materials, cards) {
            (None, Some(c)) => PowrLib::Cpm(c),
            _ => return Err(PyValueError::new_err("powr: lib 3 takes cards (and no materials)")),
        },
        _ => return Err(PyValueError::new_err(format!("powr: lib must be 1, 2 or 3, not {}", lib))),
    };
    let p = PowrOpts { lib, iprint, iclaps };
    let (g, o) = (get(gendf), options(threads)?);
    run(py, || api::powr(&g, &p, &o)).map(Tape::from_output)
}

// ---------------------------------------------------------------------------

#[pymodule]
fn rustjoy(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Tape>()?;
    m.add("NjoyError", m.py().get_type::<NjoyError>())?;
    m.add_function(wrap_pyfunction!(to_binary, m)?)?;
    m.add_function(wrap_pyfunction!(to_text, m)?)?;
    m.add_function(wrap_pyfunction!(select_materials, m)?)?;
    m.add_function(wrap_pyfunction!(reconr, m)?)?;
    m.add_function(wrap_pyfunction!(broadr, m)?)?;
    m.add_function(wrap_pyfunction!(unresr, m)?)?;
    m.add_function(wrap_pyfunction!(heatr, m)?)?;
    m.add_function(wrap_pyfunction!(gaspr, m)?)?;
    m.add_function(wrap_pyfunction!(thermr, m)?)?;
    m.add_function(wrap_pyfunction!(purr, m)?)?;
    m.add_function(wrap_pyfunction!(leapr, m)?)?;
    m.add_function(wrap_pyfunction!(mixr, m)?)?;
    m.add_function(wrap_pyfunction!(resxsr, m)?)?;
    m.add_function(wrap_pyfunction!(gaminr, m)?)?;
    m.add_function(wrap_pyfunction!(groupr, m)?)?;
    m.add_function(wrap_pyfunction!(dtfr, m)?)?;
    m.add_function(wrap_pyfunction!(powr, m)?)?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    Ok(())
}
