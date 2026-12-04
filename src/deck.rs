//! Run NJOY modules as library calls.
//!
//! [`run_module`] runs one module on tapes in memory and gives back the tapes
//! that it wrote, its listing and its terminal output. It reads no files and
//! writes no files, and each call starts from new state: the result is the
//! same as NJOY2016 running that module alone, and two calls with the same
//! inputs give the same bytes. Calls on different threads at the same time
//! do not change each other.
//!
//! A [`DeckState`] is the state of a whole deck: the input cards, the units
//! and tapes, the listing, the variables of the `endf` module and the saved
//! state of each module. NJOY2016 keeps some module state from one call of a
//! module to the next in a deck (see `docs/API_PLAN.md`, step 1 notes), so
//! the `rustjoy` command runs a deck with one `DeckState`, and its output
//! stays the same as NJOY2016.
//!
//! Until step 4 of the plan, an error in a module (`Ctx::error`, a run-time
//! error) unwinds out of `run_module` with a [`crate::fio::Exit`] value.

use std::collections::BTreeMap;

use crate::endf::Ctx;
use crate::fio::Io;
use crate::tape::{Tape, TapeStore};
use crate::{
    broadr, dtfr, ffmt, gaminr, gaspr, groupr, heatr, leapr, mixr, moder, powr, purr, reconr, resxsr, thermr,
    unresr, util,
};

/// Options for a run.
#[derive(Clone, Debug)]
pub struct Options {
    /// Number of threads for the work that runs ahead in parallel (1: none).
    /// The results do not depend on it.
    pub threads: usize,
}

impl Default for Options {
    /// As many threads as CPUs.
    fn default() -> Options {
        Options { threads: util::default_threads() }
    }
}

/// The result of [`run_module`].
#[derive(Clone, Debug)]
pub struct Output {
    /// The tapes that the module wrote, by file name (`tape21`, ...).
    pub tapes: BTreeMap<String, Tape>,
    /// The listing (the `output` file of NJOY).
    pub listing: Vec<u8>,
    /// The terminal output (standard output of NJOY).
    pub terminal: Vec<u8>,
}

/// Run the module `name` (`reconr`, `broadr`, ...) with the input `cards`
/// (the cards that follow the module name in a deck) on the tapes `tapes`
/// (by file name: `tape20`, ...). A tape is read in the mode of the unit
/// that opens it, as a file would be.
pub fn run_module(name: &str, cards: &str, tapes: impl IntoIterator<Item = (String, Tape)>, opts: &Options) -> Output {
    let mut store = TapeStore::new();
    for (n, t) in tapes {
        store.insert(&n, t);
    }
    let mut io = Io::new(cards.as_bytes().to_vec(), store);
    io.term = Some(Vec::new());
    let mut deck = DeckState::new(io, opts);
    deck.run_module(name);
    // the end of the program: the units that are still open are written
    deck.ctx.io.flush_all();
    let io = &mut deck.ctx.io;
    Output {
        tapes: io.tapes.changes().filter_map(|(n, t)| t.map(|t| (n.to_string(), t.clone()))).collect(),
        listing: std::mem::take(&mut io.out),
        terminal: io.term.take().unwrap_or_default(),
    }
}

/// The state of an NJOY deck: the I/O and `endf` variables (`ctx`) and the
/// state that each module keeps from one call to the next.
pub struct DeckState {
    pub ctx: Ctx,
    reconr: reconr::Reconr,
    broadr: broadr::Broadr,
    heatr: heatr::Heatr,
    moder: moder::Moder,
    thermr: thermr::Thermr,
    unresr: unresr::Unresr,
    purr: purr::Purr,
    leapr: leapr::Leapr,
    mixr: mixr::Mixr,
    resxsr: resxsr::Resxsr,
    dtfr: dtfr::Dtfr,
    gaminr: gaminr::Gaminr,
    groupr: groupr::Groupr,
    powr: powr::Powr,
}

impl DeckState {
    /// A new deck that reads its cards from `io.input`.
    pub fn new(io: Box<Io>, opts: &Options) -> DeckState {
        let mut ctx = Ctx::new(io);
        ctx.npage = (ctx.npage / 102) * 102;
        ctx.threads = opts.threads.max(1);
        DeckState {
            ctx,
            reconr: reconr::Reconr::new(),
            broadr: broadr::Broadr::new(),
            heatr: heatr::Heatr::new(),
            moder: moder::Moder::new(),
            thermr: thermr::Thermr::new(),
            unresr: unresr::Unresr::new(),
            purr: purr::Purr::new(),
            leapr: leapr::Leapr::new(),
            mixr: mixr::Mixr::new(),
            resxsr: resxsr::Resxsr::new(),
            dtfr: dtfr::Dtfr::new(),
            gaminr: gaminr::Gaminr::new(),
            groupr: groupr::Groupr::new(),
            powr: powr::Powr::new(),
        }
    }

    /// Run the module `name`; it reads its cards from the deck input.
    /// `--` (a comment card) does nothing. Another name is an error, as in
    /// NJOY.
    pub fn run_module(&mut self, name: &str) {
        let c = &mut self.ctx;
        match name {
            "reconr" => self.reconr.reconr(c),
            "broadr" => self.broadr.broadr(c),
            "heatr" => self.heatr.heatr(c),
            "moder" => self.moder.moder(c),
            "thermr" => self.thermr.thermr(c),
            "unresr" => self.unresr.unresr(c),
            "gaspr" => gaspr::gaspr(c),
            "purr" => self.purr.purr(c),
            "leapr" => self.leapr.leapr(c),
            "mixr" => self.mixr.mixr(c),
            "resxsr" => self.resxsr.resxsr(c),
            "dtfr" => self.dtfr.dtfr(c),
            "groupr" => self.groupr.groupr(c),
            "powr" => self.powr.powr(c),
            "gaminr" => self.gaminr.gaminr(c),
            "--" => {}
            _ => {
                let strng = format!("illegal module name---{}", ffmt::a(name, 6));
                c.error("njoy", &strng, " ");
            }
        }
    }
}
