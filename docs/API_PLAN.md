# Plan: a library API for rustjoy (tapes in, module, tapes out)

Status: steps 1 to 8 done.

## Goal

Call each rustjoy (NJOY) module as a function, from Rust and from Python,
with no files:

```python
import rustjoy
endf  = rustjoy.Tape.from_file("n-Fe056.tendl")
pendf = rustjoy.reconr(endf, mat=2631, err=0.001)
pendf = rustjoy.broadr(endf, pendf, mat=2631, temperatures=[293.6])
```

Rules:

* **Tapes in, module, tapes out.** A call never changes its input tapes. It
  returns new output tapes and the listing. Some modules read two or more
  tapes (an ENDF and a PENDF tape), some write more than one, and LEAPR
  reads none.
* **Idempotent.** The same inputs give the same output bytes, on any thread
  and with any number of other calls running at the same time.
* **No shared or global state.** All state lives in the call. Constant tables
  that are built once and never change (`OnceLock`) are allowed.
* **No change to the results.** The API output is byte for byte the same as
  the `rustjoy` command (and so the same as NJOY2016). The `rustjoy`
  command becomes a thin loop on the API and keeps its current output.
* **Tape mode matters.** A tape is text or binary. Text rounds the numbers
  and binary does not, so the mode is part of the input, as in a deck.

## What we know before we start

* Only the NJOY modules are in this plan. The PREPRO ports (`src/prepro`)
  are not.
* Global state in `src/` (not `src/prepro`): only values that do not change
  the results: the `fmath.rs` function pointer, the `OnceLock` constant
  tables (`util.rs`, `mathm.rs`), the prefetch panic hook and the
  `NJOY_PF_STATS` debug switch. Since step 3 the thread count is
  `Ctx::threads` (from `Options`), and the heatr `bacha` cache is in
  `Heatr`.
* Module structs (`Reconr`, `Heatr`, ...) live in a `deck::DeckState`. The
  `rustjoy` command keeps one for the whole deck (the Fortran SAVE
  behaviour); `deck::run_module` makes a new one for each call.
* Errors: `Ctx::error` (`util.rs`, about 377 calls) and `fatal_runtime`
  (`fio.rs`, also used by `groupr/weight.rs`). Both unwind with a
  `fio::Exit` value. Since step 4, `deck::run_module` returns
  `Err(NjoyError)`; only `main.rs` exits the process.
* Already checked: every example deck and the nis deck (Fe-56, Am-241,
  Li-7, Ta-181, O-16) give the same tapes when each module runs in its own
  new process. Step 1 checked the full corpus: some decks differ, because
  NJOY2016 itself carries state from one module call to the next (see
  "Notes").
* `fio.rs` holds every unit in memory as records. Since step 2 the units
  get their records from a `TapeStore` (`tape.rs`) and give them back to
  it; only `main.rs` reads and writes files.

## How to run the steps (Pro subscription)

Each step is small enough to finish within one usage period, and it ends
with all tests passing and a local commit.

* All steps go on one branch, `api-plan-step1`, and one pull request
  (thomasms/rustjoy#4). Each finished step is pushed to that branch (the
  user agreed to this). `main` is pushed only when the user says "push to
  main".
* Between steps, run `/compact` (or start a new session). A long
  conversation costs more, because each tool call reads it again. After
  `/compact`, say: "Do step N of docs/API_PLAN.md". The work reads this
  file and the files that the step names, and no more.
* At the end of the step, tick the step below, write the notes that the
  next step needs under "Notes", and commit.
* Long runs (the corpus) go in the background, and only their summary is
  read. This saves tokens.
* Effort: **high** for the steps marked "exact work" (a mistake changes
  results). **Medium** is enough for the steps marked "mechanical".

## Steps

### [x] 1. Safety check on the full corpus (small; mechanical)

* Add `tools/split_check.py`: run a deck in one process, then run each
  module in its own new process, and compare all tapes. (A first version is
  in the session scratchpad; write it again in `tools/`.)
* Run it in the background on all decks of the equivalence corpus
  (`tools/build_corpus.py` and the `make_variants_*.py` scripts). This
  needs no Fortran, because both runs use rustjoy.
* Done when: a list of decks that differ (expected: none). If some differ,
  write down which module and which state, and stop for a decision.

### [x] 2. `Tape` type and file-free I/O (medium; exact work)

* `src/tape.rs`: `Tape { mode: Text | Binary, records }`, with
  `from_file`, `from_bytes`, `to_bytes`, `to_file`. The bytes on disk are
  the same as now (gfortran record markers for binary tapes).
* `fio::Io` gets its tapes from a map (unit -> `Tape`) and returns the tapes
  that were written. It no longer reads or writes files itself.
* Remove `IO_PTR` and `flush_all_global`.
* `main.rs` loads `tapeNN` files on first use and writes them at the end,
  as now.
* Done when: `cargo test --release` passes (examples and number
  checks).

### [x] 3. Fresh state for each call (medium; exact work)

* `rustjoy::run_module(name, cards, tapes, &Options) -> Output` with
  `Output { tapes, listing, terminal }`. A new module struct and a new
  `Ctx` for each call.
* `Options { threads }` replaces the `NJOY_THREADS` value inside the
  library (the command still reads the variable and passes it on).
* Move heatr `BACHA_S` into the heatr state for the call.
* The state that NJOY2016 carries between module calls (see the step 1
  notes) goes into one `DeckState` value. `run_module` takes
  `&mut DeckState`. An API call makes a new one (so the result is the same as
  NJOY running that module alone). `main.rs` becomes a loop of
  `run_module` calls that share one `DeckState`, so the command output
  stays the same as NJOY2016.
* New tests: the same call twice gives the same bytes; 4 calls on 4 threads
  at the same time give the same bytes as one call.
* Done when: all tests pass, and `tools/split_check.py` gives the same
  results as in step 1 (only the cases listed in the notes differ).

### [x] 4. Errors become `Result` (medium; exact work)

* `Ctx::error`, `fatal_runtime` and the `groupr` exit start a typed unwind.
  `run_module` catches it and returns
  `Err(NjoyError { module, message, listing, exit_code })`.
* The `rustjoy` command prints the same messages and exits with the same
  code as now (77 or 2).
* Done when: all tests pass, and the corpus decks that end in an error give
  the same listing and exit code (`tools/compare.py` on a sample).

### [x] 5. Typed functions: moder, reconr, broadr, unresr (medium; mechanical)

* One options struct for each module (for example
  `ReconrOpts { mat, err, tempr, errmax, errint, cards: Vec<String>, .. }`),
  with the NJOY defaults. The function writes the cards from the options and
  calls `run_module`, so the input is read in the same way as now.
* moder becomes `to_binary`, `to_text` and `select_materials`.
* Done when: for each function, a test gives the same tapes as the matching
  deck through the `rustjoy` command.

### [x] 6. Typed functions: heatr, gaspr; the nis deck in Rust (small; mechanical)

* Add `heatr` and `gaspr`.
* A test runs the whole nis deck as function calls and compares the
  final PENDF tape with the deck run.

### [x] 7. Python bindings (medium; mechanical)

* `python/` with PyO3 and maturin: package `rustjoy`, class `Tape`
  (`from_file`, `from_bytes`, `to_file`, `mode`, `materials()`), the module
  functions from steps 5 and 6 with keyword arguments, and the exception
  `NjoyError`.
* Release the GIL while a module runs, so Python threads run in parallel.
* pytest: the nis deck in Python gives the stored checksums.
* CI: build wheels for Linux x86-64 and macOS arm64 (maturin action).

### [x] 8. Typed functions for the other modules (2 sessions; mechanical)

* [x] 8a: thermr, purr, leapr, mixr, resxsr.
* [x] 8b: dtfr, gaminr, groupr, powr.
* Each one also in Python, with a test against the command.

### [ ] 9. Use it in nis (optional; small)

* Replace the NJOY subprocess in `nisdata/pipeline.py` with calls to the
  Python package. Keep the old path as an option.

## Notes

(Each step adds what the next step must know here.)

### Step 1 (done)

`tools/split_check.py` ran on all 27 corpora of `tools/run_all.sh`
(NJOY_THREADS=1; decks with acer, errorr, ... start from tapes that the
Fortran NJOY made). 1591 cases: 1093 identical, 428 skipped (fewer than two
rustjoy modules), 70 differ. For each case that differs, the Fortran NJOY2016
gives the same difference, and rustjoy matches the Fortran in both ways
(checked on all 8 cases that are not nsh cases). So the differences are
NJOY2016 behaviour, not rustjoy errors. The state that carries over:

| State | Where | Effect | Cases |
|---|---|---|---|
| `nsh` (endf module) | `tpidio` | Sequence number of the tape label line of a text output tape. It counts up through the deck. | 62: moder 4, gaspr 5, gaspr-var 53 (line 1 only) |
| `elim` (SAVE, initial value) | reconr `lunion` | Keeps the smallest `eresr` of all materials so far, so the energy grid of a later material changes. | mixr-var: max, miss_18, miss_first, pair_pu |
| `nz`, gtflx/gpanel/gtff saved locals | gaminr | A second gaminr call gives a different output tape. | gaminr-var: t_two |
| `nx` (SAVE) | resxsr | A second resxsr call gives a different tape, or a runtime error. | resxsr-var: again, err_again |
| allocated module arrays | powr | A second powr call stops: "Attempting to allocate already allocated variable" (exit 2). | powr-var: err_c_twice |

The `nsh` and `elim` rows were isolated exactly (`elim` by resetting
fields one by one). For gaminr, resxsr and powr, the rows name the saved
state of the module; the exact field was not isolated. Step 3 moves all the
saved state of each module into `DeckState`, so this is enough.

(Results: scratchpad of the step 1 session, `step1/s-*/results.json`;
not kept.)

Decision for the API (step 3): an API call starts from new state, so it gives
the same result as NJOY running that module alone, and two calls with the
same inputs give the same bytes. The `rustjoy` command keeps one
`DeckState` for the whole deck, so its output stays the same as NJOY2016.

The nis deck has one call of each module except heatr (two calls on
different tapes). Its split run gave the same tapes, so it is not affected.

### Step 2 (done)

* `src/tape.rs`: `Tape { mode, records }` and `TapeStore`. The records are
  an `Arc<Vec<Vec<u8>>>`; a unit copies them only when it changes them, so
  an input tape is never changed.
* The store is keyed by **file name** (`tape20`, `fort.7`), not by unit
  number, as files on disk are (`fort.N` is the name of an implicit file).
  It holds, for each name: a tape (and whether this run wrote it), or
  "deleted". `openz` with a new file deletes the name; `close` writes it.
* Reading back is exactly as from a file: when the mode is different, or a
  text record holds a newline or ends in CR, the store makes the file bytes
  and reads them again. Otherwise it shares the records.
* `TapeStore::with_source(f)`: `f(name)` gives the bytes of a name that the
  store does not hold. `main.rs` uses it to read `tapeNN` files on first
  use. An API call (step 3) gives the input tapes with `insert` and no
  source.
* `Io::new(input_text, tapes)`; `io.tapes` is public. `flush_all` writes the
  open units into the store, not to files. `IO_PTR` and
  `flush_all_global` are removed.
* `Ctx::error` and `fatal_runtime` now unwind with
  `fio::Exit { code, message }` (77 and 2). `main.rs` runs the deck inside
  `catch_unwind`; on `Exit` it writes the listing and the changed tapes,
  prints the message and exits with the code. A worker thread still uses
  `WorkerAbort`. So step 4 only has to turn `Exit` into `NjoyError`.
* `main.rs`: `write_changes_to(".")` deletes a file before it writes it
  again when the run deleted it first, so a tape that is a symbolic link
  is replaced, not written through (as before).
* Checked: `cargo test --release` passes, and the old and new binaries give
  the same tapes, listing, stdout, stderr and exit code on all 27 corpora
  (1594 of 1595 cases; moder `10_2_a` cannot run, because its setup deck
  fails in the Fortran NJOY).

### Step 3 (done)

* `src/deck.rs`: `run_module(name, cards, tapes, &Options) -> Output`,
  `Options { threads }` (default: the number of CPUs) and
  `Output { tapes, listing, terminal }`. `tapes` in and out are by file
  name (`"tape20"` -> `Tape`); `Output::tapes` holds only the tapes that
  the module wrote. `cards` are the cards after the module name, without
  `stop`. The listing has no banner.
* `DeckState` holds the whole `Ctx` (I/O, deck input, listing, `endf`
  variables such as `nsh`) and the 14 module structs.
  `DeckState::run_module(name)` runs one module, which reads its cards from
  the deck input. Difference from the plan text: `run_module` (the API)
  does not take a `&mut DeckState`; it makes its own. A deck is read as one
  stream of cards (a module reads as many cards as it needs), so the
  command cannot cut it into one card list for each module; it calls
  `DeckState::run_module` instead, with the same state as before.
* Terminal output: `Io::term` is `Some(buffer)` in the API, `None` (standard
  output, as before) in the command.
* Threads: `Ctx::threads` replaces `util::threads()` in reconr, broadr,
  thermr, purr and leapr. The command sets it from `NJOY_THREADS`
  (`util::threads_from_env`). `util::threads()` stays only for
  `src/prepro`.
* An error still unwinds out of `run_module` with `fio::Exit` (step 4).
* `tests/api.rs`: the `sn119-heatr` deck run module by module through the
  API gives the reference tapes of NJOY2016; the same call twice gives the
  same bytes and leaves the input tape unchanged; 4 calls on 4 threads at
  the same time (reconr with 2 worker threads each, and heatr) give the
  same bytes as one call. The test masks moved to `tests/common`.
* Checked: `cargo test --release` passes. `tools/split_check.py` with the
  new binary gives the same result as step 1 for each of the 1591 cases.
  The step 2 and step 3 binaries give the same tapes, listing, stdout,
  stderr and exit code on all 27 corpora with `NJOY_THREADS=2` (1594 of
  1595 cases; moder `10_2_a` cannot run, see step 2).

### Step 4 (done)

* `deck::run_module` returns `Result<Output, NjoyError>`.
  `NjoyError { module, message, exit_code, listing, terminal, tapes }`:
  `message` is the error on one line (`***error in reconr***...`, or the
  Fortran run-time message); `listing`, `terminal` and `tapes` are what
  NJOY2016 leaves at the stop (the open units are written, as at the end of
  the program). It has `Display` and `std::error::Error`.
* `fio::Exit` has a new field `reason` (the one-line message).
  `DeckState::run_module` catches an `Exit` unwind and returns
  `Result<(), Exit>`; another panic (a bug) is not caught.
* `main.rs`: `run_deck` stops at the first `Err`. An `Exit` outside a module
  (the end of the input when it reads a module name) is still caught
  around the loop. Same messages and exit codes as before.
* `tests/api.rs`: 3 new tests: an NJOY error (status 77, the message is the
  last line of the listing), the end of the input (status 2) and a name
  that is not a module (77).
* Checked: `cargo test --release` passes. The step 3 and step 4 binaries
  give the same tapes, listing, stdout, stderr and exit code on all 27
  corpora with `NJOY_THREADS=2` (1590 of 1591 cases; moder `10_2_a` cannot
  run, see step 2). 76 of these cases end in an error: 64 with exit code
  77 and 12 with exit code 2.


### Step 5 (done)

* `src/api.rs`: `to_binary`, `to_text`, `select_materials` (moder),
  `reconr`, `broadr` and `unresr`. Each takes the input tapes, an options
  struct and `&deck::Options`, and returns
  `Result<TapeOutput, NjoyError>`; `TapeOutput { tape, listing, terminal }`.
* Options structs: `ReconrOpts`, `BroadrOpts`, `UnresrOpts` (one material
  each), `SelectOpts` (with `DataKind`). Each has `new(...)` with the values
  that NJOY needs; the others are the NJOY defaults. A field that is `None`
  is a null value in the card, so the module itself sets the default (the
  same as a deck that leaves it out).
* The function writes the cards and calls `deck::run_module`. Fixed units:
  the input tapes on 20, 21, ... and the output tape on the next unit. The
  sign comes from the tape mode (`Mode`) of the input, or from `output`
  in the options (reconr default: binary). broadr and unresr write the
  mode of the input PENDF tape (NJOY does not allow a mode change there).
* Reals are written with `{:e}` (the shortest text that reads back as the
  same `f64`); strings in quotes, a quote two times. Lists: 5 values on a
  line.
* Tests: `src/api.rs` (reals read back the same; card text), and
  `tests/api_typed.rs`: each function against a one-module deck through
  the `rustjoy` command (same tape, and the function listing is part of
  the deck listing); the `pu241-unresr` example as function calls gives
  the NJOY2016 reference tapes 21 to 24; an error gives `NjoyError`.
* Checked: `cargo test --release` passes. No change to the existing code
  paths, so no corpus run.

### Step 6 (done)

* `src/api.rs`: `heatr(endf, pendf, &HeatrOpts, &Options)` returns
  `HeatrOutput { tape, plot, listing, terminal }`; `plot` is the `nplot`
  tape (unit 23, text) when `HeatrOpts::plot` is set. `HeatrOpts`: `mat`,
  `partial_kermas`, `q_values` (MT, Q), `ntemp`, `local`, `iprint`, `ed`,
  `plot`. A variable Q (Q >= 99e6, with a TAB1 card) is not supported
  (assert). `gaspr(endf, pendf, &Options)` returns `TapeOutput`. Both
  write the mode of the input PENDF tape.
* Internal: `run_all` gives the whole `Output`; `take` takes one tape.
* `tests/api_typed.rs`: heatr (the nis cards with a plot tape, and a user
  Q value with `ed`) and gaspr against their one-module decks; the nis deck
  (`nisdata/decks.py`, `njoy(mat)`) on Sn-119 (MAT 5046) as 11 function
  calls gives the same 12 tapes as the deck through the `rustjoy` command
  (tape35 is the final PENDF tape).
* Note: a deck card with fewer values than the module reads, and no `/`,
  takes values from the next card (heatr card 1 reads 4 values). The
  functions always end a card with `/`.
* Checked: `cargo test --release` passes.
* For step 7 (Python): the functions to wrap are `to_binary`, `to_text`,
  `select_materials`, `reconr`, `broadr`, `unresr`, `heatr` and `gaspr`
  in `src/api.rs`; the error is `deck::NjoyError`. The nis test in
  `tests/api_typed.rs` shows the call order.

### Step 7 (done)

* `python/`: a separate crate (`rustjoy-python`, PyO3 0.30, abi3 for
  Python 3.9 and later) with its own `Cargo.lock`; it uses the `rustjoy`
  crate as `njoy` (the library name `rustjoy` is the Python module).
  `pyproject.toml` (maturin), `rustjoy.pyi` (type stubs). Build:
  `cd python && maturin develop --release` (in a virtualenv).
* `Tape`: `from_file(path, mode=None)`, `from_bytes(data, mode=None)` (no
  mode: binary if the bytes start with a record between two equal length
  markers, else text), `to_bytes`, `to_file`, `mode` ("text" or
  "binary"), `materials()` (the MAT numbers, in order: text columns 67 to
  70, or the first word of a binary record; the tape label is skipped),
  `len`, `==` (same mode and records). A tape that a function returns
  also has `listing` and `terminal` (None for a tape that was read).
* Functions: `to_binary`, `to_text`, `select_materials(tapes, materials,
  kind=, label=, output=)`, `reconr`, `broadr`, `unresr`, `heatr`,
  `gaspr`. The options are keyword-only, with the field names of the Rust
  options structs; a mode is a string. Each function takes `threads=`
  (None: the number of CPUs). `heatr(..., plot=True)` returns the tuple
  (PENDF tape, plot tape). The checks that `src/api.rs` makes with
  `assert` are a `ValueError` in Python (before the run).
* `NjoyError` (an `Exception`): `module`, `message`, `exit_code`,
  `listing`, `terminal`, `tapes` (a dict of `Tape`).
* The module runs in `py.detach` (without the GIL). Four reconr+broadr
  calls in four Python threads took 0.8 s; one after the other, 3.0 s.
* `python/tests/test_rustjoy.py`: the nis deck on Sn-119 as Python calls
  gives the SHA-256 of all 12 tapes in `python/tests/nis_sn119.sha256`
  (from the `rustjoy` command; Linux x86-64 only); calls from 4 threads
  give the same tapes as one call alone; `Tape`, `select_materials`,
  `NjoyError` and the argument checks.
* CI: `.github/workflows/python.yml` (PyO3/maturin-action): a wheel for
  Linux x86-64 (manylinux) and macOS arm64; each wheel is installed and
  the tests run on it; the wheels are workflow artifacts.
* Checked: `cargo test --release` passes; pytest passes with
  `maturin develop` and with the built wheel. The CI workflow runs for the
  first time on the PR.
* For step 8: add each new function to `src/api.rs`, to
  `python/src/lib.rs` (keyword arguments, `ValueError` for the asserts),
  to `python/rustjoy.pyi` and to the tests (Rust and Python).

### Step 8a (done)

* `src/api.rs`: `thermr(thermal: Option<&Tape>, pendf, &ThermrOpts, ..)`
  (the thermal tape on unit 20, or unit 0 for a free gas; the PENDF tape
  on 21; out 22), `purr(endf, pendf, &PurrOpts, ..)`, `leapr(&LeaprOpts,
  ..)` (no input tape; out 20), `mixr(tapes, &MixrOpts, ..)` (one (MAT,
  weight) for each tape) and `resxsr(tapes, &ResxsrOpts, ..)` (materials:
  (name, MAT, tape index); the output is always binary, and its card has a
  positive unit). All return `TapeOutput`. Internal: `run_units` runs on
  given (unit, tape) pairs; `ints` writes a card of integers.
* `ThermrOpts`, `LeaprOpts` (with `LeaprTemp` and `LeaprSecondary`),
  `MixrOpts` and `ResxsrOpts` have no `new`: they have too many needed
  values. They implement `Default` (`..Default::default()`); for leapr and
  mixr the defaults are the NJOY defaults and a binary output tape.
  thermr `iform` and `natom` are `Option`: a null value leaves the module
  value (0), as in a deck; the NJOY manual says `natom` 1.
* `leapr` writes the cards in the order that leapr reads them: the
  spectrum cards only for the first temperature or a temperature >= 0, the
  S(kappa) cards only when `nsk > 0` or `ncold > 0`, `cfrac` only when
  `nsk > 0`, the secondary temperatures only when `b7 <= 0`. The comment
  list ends with a `/` card (a null value ends it in leapr).
* Python: `thermr(thermal, pendf, *, ...)` (thermal can be None), `purr`,
  `leapr(*, ..., temperatures=[dict], secondary=dict|None)` (a dict key
  that is not a field gives a `ValueError`), `mixr(tapes, *,
  materials, ...)`, `resxsr(tapes, *, materials, ...)`. Stubs:
  `LeaprTemp` and `LeaprSecondary` are `TypedDict`s.
* Tests: `tests/api_typed.rs`: the examples zrh-thermr, sn119-purr,
  parah-leapr (the lists are read from the deck), mixr-h2-b10 and
  sn119-resxsr as function calls give all the NJOY2016 reference tapes of
  each deck; leapr with a binary output gives the same tape after
  `to_text`; a free-gas thermr call gives the same tape as its deck.
  `python/tests/test_rustjoy.py`: the same examples (the reference checks
  on Linux x86-64 only) and the new `ValueError` checks.
* Checked: `cargo test --release` passes; pytest passes (13 tests) with
  `maturin develop`.
* For step 8b: dtfr, gaminr, groupr, powr. Their examples are
  `examples/photon-gaminr`, `examples/fe-groupr` (and the decks in the
  corpus for dtfr and powr). The same pattern: an options struct, cards in
  the order that the module reads them, a reference test in Rust and in
  Python.

### Step 8b (done)

* `src/api.rs`: `gaminr(endf, pendf, &GaminrOpts, ..)` (out 22; one or more
  materials, each with the same reaction list; `auto` (default true)
  adds the card `-1/`, all the standard reactions), `groupr(endf, pendf,
  &GrouprOpts, ..)` (one material; out 22; the reaction list (MF, MT or
  `None` for all the reactions of MF, name) is used for each temperature),
  `dtfr(gendf, pendf: Option, &DtfrOpts, ..) -> DtfrOutput` (out 22, always
  text; the plot tape on 23 when `plot` is set) and `powr(gendf, &PowrOpts,
  ..)` (out 21, always text). `GaminrOpts`, `GrouprOpts` (with
  `GrouprFlux`) and `DtfrOpts` implement `Default` (NJOY defaults; binary
  output tapes).
* Not supported (use `deck::run_module`): an input gout tape (gaminr
  `ngam1`, groupr `ngout1`, so also a negative groupr MAT), groupr `iwt`
  0 (the flux from a tape) and the flux tape `ninwt` (always 0), the groupr
  card 9a (`mfd` -1; use the `mfd` 10000000+ form).
* `powr`: `PowrLib::Fast(Vec<PowrFast>)` (lib 1) and
  `PowrLib::Thermal(Vec<PowrThermal>)` (lib 2) are typed. lib 3 is
  `PowrLib::Cpm(String)`, the deck cards after card 2: which cards follow
  depends on the card values and on the data on the GENDF tape.
* Python: `gaminr(endf, pendf, *, materials, ...)`, `groupr(endf, pendf, *,
  ..., reactions, flux=dict|None)`, `dtfr(gendf, pendf|None, *, ...,
  plot)` (a tuple with `plot=True`, as heatr) and `powr(gendf, *, lib,
  materials=[dict] (lib 1, 2) | cards=str (lib 3))`. Stubs: `GrouprFlux`,
  `PowrFast` and `PowrThermal` are `TypedDict`s.
* Tests: `tests/api_typed.rs`: photon-gaminr (reconr with two materials
  through `run_module`, then gaminr and dtfr) and fe-groupr as function
  calls give the NJOY2016 reference tapes; groupr with gamma groups, the
  flux calculator and `iwt` -4, and powr lib 1, 2 and 3 on H-2 GENDF
  tapes, give the same tapes as their decks. `python/tests`: the same
  examples (the Python photon test joins two one-material text PENDF tapes:
  the result is the NJOY2016 tape31), groupr with the flux calculator, the
  three powr libraries and the new `ValueError` checks.
* Found: moder (`select_materials`) does not stop when it must copy MAT 1
  (the MAT number of the tape label record) from a photon PENDF tape. The
  `rustjoy` command does the same with the deck. Not checked against
  NJOY2016 (no Fortran binary here); not changed.
* Checked: `cargo test --release` passes; pytest passes (17 tests) with
  `maturin develop`.
* Next: step 9 (optional): use the package in nis.
