# Plan: a library API for rustjoy (tapes in, module, tapes out)

Status: step 1 done.

## Goal

Call each NJOY module (and RECENT and SIGMA1) as a function, from Rust and
from Python, with no files:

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

* Global state in `src/` (not `src/prepro`): `IO_PTR` in `fio.rs` (a
  process-wide pointer to the I/O system), heatr `BACHA_S` (a cache for
  each thread), the `NJOY_THREADS` value (`util.rs`), the `fmath.rs`
  function pointer and the `OnceLock` constant tables (`util.rs`,
  `mathm.rs`).
* Module structs (`Reconr`, `Heatr`, ...) are made once in `main.rs` and live
  for the whole deck. This is the Fortran SAVE behaviour.
* Process exits: `Ctx::error` (`util.rs`, about 377 calls), `fatal_runtime`
  (`fio.rs`) and one in `groupr/weight.rs`.
* PREPRO: a global `ENDF` pointer (`prepro/mod.rs`) and process exits in
  `prepro/endfio.rs` and `prepro/sigma1.rs`.
* Already checked: every example deck and the nis deck (Fe-56, Am-241,
  Li-7, Ta-181, O-16) give the same tapes when each module runs in its own
  new process. Step 1 checked the full corpus: some decks differ, because
  NJOY2016 itself carries state from one module call to the next (see
  "Notes").
* `fio.rs` already holds every unit in memory as records. Files are read
  when a unit is opened and written when it is closed.

## How to run the steps (Pro subscription)

Each step is one session. It is small enough to finish within one usage
period, and it ends with all tests passing and a local commit.

* Start each step in a **new session**. A long session costs more, because
  each tool call reads the whole conversation again.
* Start the session with: "Do step N of docs/API_PLAN.md". The session
  reads this file and the files that the step names, and no more.
* At the end of the step, the session ticks the step below, writes the notes
  that the next step needs under "Notes", and commits. It pushes only when
  you say "push to main".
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

### [ ] 2. `Tape` type and file-free I/O (medium; exact work)

* `src/tape.rs`: `Tape { mode: Text | Binary, records }`, with
  `from_file`, `from_bytes`, `to_bytes`, `to_file`. The bytes on disk are
  the same as now (gfortran record markers for binary tapes).
* `fio::Io` gets its tapes from a map (unit -> `Tape`) and returns the tapes
  that were written. It no longer reads or writes files itself.
* Remove `IO_PTR` and `flush_all_global`.
* `main.rs` loads `tapeNN` files on first use and writes them at the end,
  as now.
* Done when: `cargo test --release` passes (examples, PREPRO cases,
  number checks).

### [ ] 3. Fresh state for each call (medium; exact work)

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

### [ ] 4. Errors become `Result` (medium; exact work)

* `Ctx::error`, `fatal_runtime` and the `groupr` exit start a typed unwind.
  `run_module` catches it and returns
  `Err(NjoyError { module, message, listing, exit_code })`.
* The `rustjoy` command prints the same messages and exits with the same
  code as now (77 or 2).
* Done when: all tests pass, and the corpus decks that end in an error give
  the same listing and exit code (`tools/compare.py` on a sample).

### [ ] 5. Typed functions: moder, reconr, broadr, unresr (medium; mechanical)

* One options struct for each module (for example
  `ReconrOpts { mat, err, tempr, errmax, errint, cards: Vec<String>, .. }`),
  with the NJOY defaults. The function writes the cards from the options and
  calls `run_module`, so the input is read in the same way as now.
* moder becomes `to_binary`, `to_text` and `select_materials`.
* Done when: for each function, a test gives the same tapes as the matching
  deck through the `rustjoy` command.

### [ ] 6. Typed functions: heatr, gaspr; the nis deck in Rust (small; mechanical)

* Add `heatr` and `gaspr`.
* A test runs the whole nis deck as function calls and compares the
  final PENDF tape with the deck run.

### [ ] 7. Python bindings (medium; mechanical)

* `python/` with PyO3 and maturin: package `rustjoy`, class `Tape`
  (`from_file`, `from_bytes`, `to_file`, `mode`, `materials()`), the module
  functions from steps 5 and 6 with keyword arguments, and the exception
  `NjoyError`.
* Release the GIL while a module runs, so Python threads run in parallel.
* pytest: the nis deck in Python gives the stored checksums.
* CI: build wheels for Linux x86-64 and macOS arm64 (maturin action).

### [ ] 8. RECENT and SIGMA1 (medium; exact work)

* Remove the global `ENDF` pointer and the process exits in `src/prepro`.
* `recent(tape, RecentOpts)` and `sigma1(tape, Sigma1Opts)`, with the
  options of the nis cards. The `recent` and `sigma1` commands keep reading
  `RECENT.INP` and `SIGMA1.INP`.
* Add them to the Python package.
* Done when: `tests/prepro.rs` passes, and API output = command output.

### [ ] 9. Typed functions for the other modules (2 sessions; mechanical)

* 9a: thermr, purr, leapr, mixr, resxsr.
* 9b: dtfr, gaminr, groupr, powr.
* Each one also in Python, with a test against the command.

### [ ] 10. Use it in nis (optional; small)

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
