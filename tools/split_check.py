#!/usr/bin/env python3
"""Check that each module call of rustjoy depends only on its tapes and cards.

For each corpus case (see build_corpus.py), the deck is pre.input followed
by run.input. The modules of this deck run with rustjoy in two ways:

  whole   all modules in one process (as now: module state lives for the
          whole deck, like the Fortran SAVE variables);
  split   each module in its own new process (fresh state for each call).

Then every file that the runs write (tapes, plot files) is compared byte for
byte, and the exit status of the last module that ran. The listing `output`
is not compared: it has the banner, dates and times. If the two ways give the
same files for every case, a module call can start from fresh state with no
change to the results (the first step of docs/API_PLAN.md).

Modules that rustjoy does not have (acer, errorr, ...) cannot run in rustjoy.
If the deck has one, the modules up to and including the last such module
run first with the program given by --setup (the Fortran njoy), and the two
ways start from the tapes that it made. Cases with fewer than two rustjoy
modules after that are skipped: they test nothing here.

Usage: split_check.py RUSTJOY CORPUS_DIR WORK_DIR [--setup NJOY] [--jobs N] [--keep] [case ...]

WORK_DIR must not exist. The results are in WORK_DIR/results.json, and the
last line printed is the summary. When a case gives the same files both ways,
its copies (WORK_DIR/CASE) are deleted to save disk space, unless --keep is
given. Cases that differ keep their files. Nothing else is deleted.
"""
import argparse
import json
import multiprocessing
import os
import re
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare import mask_tape, mask_text  # noqa: E402

PORTED = {"moder", "reconr", "broadr", "heatr", "thermr", "unresr", "gaspr", "purr", "leapr",
          "mixr", "resxsr", "dtfr", "gaminr", "groupr", "powr"}
OTHER = {"errorr", "covr", "ccccr", "matxsr", "acer", "wimsr", "plotr", "viewr"}
TIMEOUT = 3600


def module_of(line):
    t = line.strip()
    if not t:
        return None
    tok = re.split(r"[\s/,]", t, maxsplit=1)[0].lower()
    if tok.startswith("--"):
        return "--"
    if tok in PORTED or tok in OTHER or tok == "stop":
        return tok
    return None


def blocks(text):
    """Split a deck into (module, lines) blocks, up to the first 'stop'."""
    out = []
    for line in text.splitlines(keepends=True):
        m = module_of(line)
        if m == "stop":
            break
        if m is not None:
            out.append([m, [line]])
        elif out:
            out[-1][1].append(line)
        # lines before the first module are not part of any block
    return [(m, "".join(lines)) for m, lines in out]


def run(prog, cwd, deck):
    env = dict(os.environ, NJOY_THREADS="1")
    try:
        r = subprocess.run([prog], input=deck.encode("latin1"), cwd=cwd, env=env,
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=TIMEOUT)
        return r.returncode
    except subprocess.TimeoutExpired:
        return "timeout"


def masked(path):
    return mask_text(mask_tape(open(path, "rb").read()))


def check_case(args):
    rust, setup, case_dir, work, keep = args
    name = os.path.basename(case_dir)
    base = os.path.join(work, name)
    os.makedirs(base)
    bl = []
    for f in ("pre.input", "run.input"):  # each ends with its own 'stop'
        bl += blocks(open(os.path.join(case_dir, f), encoding="latin1").read())
    bl = [b for b in bl if b[0] != "--"]
    last_other = max((i for i, b in enumerate(bl) if b[0] in OTHER), default=-1)
    first, rest = bl[:last_other + 1], bl[last_other + 1:]
    res = {"case": name, "modules": [m for m, _ in rest]}
    res.update(compare_case(rust, setup, case_dir, base, first, rest))
    if res["status"] in ("identical", "skipped") and not keep:
        shutil.rmtree(base)  # only the copies that this case made
    return res


def compare_case(rust, setup, case_dir, base, first, rest):
    res = {}
    if len(rest) < 2:
        res["status"] = "skipped"
        res["why"] = "fewer than two rustjoy modules"
        return res

    start = os.path.join(base, "start")
    shutil.copytree(os.path.join(case_dir, "tapes"), start, symlinks=False)
    if first:
        if not setup:
            res["status"] = "skipped"
            res["why"] = "needs --setup for " + ", ".join(sorted({m for m, _ in first if m in OTHER}))
            return res
        rc = run(setup, start, "".join(t for _, t in first) + "stop\n")
        if rc != 0:
            res["status"] = "setup-failed"
            return res
        for f in ("output",):
            if os.path.exists(os.path.join(start, f)):
                os.rename(os.path.join(start, f), os.path.join(start, "setup_output"))

    whole = os.path.join(base, "whole")
    split = os.path.join(base, "split")
    shutil.copytree(start, whole)
    shutil.copytree(start, split)
    rc_whole = run(rust, whole, "".join(t for _, t in rest) + "stop\n")
    rc_split = 0
    for i, (_, t) in enumerate(rest):
        rc_split = run(rust, split, t + "stop\n")
        if rc_split != 0:
            break
    res["rc"] = [rc_whole, rc_split]

    diffs = []
    if rc_whole != rc_split:
        diffs.append("exit status %s / %s" % (rc_whole, rc_split))
    fw = {f for f in os.listdir(whole) if f != "output"}
    fs = {f for f in os.listdir(split) if f != "output"}
    for f in sorted(fw ^ fs):
        diffs.append("%s only in %s" % (f, "whole" if f in fw else "split"))
    for f in sorted(fw & fs):
        if masked(os.path.join(whole, f)) != masked(os.path.join(split, f)):
            diffs.append(f + " differs")
    res["status"] = "differs" if diffs else "identical"
    if diffs:
        res["diffs"] = diffs
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("rust")
    ap.add_argument("corpus")
    ap.add_argument("work")
    ap.add_argument("cases", nargs="*")
    ap.add_argument("--setup")
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    ap.add_argument("--keep", action="store_true", help="keep the copies of identical cases")
    a = ap.parse_args()
    if os.path.exists(a.work):
        sys.exit("%s exists: give a new work directory (nothing is deleted)" % a.work)
    os.makedirs(a.work)
    rust = os.path.abspath(a.rust)
    setup = os.path.abspath(a.setup) if a.setup else None
    corpus = os.path.abspath(a.corpus)
    names = a.cases or sorted(d for d in os.listdir(corpus)
                              if os.path.exists(os.path.join(corpus, d, "run.input")))
    jobs = [(rust, setup, os.path.join(corpus, n), os.path.abspath(a.work), a.keep) for n in names]
    results = []
    with multiprocessing.Pool(a.jobs) as pool:
        for r in pool.imap_unordered(check_case, jobs):
            results.append(r)
            if r["status"] not in ("identical", "skipped"):
                print("%-24s %s %s" % (r["case"], r["status"], "; ".join(r.get("diffs", []))), flush=True)
    results.sort(key=lambda r: r["case"])
    json.dump(results, open(os.path.join(a.work, "results.json"), "w"), indent=1)
    count = {}
    for r in results:
        count[r["status"]] = count.get(r["status"], 0) + 1
    print("%d cases: " % len(results) + ", ".join("%d %s" % (n, s) for s, n in sorted(count.items())))
    sys.exit(1 if count.get("differs") or count.get("setup-failed") else 0)


if __name__ == "__main__":
    main()
