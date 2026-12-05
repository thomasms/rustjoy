"""Tests of the rustjoy Python package.

* The nis deck (nisdata/decks.py, njoy(mat)) as function calls gives the
  stored checksums of the tapes from the rustjoy command (Linux x86-64
  only: the libm of other systems can change the last bit of some results).
* Calls from many Python threads at the same time give the same tapes.
* Tape, NjoyError and the argument checks.
"""

import hashlib
import platform
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pytest

import rustjoy

HERE = Path(__file__).parent
ENDF = HERE.parent.parent / "examples" / "endf"
SN119 = ENDF / "n-050_Sn_119-ENDF8.0.endf"
H2 = ENDF / "n-001_H_002-ENDF8.0.endf"

LINUX_X86_64 = platform.system() == "Linux" and platform.machine() in ("x86_64", "AMD64")


def sha256(tape):
    return hashlib.sha256(tape.to_bytes()).hexdigest()


def stored_checksums():
    sums = {}
    for line in (HERE / "nis_sn119.sha256").read_text().splitlines():
        if line and not line.startswith("#"):
            digest, name = line.split()
            sums[name] = digest
    return sums


def nis(endf, mat, temperature, threads=2):
    """The nis deck as function calls. Returns the tapes by deck file name."""
    t21 = rustjoy.to_binary(endf, threads=threads)
    t22 = rustjoy.reconr(t21, mat=mat, err=0.001, label=f"pendf for material {mat}", threads=threads)
    t36 = rustjoy.to_text(t22, threads=threads)
    t23 = rustjoy.broadr(t21, t22, mat=mat, temperatures=[temperature], errthn=0.001, threads=threads)
    t24 = rustjoy.unresr(t21, t23, mat=mat, temperatures=[temperature], sigma_zeros=[1e10], threads=threads)
    t32 = rustjoy.to_text(t24, threads=threads)
    t26, t30 = rustjoy.heatr(t21, t24, mat=mat, partial_kermas=[302, 303, 304, 318, 401, 403, 407],
                             local=True, iprint=2, plot=True, threads=threads)
    t27, t33 = rustjoy.heatr(t21, t26, mat=mat, partial_kermas=[442, 443, 444, 445, 446, 447],
                             local=True, iprint=2, plot=True, threads=threads)
    t29 = rustjoy.gaspr(t21, t27, threads=threads)
    t35 = rustjoy.to_text(t29, threads=threads)
    return {"tape21": t21, "tape22": t22, "tape23": t23, "tape24": t24, "tape26": t26, "tape27": t27,
            "tape29": t29, "tape30": t30, "tape32": t32, "tape33": t33, "tape35": t35, "tape36": t36}


@pytest.fixture(scope="module")
def sn119():
    return rustjoy.Tape.from_file(SN119)


@pytest.fixture(scope="module")
def nis_tapes(sn119):
    return nis(sn119, 5046, 293.6)


@pytest.mark.skipif(not LINUX_X86_64, reason="checksums from Linux x86-64")
def test_nis_deck_gives_the_stored_checksums(nis_tapes):
    sums = stored_checksums()
    assert sorted(nis_tapes) == sorted(sums)
    for name, tape in nis_tapes.items():
        assert sha256(tape) == sums[name], name


def test_nis_deck_tapes(nis_tapes):
    modes = {n: t.mode for n, t in nis_tapes.items()}
    text = {"tape30", "tape32", "tape33", "tape35", "tape36"}
    assert modes == {n: "text" if n in text else "binary" for n in nis_tapes}
    for name in ("tape21", "tape22", "tape29", "tape35"):
        assert nis_tapes[name].materials() == [5046], name
    assert "reconr" in nis_tapes["tape22"].listing
    assert "gaspr" in nis_tapes["tape29"].listing


def test_threads_give_the_same_tapes(sn119):
    """Four reconr+broadr runs in parallel (without the GIL), each with 1 or
    3 worker threads, give the same tapes as one run alone."""
    t21 = rustjoy.to_binary(sn119)

    def chain(threads):
        p = rustjoy.reconr(t21, mat=5046, err=0.001, threads=threads)
        return p, rustjoy.broadr(t21, p, mat=5046, temperatures=[293.6, 900.0], errthn=0.001, threads=threads)

    alone = chain(1)
    with ThreadPoolExecutor(4) as pool:
        results = list(pool.map(chain, [1, 3, 1, 3]))
    for r in results:
        assert r == alone


def test_tape_bytes_and_files(tmp_path):
    e = rustjoy.Tape.from_file(H2)
    assert e.mode == "text" and e.listing is None
    assert e.materials() == [128]
    assert e.to_bytes() == H2.read_bytes()
    b = rustjoy.to_binary(e, threads=1)
    assert b.mode == "binary" and len(b) > 0
    assert rustjoy.Tape.from_bytes(b.to_bytes()) == b
    assert rustjoy.Tape.from_bytes(b.to_bytes(), "binary") == b
    assert rustjoy.Tape.from_bytes(b.to_bytes(), "text") != b
    f = tmp_path / "tape21"
    b.to_file(f)
    assert rustjoy.Tape.from_file(f) == b
    assert rustjoy.to_text(b, threads=1).materials() == [128]
    with pytest.raises(ValueError):
        rustjoy.Tape.from_bytes(b"", "ascii")


def test_select_materials(sn119):
    h2 = rustjoy.Tape.from_file(H2)
    t = rustjoy.select_materials([h2, rustjoy.to_binary(sn119)], [(0, 128), (1, 5046)],
                                 label="h2 and sn-119 'test'", output="text")
    assert t.mode == "text"
    assert t.materials() == [128, 5046]
    with pytest.raises(ValueError):
        rustjoy.select_materials([h2], [(1, 128)])
    with pytest.raises(ValueError):
        rustjoy.select_materials([h2], [(0, 128)], kind="pendf")


def test_njoy_error():
    e = rustjoy.Tape.from_file(H2)
    with pytest.raises(rustjoy.NjoyError) as info:
        rustjoy.reconr(e, mat=9999, err=0.001)
    err = info.value
    assert (err.module, err.exit_code) == ("reconr", 77)
    assert "not on tape" in err.message
    assert isinstance(err.listing, str) and isinstance(err.terminal, str)
    assert all(isinstance(t, rustjoy.Tape) for t in err.tapes.values())


def test_arguments():
    e = rustjoy.Tape.from_file(H2)
    with pytest.raises(TypeError):
        rustjoy.reconr(e, 128, 0.001)  # keyword arguments only
    with pytest.raises(ValueError):
        rustjoy.reconr(e, mat=128, err=0.001, output="ascii")
    with pytest.raises(ValueError):
        rustjoy.to_binary(e, threads=0)
    with pytest.raises(ValueError):
        rustjoy.heatr(e, e, mat=128, q_values=[(102, 1e8)])
