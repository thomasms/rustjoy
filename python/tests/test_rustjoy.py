"""Tests of the rustjoy Python package.

* The nis deck (nisdata/decks.py, njoy(mat)) as function calls gives the
  stored checksums of the tapes from the rustjoy command (Linux x86-64
  only: the libm of other systems can change the last bit of some results).
* Calls from many Python threads at the same time give the same tapes.
* Tape, NjoyError and the argument checks.
* The examples of thermr, purr, leapr, mixr, resxsr, gaminr, dtfr and
  groupr as function calls give the NJOY2016 reference tapes of each deck
  (examples/*/reference.txt; Linux x86-64 only).
* powr (fast, thermal and CPM libraries) runs on an H-2 GENDF tape.
"""

import hashlib
import platform
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pytest

import rustjoy

HERE = Path(__file__).parent
EXAMPLES = HERE.parent.parent / "examples"
ENDF = EXAMPLES / "endf"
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


def reference(name):
    """The SHA-256 of each tape in examples/NAME/reference.txt (of the masked
    bytes: the mask changes only binary tapes)."""
    sums = {}
    for line in (EXAMPLES / name / "reference.txt").read_text().splitlines():
        parts = line.split()
        if len(parts) == 3:
            sums[parts[2]] = parts[0]
    return sums


def check_reference(name, tapes):
    sums = reference(name)
    for file, tape in tapes.items():
        assert sha256(tape) == sums[file], f"{name}: {file}"


def example(name, file="tape20"):
    return rustjoy.Tape.from_file(EXAMPLES / name / file)


reference_only = pytest.mark.skipif(not LINUX_X86_64, reason="reference tapes from Linux x86-64")


@reference_only
def test_zrh_thermr():
    t21 = rustjoy.to_binary(example("zrh-thermr"))
    t31 = rustjoy.to_binary(example("zrh-thermr", "tape30"))
    t22 = rustjoy.reconr(t21, mat=4025, err=0.001, label="reconr/pendf tape for 4025")
    t23 = rustjoy.broadr(t21, t22, mat=4025, temperatures=[296], errthn=0.001)
    t24 = rustjoy.thermr(t31, t23, mat_thermal=58, mat=4025, nbin=20, temperatures=[296], iinc=2, icoh=0,
                         iform=0, natom=1, mtref=227, iprint=2, tol=0.001, emax=1.00022)
    assert t24.mode == "binary"
    check_reference("zrh-thermr", {"tape34": rustjoy.to_text(t24)})


def test_thermr_free_gas():
    e = rustjoy.Tape.from_file(H2)
    p = rustjoy.reconr(e, mat=128, err=0.001)
    p = rustjoy.broadr(e, p, mat=128, temperatures=[296], errthn=0.001)
    t = rustjoy.thermr(None, p, mat=128, nbin=8, temperatures=[296], iinc=1, mtref=221, tol=0.001, emax=4)
    assert t.mode == "binary" and t.materials() == [128]
    assert "thermr" in t.listing


@reference_only
def test_sn119_purr():
    t21 = rustjoy.to_binary(example("sn119-purr"))
    t22 = rustjoy.reconr(t21, mat=5046, err=0.001, label="reconr/pendf tape for 5046")
    t23 = rustjoy.broadr(t21, t22, mat=5046, temperatures=[293.6], errthn=0.001)
    t24 = rustjoy.purr(t21, t23, mat=5046, temperatures=[293.6], sigma_zeros=[1e10], nbin=20, nladr=4)
    check_reference("sn119-purr", {"tape34": rustjoy.to_text(t24)})


def parah_leapr():
    """The leapr arguments of examples/parah-leapr (the lists and comments
    are read from the deck)."""
    lines = (EXAMPLES / "parah-leapr" / "input").read_text().splitlines()
    start = [l.strip() for l in lines].index("59 105/") + 1
    first = next(i for i, l in enumerate(lines) if l.lstrip().startswith("' para-h"))
    tokens = iter(" ".join(lines[start:first]).replace("/", " / ").split())

    def values(n):
        v = [float(next(tokens)) for _ in range(n)]
        assert next(tokens) == "/"
        return v

    alpha, beta = values(59), values(105)
    assert values(1) == [20] and values(2) == [0.00025, 48]
    rho = values(48)
    assert values(3) == [0.025, 40, 0.475] and values(1) == [0] and values(2) == [301, 0.05]
    ska = values(301)
    comments = []
    for l in lines[first:]:
        if l.strip() == "/":
            break
        comments.append(l.strip()[1:-2])
    assert len(comments) == 17
    temp = {"temperature": 20, "delta": 0.00025, "rho": rho, "twt": 0.025, "c": 40, "tbeta": 0.475,
            "dka": 0.05, "ska": ska}
    return dict(title="para hydrogen at 20k", iprint=2, mat=2, za=1001, smin=2e-38, awr=0.99917, spr=20.478,
                npr=2, ncold=2, alpha=alpha, beta=beta, temperatures=[temp], comments=comments)


def test_parah_leapr():
    args = parah_leapr()
    t = rustjoy.leapr(**args, output="text")
    assert t.mode == "text" and t.materials() == [2]
    b = rustjoy.leapr(**args)
    assert b.mode == "binary" and rustjoy.to_text(b) == t
    if LINUX_X86_64:
        check_reference("parah-leapr", {"tape20": t})
    with pytest.raises(ValueError):
        rustjoy.leapr(**dict(args, temperatures=[dict(args["temperatures"][0], tbeat=0.475)]))
    with pytest.raises(ValueError):
        rustjoy.leapr(**dict(args, secondary={"b7": 0, "aws": 16, "sps": 3.8, "mss": 1}))


def test_mixr():
    t21 = rustjoy.reconr(example("mixr-h2-b10"), mat=128, err=0.001, label="pendf tape for h-2", output="text")
    t31 = rustjoy.reconr(example("mixr-h2-b10", "tape30"), mat=525, err=0.001, label="pendf tape for b-10",
                         output="text")
    args = dict(materials=[(128, 0.99), (525, 0.01)], mts=[1, 2, 102], temperature=0, mat=9999, za=0, awr=1,
                description="99% h-2 and 1% b-10 (atom fractions)")
    t40 = rustjoy.mixr([t21, t31], output="text", **args)
    assert t40.materials() == [9999]
    if LINUX_X86_64:
        check_reference("mixr-h2-b10", {"tape21": t21, "tape31": t31, "tape40": t40})
    with pytest.raises(ValueError):
        rustjoy.mixr([t21], **args)


def test_resxsr():
    e = example("sn119-resxsr")
    t21 = rustjoy.reconr(e, mat=5046, err=0.001, label="pendf tape for sn-119", output="text")
    t22 = rustjoy.broadr(e, t21, mat=5046, temperatures=[293.6, 600], errthn=0.001, temp1=0)
    args = dict(materials=[("sn119", 5046, 0)], maxt=2, efirst=1, elast=1000, eps=0.001, user="rustjoy example",
                version=1, text=["sn-119 from endf/b-viii.0"])
    t30 = rustjoy.resxsr([t22], **args)
    assert t30.mode == "binary"
    if LINUX_X86_64:
        check_reference("sn119-resxsr", {"tape21": t21, "tape22": t22, "tape30": t30})
    with pytest.raises(ValueError):
        rustjoy.resxsr([], **args)


def test_photon_gaminr_dtfr():
    t30 = example("photon-gaminr", "tape30")
    label = "pendf tape for photon interaction cross sections from dlc7e"
    h = rustjoy.reconr(t30, mat=1, err=0.001, label=label, cards=["1-hydrogen"], output="text")
    u = rustjoy.reconr(t30, mat=92, err=0.001, label=label, cards=["92-uranium"], output="text")
    # The deck reconr writes both materials to one tape: join the two text
    # tapes (the tape label of u and the tape end of h are left out).
    hl = h.to_bytes().splitlines(keepends=True)
    ul = u.to_bytes().splitlines(keepends=True)
    t31 = rustjoy.Tape.from_bytes(b"".join(hl[:-1] + ul[1:]), "text")
    t33 = rustjoy.gaminr(example("photon-gaminr", "tape32"), t31, materials=[1, 92], igg=3, iwt=3, lord=4,
                         title="12 group photon interaction library", output="text")
    assert t33.materials() == [1, 92]
    args = dict(materials=[("h", 1, 1, 0.0), ("u", 92, 1, 0.0)], iprint=1, ifilm=1, nlmax=5, ng=12, iptotl=4,
                ipingp=5, itabl=16, edit_names=["pheat"], edits=[(1, 621, 1)])
    t34, t36 = rustjoy.dtfr(t33, t31, plot=True, **args)
    assert t34.mode == "text" and t36.mode == "text"
    assert rustjoy.dtfr(t33, t31, **args) == t34
    if LINUX_X86_64:
        check_reference("photon-gaminr", {"tape31": t31, "tape33": t33, "tape34": t34, "tape36": t36})
    with pytest.raises(ValueError):
        rustjoy.gaminr(t30, t31, materials=[], igg=3, iwt=3, lord=4)
    with pytest.raises(ValueError):
        rustjoy.dtfr(t33, None, materials=[("x", 0, 1, 0.0)])


def fe_groups():
    """The 141 group bounds of examples/fe-groupr/input."""
    lines = (EXAMPLES / "fe-groupr" / "input").read_text().splitlines()
    i = [l.strip() for l in lines].index("140 /")
    v = []
    for l in lines[i + 1:]:
        v += [float(x) for x in l.replace("/", " ").split()]
        if l.rstrip().endswith("/"):
            break
    assert len(v) == 141
    return v


def test_fe_groupr():
    t21 = rustjoy.to_binary(example("fe-groupr"))
    t22 = rustjoy.reconr(t21, mat=2600, err=0.1, label="PENDF for data from IRDF2")
    t23 = rustjoy.broadr(t21, t22, mat=2600, temperatures=[300], errthn=0.001, temp1=293.6, thnmax=6e7,
                         errmax=0.003)
    args = dict(mat=2600, ign=1, igg=0, iwt=2, lord=0, temperatures=[300], sigma_zeros=[1e10],
                title="Fe Reactions", neutron_groups=fe_groups(), output="text")
    t31 = rustjoy.groupr(t21, t23, reactions=[(10, None, "")], **args)
    rx = [(40240510, 5, "(n,x) 24051 production"), (40250540, 5, "(n,x) 25054 production"),
          (40250560, 5, "(n,x) 25056 production"), (40260530, 5, "(n,x) 26053 production")]
    t32 = rustjoy.groupr(t21, t23, reactions=rx, **args)
    assert t31.mode == "text" and t31.materials() == [2600]
    if LINUX_X86_64:
        check_reference("fe-groupr", {"tape21": t21, "tape22": t22, "tape23": t23, "tape31": t31, "tape32": t32})
    with pytest.raises(ValueError):
        rustjoy.groupr(t21, t23, reactions=rx, **{**args, "iwt": -2})
    with pytest.raises(ValueError):
        rustjoy.groupr(t21, t23, reactions=rx, flux={"fehi": 1e4, "x": 1}, **{**args, "iwt": -2})


@pytest.fixture(scope="module")
def h2_pendf():
    e = rustjoy.to_binary(rustjoy.Tape.from_file(H2))
    p = rustjoy.reconr(e, mat=128, err=0.005)
    return e, rustjoy.broadr(e, p, mat=128, temperatures=[300], errthn=0.005)


def h2_gendf(h2_pendf, ign):
    e, p = h2_pendf
    return rustjoy.groupr(e, p, mat=128, ign=ign, igg=0, iwt=3, lord=1, iprint=0, title="gendf",
                          temperatures=[300], sigma_zeros=[1e10], reactions=[(3, None, ""), (6, None, "")])


def test_groupr_flux_calculator(h2_pendf):
    e, p = h2_pendf
    g = rustjoy.groupr(e, p, mat=128, ign=3, igg=1, iwt=-4, lord=1, iprint=0, title="h-2 flux",
                       temperatures=[300], sigma_zeros=[1e10, 10], gamma_groups=[1e4, 1e6, 2e7],
                       weight=[0.1, 0.025, 8.2e5, 1.4e6], flux={"fehi": 1e4, "sigpot": 3.4, "nflmax": 2000},
                       reactions=[(3, None, ""), (6, 2, "elastic"), (16, 102, "gamma")])
    assert g.mode == "binary" and g.materials() == [128]


def test_powr(h2_pendf):
    f = rustjoy.powr(h2_gendf(h2_pendf, 6), lib=1, iprint=1,
                     materials=[{"mat": 128, "name": "h2", "fission_spectrum": "none"}])
    assert f.mode == "text" and len(f.to_bytes()) > 1000
    g8 = h2_gendf(h2_pendf, 8)
    t = rustjoy.powr(g8, lib=2, iprint=1, materials=[
        {"mat": 128, "name": "h2", "itrc": 1, "mti": 2, "values": [.1, .2, .3, .4, .5, .6, .7, 0]},
        {"mat": 128, "name": "h2 again", "mti": 2}])
    assert t.mode == "text" and len(t.to_bytes()) > 1000
    cards = ("1 20260101 1 0 1 1 0/\n128/\n1 0 0 1.e10 1 3.4/\n2 1/\n92235/\n54135 2.1e-5 .065/\n"
             "53135 2.9e-5 .063/\n.1 .2 .3 .4 .5 .6 .7 .8 .9 1. 1.1 1.2 1.3/\n")
    c = rustjoy.powr(h2_gendf(h2_pendf, 9), lib=3, iprint=1, iclaps=1, cards=cards)
    assert c.to_bytes().endswith(b"end \n")
    for bad in (dict(lib=4, materials=[]), dict(lib=3, materials=[]), dict(lib=2, cards=""),
                dict(lib=2, materials=[{"mat": 128, "x": 1}]), dict(lib=1, materials=[{"name": "no mat"}]),
                dict(lib=2, materials=[{"mat": 128, "values": [0] * 9}])):
        with pytest.raises(ValueError):
            rustjoy.powr(g8, **bad)
