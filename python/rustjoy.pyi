"""NJOY2016 modules (a Rust port) as functions: tapes in, tapes out.

Each function returns new tapes and never changes its input tapes. A module
runs without the GIL, so threads can run modules at the same time. The
output is byte for byte the same as the rustjoy command (and NJOY2016).
An option that is None takes the NJOY default.
"""

from os import PathLike
from typing import Literal, Optional, Sequence, Tuple, TypedDict, Union, overload

Mode = Literal["text", "binary"]
_Path = Union[str, PathLike]

__version__: str

class NjoyError(Exception):
    module: str
    message: str
    exit_code: int
    """77: NJOY error; 2: Fortran run-time error."""
    listing: str
    terminal: str
    tapes: dict[str, Tape]
    """The tapes that the module wrote before the error, by file name."""

class Tape:
    @staticmethod
    def from_file(path: _Path, mode: Optional[Mode] = None) -> Tape: ...
    @staticmethod
    def from_bytes(data: bytes, mode: Optional[Mode] = None) -> Tape: ...
    def to_bytes(self) -> bytes: ...
    def to_file(self, path: _Path) -> None: ...
    @property
    def mode(self) -> Mode: ...
    @property
    def listing(self) -> Optional[str]:
        """The listing of the module run that made this tape."""
    @property
    def terminal(self) -> Optional[str]:
        """The terminal output of the module run that made this tape."""
    def materials(self) -> list[int]: ...
    def __len__(self) -> int: ...

def to_binary(tape: Tape, *, threads: Optional[int] = None) -> Tape: ...
def to_text(tape: Tape, *, threads: Optional[int] = None) -> Tape: ...
def select_materials(
    tapes: Sequence[Tape],
    materials: Sequence[Tuple[int, int]],
    *,
    kind: Literal["endf", "gendf", "covariance"] = "endf",
    label: str = "",
    output: Mode = "binary",
    threads: Optional[int] = None,
) -> Tape: ...
def reconr(
    endf: Tape,
    *,
    mat: int,
    err: float,
    label: str = "",
    tempr: Optional[float] = None,
    errmax: Optional[float] = None,
    errint: Optional[float] = None,
    cards: Sequence[str] = (),
    grid: Sequence[float] = (),
    output: Mode = "binary",
    threads: Optional[int] = None,
) -> Tape: ...
def broadr(
    endf: Tape,
    pendf: Tape,
    *,
    mat: int,
    temperatures: Sequence[float],
    errthn: float,
    restart: bool = False,
    bootstrap: bool = False,
    temp1: Optional[float] = None,
    thnmax: Optional[float] = None,
    errmax: Optional[float] = None,
    errint: Optional[float] = None,
    threads: Optional[int] = None,
) -> Tape: ...
def unresr(
    endf: Tape,
    pendf: Tape,
    *,
    mat: int,
    temperatures: Sequence[float],
    sigma_zeros: Sequence[float],
    print: bool = False,
    threads: Optional[int] = None,
) -> Tape: ...
@overload
def heatr(
    endf: Tape,
    pendf: Tape,
    *,
    mat: int,
    partial_kermas: Sequence[int] = (),
    q_values: Sequence[Tuple[int, float]] = (),
    ntemp: int = 0,
    local: bool = False,
    iprint: int = 0,
    ed: Optional[float] = None,
    plot: Literal[False] = False,
    threads: Optional[int] = None,
) -> Tape: ...
@overload
def heatr(
    endf: Tape,
    pendf: Tape,
    *,
    mat: int,
    partial_kermas: Sequence[int] = (),
    q_values: Sequence[Tuple[int, float]] = (),
    ntemp: int = 0,
    local: bool = False,
    iprint: int = 0,
    ed: Optional[float] = None,
    plot: Literal[True],
    threads: Optional[int] = None,
) -> Tuple[Tape, Tape]: ...
def gaspr(endf: Tape, pendf: Tape, *, threads: Optional[int] = None) -> Tape: ...
def thermr(
    thermal: Optional[Tape],
    pendf: Tape,
    *,
    mat: int,
    temperatures: Sequence[float],
    nbin: int,
    iinc: int,
    mtref: int,
    tol: float,
    emax: float,
    mat_thermal: int = 0,
    icoh: int = 0,
    iform: Optional[int] = None,
    natom: Optional[int] = None,
    iprint: int = 0,
    threads: Optional[int] = None,
) -> Tape:
    """thermal: the thermal scattering tape (MF7), or None for a free gas."""

def purr(
    endf: Tape,
    pendf: Tape,
    *,
    mat: int,
    temperatures: Sequence[float],
    sigma_zeros: Sequence[float],
    nbin: int,
    nladr: int,
    iprint: int = 1,
    nunx: int = 0,
    threads: Optional[int] = None,
) -> Tape: ...

class _LeaprTempRequired(TypedDict):
    temperature: float
    """A negative value (not for the first temperature) uses the data of the
    temperature before it."""

class LeaprTemp(_LeaprTempRequired, total=False):
    """The data for one leapr temperature (0 or empty if not given)."""
    delta: float
    rho: Sequence[float]
    twt: float
    c: float
    tbeta: float
    oscillators: Sequence[Tuple[float, float]]
    """(energy in eV, weight)"""
    dka: float
    ska: Sequence[float]
    cfrac: float

class LeaprSecondary(TypedDict, total=False):
    b7: float
    aws: float
    sps: float
    mss: int
    temperatures: Sequence[LeaprTemp]
    """When b7 is 0: one for each temperature of the principal scatterer."""

def leapr(
    *,
    mat: int,
    za: float,
    awr: float,
    spr: float,
    npr: int,
    alpha: Sequence[float],
    beta: Sequence[float],
    temperatures: Sequence[LeaprTemp],
    title: str = "",
    iprint: int = 1,
    nphon: int = 100,
    isabt: int = 0,
    ilog: int = 0,
    smin: float = 1e-75,
    iel: int = 0,
    ncold: int = 0,
    nsk: int = 0,
    secondary: Optional[LeaprSecondary] = None,
    lat: int = 0,
    comments: Sequence[str] = (),
    output: Mode = "binary",
    threads: Optional[int] = None,
) -> Tape:
    """Returns the ENDF File 7 tape. LEAPR reads no tape."""

def mixr(
    tapes: Sequence[Tape],
    *,
    materials: Sequence[Tuple[int, float]],
    mts: Sequence[int],
    temperature: float,
    mat: int,
    za: float,
    awr: float,
    description: str = "",
    output: Mode = "binary",
    threads: Optional[int] = None,
) -> Tape:
    """materials: one (MAT, weight) for each tape, in order."""

def resxsr(
    tapes: Sequence[Tape],
    *,
    materials: Sequence[Tuple[str, int, int]],
    maxt: int,
    efirst: float,
    elast: float,
    eps: float,
    user: str = "",
    version: int = 0,
    text: Sequence[str] = (),
    threads: Optional[int] = None,
) -> Tape:
    """materials: (name, MAT, index in tapes). Returns a binary RESXS file."""
