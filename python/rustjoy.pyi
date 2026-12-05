"""NJOY2016 modules (a Rust port) as functions: tapes in, tapes out.

Each function returns new tapes and never changes its input tapes. A module
runs without the GIL, so threads can run modules at the same time. The
output is byte for byte the same as the rustjoy command (and NJOY2016).
An option that is None takes the NJOY default.
"""

from os import PathLike
from typing import Literal, Optional, Sequence, Tuple, Union, overload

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
