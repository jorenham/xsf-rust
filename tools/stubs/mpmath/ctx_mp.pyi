from collections.abc import Callable
from types import TracebackType
from typing import Final, Literal, Protocol, overload, type_check_only

from . import _ToReal, matrix, mpc, mpf
from .ctx_mp_python import _constant, _Rounding

@type_check_only
class _Sqrt(Protocol):
    @overload
    def __call__(self, x: _ToReal) -> mpf | mpc: ...
    @overload
    def __call__(self, x: mpc) -> mpc: ...

@type_check_only
class _Fabs(Protocol):
    def __call__(self, x: _ToReal, /) -> mpf: ...

class PrecisionManager:
    def __init__(
        self,
        ctx: MPContext,
        precfun: Callable[[int], float] | None,
        dpsfun: Callable[[int], float] | None,
        normalize_output: bool = False,
    ) -> None: ...
    def __call__[**P, R](self, f: Callable[P, R]) -> Callable[P, R]: ...
    def __enter__(self) -> None: ...
    def __exit__(
        self, exc_type: type[BaseException] | None, exc_val: BaseException | None, exc_tb: TracebackType | None
    ) -> Literal[False]: ...

class MPContext:
    dps: int
    prec: int
    mpf: Final[type[mpf]]
    mpc: Final[type[mpc]]
    matrix: Final[type[matrix]]
    constant: Final[type[_constant]]
    eps: Final[_constant]
    sqrt: Final[_Sqrt]
    fabs: Final[_Fabs]
    def __init__(ctx, prec: int = 53, rounding: _Rounding = "n", trap_complex: bool = False) -> None: ...
