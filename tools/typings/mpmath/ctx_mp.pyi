from collections.abc import Callable
from types import TracebackType
from typing import Any, Literal

from . import ctx_mp_python
from .ctx_mp_python import _mpf, constant, mpf

class PrecisionManager:
    def __call__[**P, R](self, f: Callable[P, R]) -> Callable[P, R]: ...
    def __enter__(self) -> None: ...
    def __exit__(
        self, exc_type: type[BaseException] | None, exc_val: BaseException | None, exc_tb: TracebackType | None
    ) -> Literal[False]: ...

class MPContext:
    dps: int
    prec: int
    mpf: type[mpf]
    eps: constant
    def sqrt(self, x: _mpf | float) -> ctx_mp_python.mpf | Any: ...
