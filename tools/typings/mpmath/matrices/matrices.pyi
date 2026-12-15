from collections.abc import Iterator, Sequence
from typing import Any, overload

from .. import _ToNumber, mpf

class _matrix:
    rows: int
    cols: int

    #
    @overload
    def __init__(self, rows: int, cols: int, /) -> None: ...
    @overload
    def __init__(self, x: int | _matrix | Sequence[_ToNumber | Sequence[_ToNumber]], /) -> None: ...

    #
    def __getitem__(self, key: int | tuple[int, int]) -> mpf | Any: ...
    def __setitem__(self, key: int | tuple[int, int], value: _ToNumber) -> None: ...
    def __len__(self) -> int: ...
    def __iter__(self) -> Iterator[mpf | Any]: ...
