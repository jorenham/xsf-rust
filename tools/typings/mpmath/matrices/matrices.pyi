from collections.abc import Iterator
from typing import Any

from ..ctx_mp_python import _mpf, mpc, mpf

class matrix:
    rows: int
    cols: int
    def __getitem__(self, key: int | tuple[int, int], /) -> mpf | Any: ...
    def __setitem__(
        self, key: int | tuple[int, int], value: _mpf | mpc | complex, /
    ) -> None: ...
    def __len__(self) -> int: ...
    def __iter__(self) -> Iterator[mpf | Any]: ...
