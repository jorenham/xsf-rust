"""The binary layout of the xsref tables, described in `tests/data/xsref/README.md`"""

import struct
from typing import Final

MAGIC: Final = b"XSFT"
VERSION: Final = 1
# magic, version, rows, inputs, outputs, tolerances, flags
HEADER: Final = struct.Struct("<4sIIHHHH")
STATUS: Final = 1  # header flag: a status byte per logical output
SCALES: Final = 2  # header flag: an error scale per logical output
RULES: Final = 4  # header flag: the rule value of each output f64 (needs STATUS)
LEGACY: Final = 0
COMPUTED: Final = 1
CONVENTION: Final = 2
GAP: Final = 3


def row_width(n_in: int, n_out: int, n_tol: int, flags: int) -> int:
    """The number of f64s of a row"""
    scales = n_tol if flags & SCALES else 0
    rules = n_out if flags & RULES else 0
    return n_in + n_out + n_tol + scales + rules


def layout(data: bytes) -> tuple[int, int, int, int, int]:
    """The rows, inputs, outputs, tolerances, and flags of the table `data`

    Raises `ValueError` if `data` is not a table of this version.
    """
    if len(data) < HEADER.size:
        msg = "not an xsref table"
        raise ValueError(msg)
    magic, version, n_rows, n_in, n_out, n_tol, flags = HEADER.unpack_from(data)
    width = row_width(n_in, n_out, n_tol, flags)
    has_status = flags & STATUS != 0
    if (
        (magic, version) != (MAGIC, VERSION)
        or flags & ~(STATUS | SCALES | RULES)
        or (flags & RULES and not has_status)
        or len(data) != HEADER.size + n_rows * (8 * width + 1 + n_tol * has_status)
        or max(data[HEADER.size + n_rows * (8 * width + 1) :], default=LEGACY) > GAP
    ):
        msg = "invalid xsref table"
        raise ValueError(msg)
    return n_rows, n_in, n_out, n_tol, flags
