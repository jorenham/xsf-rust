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
LEGACY, COMPUTED, CONVENTION, GAP = range(4)


def row_width(n_in: int, n_out: int, n_tol: int, flags: int) -> int:
    """The number of f64s of a row"""
    scales = n_tol if flags & SCALES else 0
    rules = n_out if flags & RULES else 0
    return n_in + n_out + n_tol + scales + rules
