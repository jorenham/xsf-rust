"""Compare docs/functions.md with the public crate index after cargo doc --all-features."""

import os
import re
from pathlib import Path

TABLE = Path("docs/functions.md")
INDEX = Path(os.environ.get("CARGO_TARGET_DIR", "target")) / "doc/xsf/index.html"
RUST_CELL = re.compile(r"^\|[^|]*\|([^|]*)\|", re.MULTILINE)


def differences(index: str, table: str) -> list[str]:
    public = set(re.findall(r'href="fn\.(\w+)\.html"', index))
    macros = re.findall(r'href="macro\.(\w+)\.html"', index)
    public.update(name + "!" for name in macros)
    if not public:
        return ["no public functions in the index"]
    _, *cells = RUST_CELL.findall(table)
    listed = {name for cell in cells for name in re.findall(r"`([^`]+)`", cell)}
    return [f"missing {name}" for name in sorted(public - listed)] + [
        f"unknown {name}" for name in sorted(listed - public)
    ]


if __name__ == "__main__":
    if errors := differences(INDEX.read_text(), TABLE.read_text()):
        raise SystemExit("\n".join(f"{TABLE}: {error}" for error in errors))
