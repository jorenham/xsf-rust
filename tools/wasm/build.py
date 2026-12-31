"""Compile the public functions to wasm for the function overview."""

import json
import os
import shutil
from collections.abc import Iterable, Iterator
from itertools import product
from pathlib import Path
from subprocess import PIPE, run
from typing import Any, Final

TARGET: Final = Path(os.environ.get("CARGO_TARGET_DIR", "target")).absolute()
TRIPLE: Final = "wasm32-unknown-unknown"
FUNCTIONS: Final = TARGET / TRIPLE / "functions.rs"
WORKER: Final = Path(__file__).with_name("worker.js")
OUTPUT: Final = TARGET / "doc/overview"
# The types to try for a type parameter, in the order in which to try the overloads
INTEGERS: Final = ("BigUint", "BigInt", "i32", "u32")
TYPES: Final = (*INTEGERS, "f64", "Complex64", "&'static [f64]")
# The values of a const parameter: all valid ones, but only one length for arrays
CONSTS: Final = {"J": "1234", "BETA": "124", "N": "8", "NT": "8"}

type Json = dict[str, Any]


def cargo(command: str, *args: str, check: bool = True) -> str:
    # Rustdoc's JSON is unstable.
    env = os.environ | {"XSF_FUNCTIONS": str(FUNCTIONS), "RUSTC_BOOTSTRAP": "1"}
    line = ["cargo", command, f"--target={TRIPLE}", *args]
    return run(line, check=check, env=env, stdout=PIPE, text=True).stdout


def rust_type(node: Json, types: dict[str, str]) -> str:
    """Write the rustdoc type of an argument in Rust, given those of the parameters."""
    ((kind, value),) = node.items()
    match kind:
        case "primitive":
            return value
        case "generic":
            return types[value]
        case "impl_trait":
            return next(types[name] for name in types if name.startswith("impl "))
        case "borrowed_ref":
            return f"&'static {rust_type(value['type'], types)}"
        case "slice":
            return f"[{rust_type(value, types)}]"
        case "resolved_path" if value["path"].startswith("num_complex::Complex"):
            return "Complex64"
        case _:
            return "()"  # no function takes it, so this one is left out


def entries(name: str, function: Json) -> Iterator[tuple[tuple[str, ...], str]]:
    """The overload and table entry for each choice of the generic parameters."""
    kinds = {p["name"]: p["kind"] for p in function["generics"]["params"]}
    choices = [
        TYPES if "type" in kind else CONSTS.get(p, "") for p, kind in kinds.items()
    ]
    for choice in product(*choices):
        types = dict(zip(kinds, choice, strict=True))
        args = [rust_type(node, types) for _, node in function["sig"]["inputs"]]
        consts = ", ".join(types[p] for p in kinds if "const" in kinds[p])
        label = f"{name}::<{consts}>" if consts else name
        generics = ", ".join(types[p] for p in kinds if not p.startswith("impl "))
        pointer = f"xsf::{name}::<{generics}> as fn({', '.join(args)}) -> _"
        overload = ("integer" if arg in INTEGERS else arg for arg in args)
        yield (label, *overload), f'("{label}", &({pointer})),'


def write(lines: Iterable[str]) -> None:
    signature = "fn functions() -> &'static [(&'static str, &'static dyn Function)]"
    FUNCTIONS.write_text("\n".join([signature, "{ &[", *lines, "] }"]))


def errors() -> set[int]:
    """The indices of the table entries that don't compile."""
    output = cargo("check", "-p=xsf-wasm", "--message-format=json", check=False)
    messages = [json.loads(line).get("message", {}) for line in output.splitlines()]
    spans = [span for message in messages for span in message.get("spans", ())]
    return {s["line_start"] - 3 for s in spans if s["file_name"] == str(FUNCTIONS)}


if __name__ == "__main__":
    json_format = ("-Zunstable-options", "--output-format=json")
    cargo("rustdoc", "--features=num-rational", "--", *json_format)
    index = json.loads((TARGET / TRIPLE / "doc/xsf.json").read_text())
    public = {
        item["name"]: item["inner"]["function"]
        for key, path in index["paths"].items()
        if path["kind"] == "function" and (item := index["index"].get(key))
    }
    found = [entry for name in sorted(public) for entry in entries(name, public[name])]
    write(line for _, line in found)
    # Let the compiler find the types that fit. It can hide errors behind other errors.
    while bad := errors().intersection(range(len(found))):
        found = [entry for i, entry in enumerate(found) if i not in bad]
        write(line for _, line in found)
    # Keep one integer type per overload: the first, as that holds the others.
    table = dict(reversed(found))
    write(reversed(table.values()))
    cargo("build", "-p=xsf-wasm", "--profile=wasm")
    OUTPUT.mkdir(parents=True, exist_ok=True)
    shutil.copy(WORKER, OUTPUT)
    wasm = Path(shutil.copy(TARGET / TRIPLE / "wasm/xsf_wasm.wasm", OUTPUT))
    missing = sorted(public.keys() - {label.partition(":")[0] for label, *_ in table})
    print(f"{wasm}: {wasm.stat().st_size:,} bytes, {len(table)} overloads, {missing=}")
