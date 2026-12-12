from check_functions import differences


def test_differences() -> None:
    index = '<a href="fn.a.html"><a href="fn.b.html"><a href="macro.m.html">'
    table = """\
| SciPy | `crate` |
| ----- | ------- |
| [`b`](url) | `a`, `c` |
| | `m!` |
"""
    assert differences(index, table) == ["missing b", "unknown c"]
    assert differences(index, table.replace("`c`", "`b`")) == []
