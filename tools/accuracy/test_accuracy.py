import importlib.util
import tempfile
import unittest
from pathlib import Path
from types import FunctionType

import accuracy


def _source(text: str) -> str:
    """The cache-key source of the function `f` defined by `text`."""
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp, "refs.py")
        path.write_text(text)
        spec = importlib.util.spec_from_file_location("refs", path)
        assert spec is not None
        assert spec.loader is not None
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        f = module.f
        assert isinstance(f, FunctionType)
        return accuracy._source(f.__code__)


class TestSource(unittest.TestCase):
    def test_annotations(self) -> None:
        base = _source("def f(x):\n    y = [x]\n    return y\n")
        annotated = _source(
            "def f[T: int](x: T) -> list[T]:\n    y: list[T] = [x]\n    z: int\n    return y\n"
        )
        edited = _source("def f(x):\n    y = [x + 1]\n    return y\n")
        evaluated = _source(
            "def f(x):\n    y = [x]\n    y.pop().a: int\n    return y\n"
        )
        self.assertEqual(annotated, base)
        self.assertNotEqual(edited, base)
        self.assertNotEqual(evaluated, base)


if __name__ == "__main__":
    unittest.main()
