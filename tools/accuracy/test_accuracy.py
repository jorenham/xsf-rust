import importlib.util
import math
import tempfile
import unittest
from pathlib import Path
from types import FunctionType

import scipy_funcs
import specs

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


class TestStats(unittest.TestCase):
    def test_gmean_floor(self) -> None:
        u = accuracy.GMEAN_FLOOR
        cases = [
            ([0.0, 0.0], 0.0, 0.0),
            # an exact result counts as the floor
            ([0.0, 4 * u], 4 * u, 2 * u),
            # below the floor, the gmean is the peak, never above it
            ([0.0, u / 4, u / 2], u / 2, u / 2),
            ([math.inf, u / 2], math.inf, u / 2),
            # the rounding of the logarithm and the exponential would lift it above the peak
            ([1.01e-16], 1.01e-16, 1.01e-16),
        ]
        for errs, peak, gmean in cases:
            with self.subTest(errs=errs):
                stats = accuracy.stats(errs)
                assert stats is not None
                actual_peak, actual_gmean = stats[:2]
                self.assertEqual(actual_peak, peak)
                assert actual_gmean is not None
                self.assertLessEqual(
                    actual_gmean, max(e for e in errs if math.isfinite(e))
                )
                # up to the rounding of the logarithms and the exponential
                self.assertTrue(math.isclose(actual_gmean, gmean, rel_tol=1e-14))


class TestNotes(unittest.TestCase):
    def test_keys(self) -> None:
        used = {note for spec in specs.SPECS for note in spec.notes}
        used |= {
            note
            for spec in specs.SPECS
            for d in spec.domains
            for note in d.note.split()
        }
        used |= {note for _, note in scipy_funcs.FUNCS.values()}
        self.assertEqual(used - specs.NOTES.keys() - scipy_funcs.NOTES.keys(), set())


if __name__ == "__main__":
    unittest.main()
