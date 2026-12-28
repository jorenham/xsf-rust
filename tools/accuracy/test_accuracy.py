import importlib.util
import math
import os
import signal
import sys
import tempfile
import time
import unittest
from dataclasses import replace
from multiprocessing.connection import Connection
from pathlib import Path
from types import FunctionType

import mpmath as mp
import pytest
import scipy_funcs
import specs

import accuracy
from accuracy import _ref_worker


def _blocked_ref(x: mp.mpf) -> mp.mpf:
    if x < 0:
        os._exit(3)
    if not x:
        signal.pthread_sigmask(signal.SIG_BLOCK, {signal.SIGALRM})
        time.sleep(30)
    return x


def _blocked_worker(pipe: Connection) -> None:
    specs.BY_NAME["cbrt"].ref = _blocked_ref
    specs.BY_NAME["cbrt"].timeout = 1
    _ref_worker(pipe)


def _ready_then_exit(pipe: Connection) -> None:
    pipe.send(None)
    os._exit(4)


def test_worker_exit_before_task(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(accuracy, "CACHE", tmp_path)
    monkeypatch.setattr(accuracy, "_ref_worker", _ready_then_exit)
    job = accuracy.Job(specs.BY_NAME["cbrt"], 0, [(1.0,)])
    assert accuracy.compute_refs([job], False, 1) == [["worker exit code 4"]]


def test_hard_timeout(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(accuracy, "CACHE", tmp_path)
    monkeypatch.setattr(accuracy, "_ref_worker", _blocked_worker)
    spec = replace(specs.BY_NAME["cbrt"], ref=_blocked_ref, timeout=1)
    job = accuracy.Job(spec, 0, [(1.0,), (0.0,), (2.0,)])
    start = time.monotonic()
    [refs] = accuracy.compute_refs([job], False, 1)
    assert time.monotonic() - start < 10
    assert refs == [["1.0", None], "timeout", ["2.0", None]]


def test_worker_exit(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(accuracy, "CACHE", tmp_path)
    monkeypatch.setattr(accuracy, "_ref_worker", _blocked_worker)
    spec = replace(specs.BY_NAME["cbrt"], ref=_blocked_ref)
    job = accuracy.Job(spec, 0, [(1.0,), (-1.0,), (2.0,)])
    [refs] = accuracy.compute_refs([job], False, 1)
    assert refs == [["1.0", None], "worker exit code 3", ["2.0", None]]


def test_cache_before_deadline(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(accuracy, "CACHE", tmp_path)
    monkeypatch.setattr(accuracy, "_ref_worker", _blocked_worker)
    spec = replace(specs.BY_NAME["cbrt"], ref=_blocked_ref)
    slow = accuracy.Job(spec, 0, [(0.0,)])
    fast = accuracy.Job(spec, 1, [(2.0,), (1.0,)])
    with pytest.raises(TimeoutError):
        accuracy.compute_refs([slow, fast], False, 2, time.monotonic() + 15)
    assert accuracy.compute_refs([fast], True, 1, 0) == [[["2.0", None], ["1.0", None]]]
    with pytest.raises(TimeoutError):
        accuracy.compute_refs([slow], True, 1, 0)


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


class TestAmplitude(unittest.TestCase):
    def test_scales(self) -> None:
        cases: list[tuple[str, accuracy.Args, float]] = [
            ("eval_chebyshev_t", (3, 0), 1),
            ("eval_chebyshev_u", (3, 0.5), 2 / math.sqrt(3)),
            ("eval_hermite_h", (1, 0), math.pi / math.sqrt(3)),
            # |L_3(x-r)| with r = πx/(2 sqrt(7x/2-x²/4)) at x = 2.3.
            ("eval_laguerre", (3, 2.3), 0.6114505896),
            ("eval_hahn", (3, 10, 0, 0, 5), 23 / 30),
            ("legendre_p_all", (1, 0), 2 / math.pi),
            ("assoc_legendre_p_norm_all", (1, 0, 0), math.sqrt(6) / math.pi),
            ("legendre_q_all.1", (1, 0), math.pi / 2),
            ("ellipj.0", (0, 0.5), 1),
            ("ellipj.1", (1, 0.5), 1),
        ]
        for name, args, expected in cases:
            with self.subTest(name=name), mp.workdps(specs.DPS):
                ref = accuracy.ref_task((name, args))
                assert isinstance(ref, list) and isinstance(ref[1], str), ref
                self.assertAlmostEqual(float(ref[1]), expected, places=8)

    def test_oscillatory_region(self) -> None:
        cases: list[tuple[str, accuracy.Args, bool]] = [
            ("eval_jacobi", (3, 0, 0, 0.01), True),
            ("eval_assoc_jacobi", (3, 1, 1, 1, 0.01), True),
            ("eval_hahn", (2, 5, 1, 1, 6), False),
            ("eval_legendre", (44, 0), False),
            ("eval_genlaguerre", (3, 1, 20), False),
            ("eval_chebyshev_u", (1.5, 0.9999), False),
            ("assoc_legendre_p", (3, 2, 0), True),
            ("sph_harm_y_all", (3, 1, 1, 2), True),
            ("assoc_legendre_p", (3, 2, 0.99), False),
            ("legendre_q_all.0", (3, 2), False),
            ("pbdv.1", (25, 2), True),
            ("pbdv.0", (5, 2), False),
            ("pbvv_seq.1", (25, 2), True),
            ("pbvv_seq.0", (25, 11), False),
            ("airy_integrals[3]", (3,), True),
            ("it1j0y0.1", (3,), True),
            ("it2j0y0.1", (3,), True),
            ("it2j0y0.1", (0.01,), False),
            ("besselpoly", (3.5, 1, 0), True),
            ("besselpoly", (3.5, specs.BESSELPOLY_CROSSOVER, 0), False),
            ("sph_bessel_i#c", (2, 0.01, 5), True),
            ("sici.1", (3,), True),
            ("sici.1", (0.01,), False),
            ("ellipj.0", (1, 1), False),
            ("ellipj.2", (1, 0.5), False),
            ("hyp1f1", (-3, 1, 2.3), True),
            ("hyp2f1", (-3, 4, 1, 0.49), True),
        ]
        for name, args, scaled in cases:
            with self.subTest(name=name), mp.workdps(specs.DPS):
                ref = accuracy.ref_task((name, args))
                assert isinstance(ref, list), ref
                self.assertEqual(ref[1] is not None, scaled)

    def test_relative_near_turning_points_and_endpoints(self) -> None:
        cases: list[tuple[str, accuracy.Args, float]] = [
            ("eval_jacobi", (1, 1, 1, 0.9128709291752768), 2),
            ("eval_sh_jacobi", (1, 1, 1, 0.9564354645876384), 2),
            ("eval_gegenbauer", (1, 1.5, 0.9128709291752768), 3),
            ("hyp2f1", (-1, 4, 2, 0.043564535412361605), 1),
            ("eval_laguerre", (1, 5.999999999999999), 5),
            ("hyp1f1", (-1, 1, 5.999999999999999), 5),
            ("eval_hermite_h", (4, 2.9999999999999996), 876),
            ("eval_hermite_he", (4, 4.242640687119285), 219),
            ("eval_hahn", (1, 3, 0, 0, 0.028039855612025526), 1),
            ("eval_assoc_jacobi", (1, 1, 1, 0, 0.9237604307034011), 2),
            ("besselpoly", (1e-6, 1, 0), 0.5),
            ("airy_integrals[3]", (1e-6,), 1e-6),
            ("it1j0y0.1", (1e-6,), 1e-5),
        ]
        for name, args, bound in cases:
            with self.subTest(name=name), mp.workdps(specs.DPS):
                ref = accuracy.ref_task((name, args))
                assert isinstance(ref, list) and isinstance(ref[0], str), ref
                self.assertIsNone(ref[1])
                self.assertLessEqual(abs(float(ref[0])), bound)
                y = float(ref[0]) * (1 + 1e-9)
                self.assertGreater(
                    accuracy.error(y, ref), accuracy.BAD_EPS * sys.float_info.epsilon
                )

    def test_bounded_moduli(self) -> None:
        cases: list[tuple[str, accuracy.Args, float]] = [
            ("eval_chebyshev_u", (1, 0.9999999999999999), 2),
            ("eval_legendre", (1, 0.9999999999999999), 1),
            ("pmv", (0, -2, 0.9999999999999999), 1),
            ("sph_harm_y", (1, 0, 1e-20, 1), math.sqrt(3 / (4 * math.pi))),
            # Independent differentiation of j_n(i z) and y_n(i z).
            ("sph_bessel_i_prime#c", (100, 1e-10, 100.50001), 0.00483835988024),
        ]
        for name, args, expected in cases:
            with self.subTest(name=name), mp.workdps(specs.DPS):
                ref = accuracy.ref_task((name, args))
                assert isinstance(ref, list) and isinstance(ref[1], str), ref
                self.assertTrue(math.isclose(float(ref[1]), expected), ref)

    def test_ferrers_parity(self) -> None:
        p = math.comb(44, 22) / 2**44
        cases: list[tuple[str, accuracy.Args, float]] = [
            ("assoc_legendre_p", (44, 0, 0), p),
            ("pmv", (0, 44, 0), p),
            ("assoc_legendre_p_norm", (44, 0, 0), math.sqrt(89 / 2) * p),
            ("assoc_legendre_p", (44, 2, 0), -44 * 45 * p),
        ]
        for name, args, expected in cases:
            with self.subTest(name=name), mp.workdps(specs.DPS):
                ref = accuracy.ref_task((name, args))
                assert isinstance(ref, list) and isinstance(ref[0], str), ref
                self.assertIsNone(ref[1])
                self.assertAlmostEqual(float(ref[0]), expected)

    def test_jacobi_negative_integer_alpha(self) -> None:
        # The regularized 2F1 of DLMF 18.5.7 in Arb; 0 at x = 1.
        cases: list[tuple[str, accuracy.Args, float]] = [
            ("eval_jacobi", (0.5, -1, 1.3, 0.2), -1.04987377272283),
            ("eval_sh_jacobi", (1.7, -4, 4.58, 0.7), 0.541980496769885),
            ("eval_jacobi", (2.5, -2, 1, 1), 0),
        ]
        for name, args, expected in cases:
            with self.subTest(name=name, args=args), mp.workdps(specs.DPS):
                ref = accuracy.ref_task((name, args))
                assert isinstance(ref, list) and isinstance(ref[0], str), ref
                self.assertAlmostEqual(float(ref[0]), expected)

    def test_defects_remain_flagged(self) -> None:
        # Rust outputs at the reproducers of #4369 and #4366.
        cases: list[tuple[str, accuracy.Args, float]] = [
            ("eval_jacobi", (9, 1, -1.95, -0.995), 0.0006067642797167193),
            ("pmv", (10, 47.3, -0.8673), 9883302772188912.0),
        ]
        for name, args, y in cases:
            with self.subTest(name=name), mp.workdps(specs.DPS):
                ref = accuracy.ref_task((name, args))
                assert isinstance(ref, list), ref
                score = accuracy.error(y, ref)
                self.assertGreater(score, accuracy.BAD_EPS * sys.float_info.epsilon)
                self.assertLessEqual(score, accuracy.error(y, [ref[0], None]))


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
