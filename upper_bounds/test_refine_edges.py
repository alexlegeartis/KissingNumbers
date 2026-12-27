"""Numerical controls. The published bounds are checked separately without NumPy."""

import tempfile
import unittest
from pathlib import Path

try:
    import numpy as np
    import scipy
except ImportError as error:
    raise unittest.SkipTest("the optional search requires NumPy and SciPy") from error

from . import edge_basis as basis
from .refine_9 import linearize
from .refine_edges import Search, library, seed


class BasisTests(unittest.TestCase):
    def test_exact_inverse_and_values(self):
        for jacobi in (False, True):
            for d, k in ((0, 0), (1, 7), (9, 0), (13, 12), (31, 1)):
                numer = np.array(basis.coefficients(d, k, jacobi), dtype=object)
                inv, den = basis.inverse(d, k, jacobi)
                expected = np.eye(d + 1, dtype=object) * (den * 3**d)
                np.testing.assert_array_equal(numer @ inv, expected)
                t = np.array([-1.0, -0.5, 0.0, 0.5])
                values = basis.evaluate(t, d, k, jacobi)
                # Evaluate the integer numerator exactly at the four dyadic nodes.
                powers = np.array([[x**i * 2**(d-i) for i in range(d+1)]
                                   for x in (-2, -1, 0, 1)], dtype=object)
                reference = np.array((powers @ numer.T) / 6**d, dtype=float)
                np.testing.assert_allclose(values, reference, rtol=2e-11, atol=1e-12)

    def test_small_pivot(self):
        a = 1 << 180
        factor = basis.factor([[a, a], [a, a + 1]], a)
        self.assertEqual(factor[1, 1], 2.0**-90)


class ExchangeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.lib = library(Path(temp.name) / "peaks.so")

    def test_native_values_and_derivatives(self):
        rng = np.random.default_rng(42)
        for jacobi in (False, True):
            search = Search(seed(26), 1, 24, jacobi, self.lib)
            z = search.grid(search.b, search.blocks, 32)
            x, score = search.polish(search.b, search.blocks, z[:24], 3)
            self.assertTrue(len(x))
            self.assertLessEqual(x.max(), 0.5)
            self.assertGreaterEqual((1 + 2 * x.prod(1) - (x*x).sum(1)).min(), -1e-9)
            # Use well-scaled synthetic factors to isolate the linearization.
            blocks = [0.01 * rng.normal(size=g.shape) for g in search.blocks]
            b = rng.random(len(search.b)) * 0.01
            x, score = search.polish(b, blocks, z[:24], 3)
            changes = [np.eye(len(g)) for g in blocks[:3]]

            def evaluate(factors):
                return linearize(x, factors, b, changes, n=26, size=search.size,
                                 basis_fn=search.evaluate)

            f, _, _, jac = evaluate(blocks)
            np.testing.assert_allclose(score, f, rtol=1e-8, atol=1e-10)
            delta = [rng.normal(size=(len(g), 7)) for g in blocks[:3]]

            def shift(step):
                trial = [g.copy() for g in blocks]
                for g, diff in zip(trial, delta):
                    g[:, :7] += step * diff
                return evaluate(trial)[0]

            predicted = sum(a @ diff.ravel() for a, diff in zip(jac, delta))
            np.testing.assert_allclose((shift(0.001) - shift(-0.001)) / 0.002, predicted,
                                       rtol=2e-8, atol=1e-10)

    def test_recover_32d_seed(self):
        # A binary64 spectral decomposition lost the sign near this peak.
        data = seed(32)
        x = np.array([[-0.100584] * 3])
        for jacobi in (False, True):
            b, blocks = basis.start(data, jacobi)
            value = linearize(
                x, blocks, b, [], n=32, size=data["N"],
                basis_fn=lambda u, d, k: basis.evaluate(u, d, k, jacobi),
            )[0]
            self.assertAlmostEqual(value[0] * (data["N"] - 1)**2, -11.266, delta=0.1)
        self.assertLess(seed(32, refined=True)["N"], data["N"])

    def test_bad_target(self):
        with self.assertRaises(ValueError):
            Search(seed(25), 0, 30, True, self.lib)
