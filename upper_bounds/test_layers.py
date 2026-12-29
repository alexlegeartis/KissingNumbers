"""Exact controls for common-neighbor counts at different heights."""

import unittest
from fractions import Fraction as Q
from itertools import product

from . import bands
from .cap_polynomials import value


H = Q(1, 2)
A = Q(49, 100)


class LayerTests(unittest.TestCase):
    def test_stationary_units(self):
        # Both endpoints lie below the positive interior maximum, even for
        # the lower half of the band. Dropping SCALE on this term loses it.
        lo, hi = Q(9999, 100000), Q(10001, 100000)
        p0 = Q(-19, 100)
        poly = [1-100*p0*p0, 200*p0, Q(-100)]
        m = bands.intersection_capacity(49, A, hi)
        self.assertLess(bands.intersection_capacity(49, A, hi, mean=Q(99, 200)), m)
        start = A*A + (1-A*A)*p0
        self.assertEqual(value(poly, p0), 1)
        self.assertEqual(bands.layer_peak(49, A, hi, lo, hi, poly, [0]*3, m,
                                          [(start, p0, Q(1))], 2, Q(m)), m)

    def test_direct_choices(self):
        # Enumerate four independent endpoint/critical/empty choices on a
        # small interval. The sorted budget has only upper count limits.
        lo, hi = Q(9999, 100000), Q(10001, 100000)
        heights = [A + (H-A)*i/4 for i in range(5)]
        limits = [bands.intersection_capacity(49, A, hi, mean=h) for h in heights[:-1]]
        self.assertEqual(limits, [772, 628, 525, 445])
        counts = [x-y for x, y in zip(limits, limits[1:]+[0])]
        f = [Q(2), Q(-1)]
        row = bands.upper(f, lo, hi, 2)
        for p0 in (Q(-19, 100), Q(-197, 1000), Q(0)):
            poly = [1-100*p0*p0, 200*p0, Q(-100)] if p0 else [Q(0), Q(0), Q(1)]
            boxes = [(A*A + (1-A*A)*l, r, k) for l, r, k in bands.stationary(poly)]
            bound = bands.layer_peak(49, A, hi, lo, hi, poly, row, limits[0],
                                     boxes, 4, Q(1000))
            for t in (lo, (lo+hi)/2, hi):
                right = (t-A*A)/(1-A*A)
                choices = []
                for h, weight in zip(heights[1:], counts):
                    left = (t-h*h)/(1-h*h)
                    points = [left, right]
                    if left <= p0 <= right:
                        points.append(p0)
                    choices.append([weight*value(poly, x) for x in points]+[0])
                direct = value(f, t) + max(map(sum, product(*choices)))
                self.assertGreaterEqual(bound, direct)
            if p0 == 0:
                self.assertLess(bound, value(f, lo)+limits[0]*((lo-H*H)/(1-H*H))**2)

    def test_projection_floor(self):
        for t, u, v in product([Q(-1, 8), Q(0), H], [A, Q(99, 200), H], [A, Q(99, 200), H]):
            s = (u+v)/2
            # Compare products after squaring, accounting for both signs.
            left, right = t-u*v, (t-s*s)/(1-s*s)
            if left < 0:
                self.assertLess(right, 0)
                self.assertLessEqual(left**2, right**2*(1-u*u)*(1-v*v))
            elif right > 0:
                self.assertGreaterEqual(left**2, right**2*(1-u*u)*(1-v*v))
        with self.assertRaises(ValueError):
            bands.intersection_capacity(49, A, H, mean=Q(3, 5))
        with self.assertRaises(ValueError):
            bands.evaluate(49, {"f": [1 << 108], "mass": 0, "layers": 0})
