import unittest
from itertools import product

from limit import limit
from verify import basis, count_signs, dot, gate, heads, insert, permitted, sign_code


class ProjectionTests(unittest.TestCase):
    def test_limit(self):
        self.assertEqual(limit(), 335544320)

    def test_hamming_and_unbalanced(self):
        x = (1 << 16) - 1
        self.assertEqual(len(sign_code(x, [], 0)), 5)
        p = sign_code(x, [(255, 0), (383, 1)], 1)
        self.assertEqual(len(p), 6)
        words = [y for y in range(x+1) if all((y & a).bit_count() % 2 == b for a, b in p.values())]
        self.assertEqual(len(words), 1024)
        self.assertTrue(all((y ^ words[0]).bit_count() >= 4 for y in words[1:]))
        self.assertEqual(len(basis([y ^ words[0] for y in words])), 10)

    def test_reject_inconsistent_parity(self):
        with self.assertRaises(AssertionError):
            sign_code(65535, [(255, 1), (65280, 0)], 0)

    def test_line_shortening(self):
        x = (3 << 64) | ((1 << 14) - 1)
        p = sign_code(x, [], 0)
        self.assertEqual(count_signs(p, x, 'line'), 1024)
        self.assertTrue(insert(p, 3 << 64, 0))
        self.assertFalse(insert(p, 3 << 64, 1))

    def test_dangerous_sparse_signs(self):
        # Dropping the four exclusions would invalidate the 59D construction.
        bad = set()
        for l, h in heads(59):
            for z in product((-1, 0, 1), repeat=3):
                if z.count(0) != 1:
                    continue
                q = sum(s * (1 - 2*((l >> j) & 1)) < 0 for s, j in zip(z, (7, 6, 5)))
                if 4*(14 + dot(h, z) - 2*(1 - q % 2))**2 > 16*(56 + dot(h, h)):
                    bad.add(z)
        self.assertEqual(len(bad), 4)
        self.assertEqual(bad, {z for z in product((-1, 0, 1), repeat=3) if not permitted(59, z)})

    def test_opposite_tail_signs(self):
        # Two opposite tail signs need not give an even body in 67D and 68D.
        # Check the corresponding tight mixed comparison by integer squaring.
        for a,b,c in [(558229,105952,154047), (160809,557420,100000),
                      (103127,157232,557870)]:
            n = 61*10**10 + a*a + b*b + c*c + 2*40547**2
            z = 11*100000 + a+b+c
            gate(z + 40547, n, 16)
            with self.assertRaises(AssertionError):
                gate(z + 81094, n, 16)


if __name__ == '__main__':
    unittest.main()
