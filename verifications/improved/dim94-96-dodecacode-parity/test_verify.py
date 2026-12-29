"""Small checks for failures at the angular boundary."""
import json
import unittest

import verify as v


class Tests(unittest.TestCase):
    def setUp(self):
        self.code, = json.loads((v.HERE / 'guards.json').read_text())

    def test_bad_generator(self):
        self.code['sign_generators'][0] = 1
        with self.assertRaises(AssertionError):
            v.inner(self.code)

    def test_missing_check(self):
        # The zero sign word in both banks would align every common axis.
        self.code['checks'] = [[] for _ in range(32)]
        with self.assertRaises(AssertionError):
            v.inner(self.code)

    def test_column_capacity(self):
        with self.assertRaises(AssertionError):
            v.complete([15])

    def test_projected_cosets(self):
        tables = [v.phase_table(t) for t in range(3)]
        self.assertEqual([[j for j, d in enumerate(ds) if d >= 2] for _, ds in tables],
                         [[5, 10, 15], [5, 9, 12], [5, 10, 15]])
        self.assertEqual([f(111) for f, ds in tables], [0, 9, 0])
        self.assertEqual([f(87) for f, ds in tables], [0, 0, 10])


if __name__ == '__main__':
    unittest.main()
