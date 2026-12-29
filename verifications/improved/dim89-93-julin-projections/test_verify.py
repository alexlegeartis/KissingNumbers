import unittest

import verify as v


class Tests(unittest.TestCase):
    def test_julin(self):
        s = v.signs()
        self.assertEqual(len(s), 144)
        self.assertEqual({x ^ 2047 for x in s}, s)

    def test_translation_needed(self):
        identity = (0, tuple(range(11)))
        with self.assertRaises(AssertionError):
            v.inner([identity]*4)

    def test_ten_against_eleven(self):
        v.check_pair((1023, 0), (0, 2047))
        with self.assertRaises(AssertionError):
            v.check_pair((1023, 0), (1, 2046))


if __name__ == '__main__':
    unittest.main()
