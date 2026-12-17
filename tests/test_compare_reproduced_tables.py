import unittest

from scripts.compare_reproduced_tables import compare


class CompareTablesTest(unittest.TestCase):
    def test_roundoff_and_nan_match(self):
        compare({"values": [0.4174181447339191, 1.6166465427197174e-42, float("nan")]},
                {"values": [0.417418144733919, 1.6166465427197177e-42, float("nan")]})

    def test_mismatches_are_rejected(self):
        cases = [
            ({"n": 1}, {"n": 2}),
            ({"n": 1}, {"n": 1.0}),
            ({"n": True}, {"n": 1}),
            ({"n": 1}, {"other": 1}),
            ([1], [1, 2]),
            ({"p": 1e-42}, {"p": 2e-42}),
            ({"p": 0.0}, {"p": 1e-20}),
            ({"p": float("nan")}, {"p": 0.0}),
        ]
        for expected, actual in cases:
            with self.subTest(expected=expected, actual=actual):
                with self.assertRaises(ValueError):
                    compare(expected, actual)

    def test_mismatch_reports_path(self):
        with self.assertRaisesRegex(ValueError, r"\$\['values'\]\[0\]"):
            compare({"values": [1.0]}, {"values": [2.0]})


if __name__ == "__main__":
    unittest.main()
