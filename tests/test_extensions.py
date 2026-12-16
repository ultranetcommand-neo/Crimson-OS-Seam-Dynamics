"""Regression tests for the contact mapping and the separate text appendix."""

import csv
from decimal import Decimal as D
from pathlib import Path
import unittest
import sys
from unicodedata import normalize

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / "src"))
from relations import triangle, triangular_index
from text_check import COLOSSIANS, JOHN, word_rows


def records(name):
    with (BASE / "results" / name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def proxies(name):
    return {(int(v["P"]), float(v["a"]), v["proxy"]): v for v in records(name)}


class ContactMapping(unittest.TestCase):
    def test_common_and_separate(self):
        within, common = (
            proxies(f"proxy_{part}.csv") for part in ("summary", "common")
        )
        self.assertEqual(len(within), 12)
        self.assertEqual(within.keys(), common.keys())
        for p in (12, 13):
            for a in (0.0, 0.2):
                for metric in ("fixed_pct", "band_signed_mean_pct"):
                    gdp = float(within[p, a, "gdp"][metric])
                    self.assertAlmostEqual(
                        gdp, float(common[p, a, "gdp"][metric]), places=8
                    )
                    self.assertLess(float(within[p, a, "gtp"][metric]), gdp)
                    self.assertGreater(float(common[p, a, "gtp"][metric]), gdp)
        self.assertAlmostEqual(
            float(within[13, 0, "gtp"]["band_signed_mean_pct"]), 3.962288, places=5
        )
        self.assertAlmostEqual(
            float(common[13, 0, "gtp"]["band_signed_mean_pct"]), 13.0245, places=4
        )

    def test_native_grids(self):
        from collections import defaultdict

        cases = defaultdict(list)
        for r in records("proxy_spectra.csv"):
            if r["grid"] == "native":
                cases[r["P"], r["a"], r["proxy"]].append(r)
        self.assertEqual(len(cases), 12)
        for v in cases.values():
            self.assertEqual(len(v), 300)
            self.assertAlmostEqual(
                float(v[-1]["omega"]), 1.05 * float(v[-1]["omega_max"]), places=10
            )
        self.assertLess(
            max(
                float(r["abs_quadrature_change_pp"])
                for r in records("proxy_summary.csv")
            ),
            6e-6,
        )


class Arithmetic(unittest.TestCase):
    def test_unicode_and_subscripts(self):
        for text, n in [(JOHN, 3627), (COLOSSIANS, 6666)]:
            for form in ("NFD", "NFC"):
                rows = list(word_rows("", "", normalize(form, text)))
                self.assertEqual(sum(x["value_count_subscript"] for x in rows), n)
                self.assertEqual(sum(x["value_omit_subscript"] for x in rows), n - 10)

    def test_proposed_mapping(self):
        data = records("text_relations.csv")
        self.assertEqual(sum(bool(x["assumed_row_count_Ps_s"]) for x in data), 1)
        self.assertEqual(
            {int(x["gap"]) for x in data if x["spelling"] == "SBLGNT"}, {338}
        )
        self.assertEqual(
            {int(x["gap"]) for x in data if "omit nu" in x["spelling"]}, {288}
        )
        self.assertEqual(triangular_index(37 * 73), 73)
        self.assertEqual(triangle(112) - triangle(73), 39 * 93)
        self.assertIsNone(triangular_index(6318))
        self.assertEqual(6666 - sum(range(113)), 2 * 13**2)

    def test_retrospective_expression(self):
        diff = 73 - 37
        correction = 999 + 137 + diff - 1080 + 731
        self.assertEqual((diff, correction), (36, 823))
        self.assertEqual(
            137 + D(diff) / 1000 - D(correction) / 10**9, D("137.035999177")
        )


if __name__ == "__main__":
    unittest.main()
