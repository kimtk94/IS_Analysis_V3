import csv
import gzip
import importlib
import math
import tempfile
import unittest
from pathlib import Path

m = importlib.import_module("scripts.is.is_proteome_stage3_mr")
COLS = ["snp", "p_pqtl", "beta_pqtl", "se_pqtl", "n_pqtl", "beta_outcome_aligned", "se_outcome"]


def write(path, rows):
    with gzip.open(path, "wt", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(COLS)
        w.writerows(rows)


class Stage3Test(unittest.TestCase):
    def test_lead_wald_steiger_and_tier(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            (d / "in").mkdir()
            write(d / "in" / "EAS__eas_ais__FGF5__a.tsv.gz",
                  [["s1", "1e-20", "0.5", "0.05", "1000", "0.05", "0.01"],
                   ["s2", "1e-3", "0.2", "0.06", "1000", "0.01", "0.01"]])
            write(d / "in" / "EAS__eas_ais__WEAK__a.tsv.gz",
                  [["s1", "1e-4", "0.2", "0.05", "1000", "0.05", "0.01"]])
            (d / "coloc.tsv").write_text("locus\tp12\tPP.H4\tH4_over_H3H4\n"
                                         "EAS__eas_ais__FGF5__a\t5e-06\t0.95\t0.99\n")
            rows = m.run(d / "in", {"eas_ais": 250000}, d / "coloc.tsv", d / "out")
            r = {x["gene_symbol"]: x for x in rows}
            self.assertEqual(r["FGF5"]["lead_snp"], "s1")
            self.assertAlmostEqual(r["FGF5"]["wald_beta"], 0.1)
            self.assertAlmostEqual(r["FGF5"]["F"], 100)
            self.assertTrue(r["FGF5"]["steiger_direction_ok"])
            self.assertEqual(r["FGF5"]["evidence"], "tier1_mr_coloc_steiger")
            self.assertEqual(r["WEAK"]["evidence"], "weak_instrument")
            self.assertTrue((d / "out" / "IS_PROTEOME_STAGE3_MR.tsv").is_file())

    def test_steiger_reverse(self):
        rx, ry, z = m.steiger(0.01, 0.01, 1000, 0.5, 0.01, 1000)
        self.assertLess(z, 0)
        self.assertTrue(0 < rx < ry < 1)


if __name__ == "__main__":
    unittest.main()
