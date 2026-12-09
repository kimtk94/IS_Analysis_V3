import csv
import importlib
import json
import tempfile
import unittest
from pathlib import Path

m = importlib.import_module("scripts.is.is_eas_proteome_screen")


class EasProteomeScreenTest(unittest.TestCase):
    def test_selftest(self):
        m.selftest()

    def test_combine_matrix(self):
        fields = ["platform", "assay_id", "mr_beta", "mr_p", "bh_q_conservative_full_family"]
        data = {"eas_ais": [("Olink", "A", "0.2", "1e-6", "0.01"), ("Olink", "B", "0.1", "0.3", "0.9")],
                "eas_svs": [("Olink", "A", "0.3", "1e-3", "0.2"), ("Olink", "B", "-0.4", "1e-5", "0.04")],
                "eur_ais": [("Olink", "A", "0.1", "0.01", "0.5"), ("Olink", "B", "", "", "")]}
        with tempfile.TemporaryDirectory() as d:
            root = Path(d) / "in"
            for key, rows in data.items():
                (root / key).mkdir(parents=True)
                with (root / key / f"{key}_assays.tsv").open("w", newline="") as f:
                    w = csv.writer(f, delimiter="\t")
                    w.writerow(fields)
                    w.writerows(rows)
            res = m.combine(root, Path(d) / "out")
            self.assertEqual(res["hits_any_eas_bh05"], 2)
            a = {r["assay_id"]: r for r in res["matrix"]}
            self.assertTrue(a["A"]["eur_same_direction"])
            self.assertIsNone(a["B"]["eur_same_direction"])
            json.loads((Path(d) / "out" / "combined.json").read_text())

    def test_outcome_registry(self):
        self.assertEqual({v["accession"] for v in m.OUTCOMES.values()},
                         {f"GCST9010454{i}" for i in (0, 5, 6, 7, 8)})
        self.assertEqual(m.OUTCOMES["eas_ais"]["accession"], m.gate.SOURCES["EAS"]["accession"])


if __name__ == "__main__":
    unittest.main()
