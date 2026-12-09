import json
import math
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts" / "is_ch1"))
import replicate_locus as rl  # noqa: E402

FIX = ROOT / "tests" / "fixtures" / "is_ch1"
TARGETS = ROOT / "config" / "is_ch1" / "replication_targets.tsv"


class ReplicateLocusTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp)
        self.target = rl.load_target(TARGETS, "trackb_rs2767060_las")

    def test_power_monotone_and_cases(self):
        b, eaf = float(self.target["beta_discovery"]), float(self.target["eaf_discovery"])
        n_full = rl.cases_needed(b, eaf)
        n_shrunk = rl.cases_needed(0.6 * b, eaf)
        self.assertLess(n_full, n_shrunk)
        se = rl.expected_se(n_full, 4 * n_full, eaf)
        self.assertGreaterEqual(rl.power(b, se), 0.8)
        self.assertLess(rl.power(b, rl.expected_se(n_full - 1, 4 * (n_full - 1), eaf)), 0.8)

    def test_found_with_allele_swap(self):
        out = self.tmp / "rep.json"
        rl.main(["--targets", str(TARGETS), "replicate", "--input",
                 str(FIX / "replication_region_b37.tsv"), "--build", "37",
                 "--n-cases", "1000", "--n-controls", "4000", "--out", str(out)])
        res = json.loads(out.read_text())
        self.assertEqual(res["status"], "found")
        # file reports C vs T with beta -0.25; discovery effect allele is T -> +0.25
        self.assertAlmostEqual(math.log(res["replication_or"]), 0.25, places=6)
        self.assertAlmostEqual(res["replication_eaf"], 0.06, places=6)
        self.assertTrue(res["same_direction"])
        self.assertTrue(res["replicated"])
        self.assertLess(res["meta_p"], res["discovery_p"])
        self.assertIn("power_shrunk_or", res)

    def test_wrong_build_not_found(self):
        res = rl.evaluate(self.target, None, None, None)
        self.assertEqual(res["status"], "target_not_found")
        fh = open(FIX / "replication_region_b37.tsv")
        with fh:
            self.assertIsNone(rl.find_target(iter(fh), self.target, "38", {}))


if __name__ == "__main__":
    unittest.main()
