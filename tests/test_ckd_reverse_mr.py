import json
import shutil
import sys
import tarfile
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import ckd_reverse_mr as rmr  # noqa: E402

FIX = ROOT / "tests" / "fixtures" / "ckd_reverse_mr"


class ReverseMRTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp)

    def instruments(self):
        out = self.tmp / "inst.tsv"
        self.assertEqual(rmr.main(["instruments", "--egfr", str(FIX / "egfr.tbl"), "--out", str(out)]), 0)
        return out

    def archive(self):
        tar_path = self.tmp / "TEST_P00000_OID0_v1_Panel.tar"
        with tarfile.open(tar_path, "w") as tar:
            for c in (1, 2, 3):
                tar.add(FIX / f"discovery_chr{c}_TEST.txt", arcname=f"TEST/discovery_chr{c}_TEST.txt")
        return tar_path

    def test_instrument_selection(self):
        out = self.instruments()
        rows = list(rmr.read_tsv(out))
        # rs2 pruned by rs1 (500 kb), rs5 not GWS, rs6 in MHC
        self.assertEqual([r["snp"] for r in rows], ["rs1", "rs3", "rs4", "rs7"])
        self.assertEqual(rows[0]["effect_allele"], "A")
        s = json.loads(out.with_suffix(".summary.json").read_text())
        self.assertEqual((s["gws"], s["mhc_removed"], s["instruments"]), (6, 1, 4))

    def test_lookup_harmonizes_and_ivw(self):
        inst, tar_path, out = self.instruments(), self.archive(), self.tmp / "res"
        rmr.main(["lookup", "--instruments", str(inst), "--archive", str(tar_path), "--out", str(out)])
        s = json.loads((out / "TEST_reverse_mr_summary.json").read_text())
        rows = {r["SNP"]: r for r in rmr.read_tsv(out / "TEST_reverse_mr_harmonized.tsv")}
        # rs1 exposure A/G, outcome ALLELE1 A -> direct
        self.assertEqual(rows["rs1"]["harmonize_status"], "direct")
        self.assertAlmostEqual(float(rows["rs1"]["beta.outcome"]), -0.20)
        # rs3 exposure T/C; outcome effect C -> swapped, beta flipped
        self.assertEqual(rows["rs3"]["harmonize_status"], "swapped")
        self.assertAlmostEqual(float(rows["rs3"]["beta.outcome"]), 0.18)
        # rs4 A/T palindrome, EAF 0.10 both -> resolved by frequency
        self.assertEqual(rows["rs4"]["harmonize_status"], "palindrome_freq_keep")
        # rs7 exposure C/A, outcome effect C -> direct
        self.assertEqual(s["n_snps"], 4)
        self.assertAlmostEqual(s["ivw_fe_beta"], 20.0, places=6)  # every ratio is exactly 20
        self.assertAlmostEqual(s["cochran_q"], 0.0, places=6)
        self.assertNotIn("warning", s)

    def test_cis_exclusion(self):
        inst, tar_path, out = self.instruments(), self.archive(), self.tmp / "res"
        rmr.main(["lookup", "--instruments", str(inst), "--archive", str(tar_path),
                  "--exclude", "chr1:500000-1200000", "--out", str(out)])
        s = json.loads((out / "TEST_reverse_mr_summary.json").read_text())
        self.assertEqual((s["cis_excluded"], s["n_snps"]), (1, 3))


    def test_stanzick_header_prefers_gc_columns(self):
        lines = iter([
            "MarkerName\tAllele1\tAllele2\tn\tFreq1\tEffect\tStdErr\tP.value\tDirection\tmac\tchr\tpos\tP.value.GC\tStdErr.GC\tRSID\n",
            "1:1000:A_G\ta\tg\t800000\t0.3\t-0.01\t0.001\t1e-23\t--\t1\t1\t1000\t1e-9\t0.0016\trs1\n",
            "1:5000000:C_T\tc\tt\t800000\t0.3\t-0.01\t0.001\t1e-10\t--\t1\t1\t5000000\t1e-7\t0.002\trs2\n",
        ])
        kept, counts = rmr.select_instruments(lines)
        self.assertEqual([r["snp"] for r in kept], ["rs1"])  # rs2 fails on GC P
        self.assertAlmostEqual(kept[0]["se"], 0.0016)
        self.assertEqual((kept[0]["effect_allele"], kept[0]["other_allele"]), ("A", "G"))


if __name__ == "__main__":
    unittest.main()
