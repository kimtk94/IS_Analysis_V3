import gzip
import shutil
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts" / "is_ch1"))
import mr_pipeline as mp  # noqa: E402

FIX = ROOT / "tests" / "fixtures" / "is_ch1"
CONFIG = ("exposure_id\tancestry\ttrait\turl\tzip_member\tcolumns\toverlap_note\n"
          "ldl_eas\tEAS\tLDL\tx\t\t\t\n"
          "ldl_eur\tEUR\tLDL\tx\t\t\t\n"
          "sbp_eur\tEUR\tSBP\tx\t\teffect_allele=alt;other_allele=ref;beta=beta_EUR;se=se_EUR;"
          "log10p=neglog10_pval_EUR;eaf=af_EUR\t\n"
          "sbp_eas\tEAS\tSBP\tx\t*SBP*\t\t\n")


class PipelineTests(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp)
        self.cfg = self.tmp / "exposures.tsv"
        self.cfg.write_text(CONFIG)

    def run_inst(self, eid, path):
        out = self.tmp / f"{eid}.tsv"
        self.assertEqual(mp.main(["--config", str(self.cfg), "instruments", "--exposure-id", eid,
                                  "--input", str(path), "--out", str(out)]), 0)
        return out

    def test_glgc_style_selection(self):
        rows = list(mp.read_tsv(self.run_inst("ldl_eas", FIX / "ldl_eas.tsv")))
        # rs2 not GWS, rs4 MHC
        self.assertEqual([r["snp"] for r in rows], ["rs1", "rs3", "rs5"])
        self.assertEqual((rows[0]["effect_allele"], rows[0]["other_allele"]), ("A", "G"))

    def test_panukb_log10p_and_overrides(self):
        rows = list(mp.read_tsv(self.run_inst("sbp_eur", FIX / "sbp_eur.tsv")))
        self.assertEqual([r["snp"] for r in rows], ["1:1000000", "2:5000000"])

    def test_zip_with_gz_member(self):
        z = self.tmp / "bbj.zip"
        with zipfile.ZipFile(z, "w") as zf:
            zf.writestr("readme.pdf", b"x")
            zf.writestr("BBJ.SBP.autosome.txt.gz", gzip.compress((FIX / "ldl_eas.tsv").read_bytes()))
        rows = list(mp.read_tsv(self.run_inst("sbp_eas", z)))
        self.assertEqual(len(rows), 3)

    def test_lookup_ancestry_match_and_mr(self):
        eas = self.run_inst("ldl_eas", FIX / "ldl_eas.tsv")
        eur_src = self.tmp / "ldl_eur.tsv"
        shutil.copy(FIX / "ldl_eas.tsv", eur_src)
        eur = self.run_inst("ldl_eur", eur_src)
        h1, h2 = self.tmp / "h1.tsv", self.tmp / "h2.tsv"
        mp.main(["--config", str(self.cfg), "lookup", "--instruments", str(eas), str(eur),
                 "--outcome", str(FIX / "gigastroke_eas_las.tsv"), "--outcome-id", "gigastroke_eas_las",
                 "--out", str(h1)])
        mp.main(["--config", str(self.cfg), "lookup", "--instruments", str(eas), str(eur),
                 "--outcome", str(FIX / "gigastroke_eur_las.tsv"), "--outcome-id", "gigastroke_eur_las",
                 "--out", str(h2)])
        r1 = list(mp.read_tsv(h1))
        self.assertEqual({r["exposure"] for r in r1}, {"ldl_eas"})  # EAS outcome only gets EAS exposure
        st = {r["SNP"]: r for r in r1}
        self.assertEqual(st["rs1"]["harmonize_status"], "direct")
        self.assertEqual(st["rs3"]["harmonize_status"], "swapped")
        self.assertAlmostEqual(float(st["rs3"]["beta.outcome"]), -0.024)
        self.assertEqual(st["rs5"]["harmonize_status"], "direct")
        out = self.tmp / "mr"
        mp.main(["--config", str(self.cfg), "mr", "--harmonized", str(h1), str(h2), "--out", str(out)])
        est = {r["exposure"]: r for r in mp.read_tsv(out / "ivw_estimates.tsv")}
        # ratios 0.3, 0.3, 0.3 -> IVW 0.3, Q 0
        self.assertAlmostEqual(float(est["ldl_eas"]["beta"]), 0.3, places=6)
        self.assertAlmostEqual(float(est["ldl_eas"]["q"]), 0.0, places=6)
        diffs = list(mp.read_tsv(out / "eas_minus_eur.tsv"))
        self.assertEqual(len(diffs), 1)
        self.assertAlmostEqual(float(diffs[0]["diff"]), 0.0, places=9)
        self.assertEqual(diffs[0]["subtype"], "LAS")


    def test_gws_out_and_apply_clump(self):
        out, gws = self.tmp / "i.tsv", self.tmp / "g.tsv"
        mp.main(["--config", str(self.cfg), "instruments", "--exposure-id", "ldl_eas",
                 "--input", str(FIX / "ldl_eas.tsv"), "--out", str(out), "--gws-out", str(gws)])
        rows = list(mp.read_tsv(gws))
        self.assertEqual([r["snp"] for r in rows], ["1:1000000", "2:5000000", "3:7000000"])
        clumped = self.tmp / "x.clumped"
        clumped.write_text(" CHR F SNP BP P TOTAL NSIG S05 S01 S001 S0001 SP2\n"
                           "   1 1 1:1000000 1000000 1e-23 0 0 0 0 0 0 NONE\n"
                           "   3 1 3:7000000 7000000 2e-9 0 0 0 0 0 0 NONE\n\n")
        inst = self.tmp / "c.tsv"
        self.assertEqual(mp.main(["--config", str(self.cfg), "apply-clump", "--gws", str(gws),
                                  "--clumped", str(clumped), "--out", str(inst)]), 0)
        self.assertEqual([r["snp"] for r in mp.read_tsv(inst)], ["1:1000000", "3:7000000"])


if __name__ == "__main__":
    unittest.main()
