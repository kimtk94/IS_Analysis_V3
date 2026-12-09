import importlib
import json
import tempfile
import unittest
from pathlib import Path

m = importlib.import_module("scripts.is.prepare_is_proteome_coloc")
FIX = Path(__file__).resolve().parent / "fixtures" / "is_proteome"


class SelectTest(unittest.TestCase):
    def test_select_hits_and_manifest(self):
        with tempfile.TemporaryDirectory() as d:
            rows, sub, meta = m.select(FIX, FIX / "manifest.tsv", Path(d))
            self.assertEqual([r["gene_symbol"] for r in rows], ["FGF5", "NOTUKB"])
            self.assertEqual(rows[0]["outcomes_bh05"], "eas_ais;eas_svs")
            self.assertEqual(meta["not_in_ukb_ppp"], ["NOTUKB"])
            self.assertEqual({r["protein_id"] for r in sub}, {"P12034"})
            self.assertEqual(meta["manifest_ancestry"], {"EUR": 1, "EAS": 1})

    def test_positive_controls_added(self):
        with tempfile.TemporaryDirectory() as d:
            rows, _, _ = m.select(FIX, FIX / "manifest.tsv", Path(d), controls=True)
            self.assertIn("MMP12", [r["gene_symbol"] for r in rows])
            self.assertNotIn("F11", [r["gene_symbol"] for r in rows])


    def test_forced_gene_with_hold_status(self):
        with tempfile.TemporaryDirectory() as d:
            rows, _, _ = m.select(FIX, FIX / "manifest.tsv", Path(d), genes=["MMP12", "F11"])
            names = [r["gene_symbol"] for r in rows]
            self.assertIn("MMP12", names)
            self.assertNotIn("F11", names)  # no sentinel in fixture


class MemberTest(unittest.TestCase):
    def test_member_prefixes(self):
        import io, tarfile
        buf = io.BytesIO()
        with tarfile.open(fileobj=buf, mode="w") as tf:
            for name in ("X/discovery_chr1_A.gz", "X/discovery_chr11_A.gz", "Y/chr4_B.gz",
                         "Z/EAS_chr12_ALDH2.gz", "Z/ALDH2_chr2.regenie.gz"):
                info = tarfile.TarInfo(name)
                tf.addfile(info, io.BytesIO(b""))
        buf.seek(0)
        with tarfile.open(fileobj=buf) as tf:
            self.assertEqual(m.chromosome_member(tf, "1").name, "X/discovery_chr1_A.gz")
            self.assertEqual(m.chromosome_member(tf, "4").name, "Y/chr4_B.gz")
            self.assertEqual(m.chromosome_member(tf, "12").name, "Z/EAS_chr12_ALDH2.gz")
            self.assertEqual(m.chromosome_member(tf, "2").name, "Z/ALDH2_chr2.regenie.gz")


class CaseFractionTest(unittest.TestCase):
    def test_parse(self):
        c, k, f = m.case_fraction("17,413 East Asian ancestry ischemic stroke cases, 255,000 East Asian ancestry controls")
        self.assertEqual((c, k), (17413, 255000))
        self.assertAlmostEqual(f, 17413 / 272413)
        with self.assertRaises(ValueError):
            m.case_fraction("unknown")

    def test_fractions_v2_and_fallback(self):
        with tempfile.TemporaryDirectory() as d:
            a = Path(d) / "a.json"
            a.write_text(json.dumps({"initial_sample_size": "100 cases, 900 controls"}))
            tokens = m.case_fractions({"eas_ais": a, "eur_ais": Path(d) / "missing.json"})
            self.assertEqual(tokens, "eas_ais=0.100000 eur_ais=0.100000")


class MatchTest(unittest.TestCase):
    def locus(self, a0, a1, af):
        return {"chr37": "1", "pos37": 10, "allele0_pqtl_hg37": a0, "allele1_pqtl_hg37": a1,
                "a1freq_pqtl": af, "maf_pqtl": min(af, 1 - af), "n_pqtl": 900, "beta_pqtl": .3,
                "se_pqtl": .05, "p_pqtl": 1e-9, "variant_id_grch38": "v", "pos38": 11}

    def out(self, ea, oa, eaf, beta=.1):
        return {("1", 10): [{"effect_allele": ea, "other_allele": oa, "effect_allele_frequency": str(eaf),
                             "beta": str(beta), "standard_error": "0.02", "p_value": "1e-6"}]}

    def test_swapped_orients_to_allele1(self):
        rows, r = m.coloc_rows("G", "a", "EAS", "eas_ais", [self.locus("A", "G", .3)], self.out("A", "G", .7))
        self.assertEqual(rows[0]["harmonization"], "swapped")
        self.assertAlmostEqual(rows[0]["beta_outcome_aligned"], -.1)
        self.assertAlmostEqual(rows[0]["eaf_outcome_aligned"], .3)

    def test_palindrome_needs_frequency(self):
        rows, r = m.coloc_rows("G", "a", "EAS", "eas_ais", [self.locus("A", "T", .5)], self.out("T", "A", .5))
        self.assertEqual(rows, [])
        self.assertEqual(r, {"no_unique_harmonised_match": 1})
        rows, _ = m.coloc_rows("G", "a", "EAS", "eas_ais", [self.locus("A", "T", .1)], self.out("T", "A", .1))
        self.assertEqual(rows[0]["harmonization"], "palindrome_freq_keep")
        rows, _ = m.coloc_rows("G", "a", "EAS", "eas_ais", [self.locus("A", "T", .1)], self.out("A", "T", .9))
        self.assertEqual(rows[0]["harmonization"], "palindrome_freq_flip")
        self.assertAlmostEqual(rows[0]["beta_outcome_aligned"], -.1)


if __name__ == "__main__":
    unittest.main()
