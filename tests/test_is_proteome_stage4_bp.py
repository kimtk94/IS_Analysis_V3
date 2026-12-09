import csv
import gzip
import importlib
import json
import random
import tempfile
import unittest
from pathlib import Path

m = importlib.import_module("scripts.is.is_proteome_stage4_bp")


class Stage4Test(unittest.TestCase):
    def test_shared_signal_and_mediation(self):
        rng = random.Random(7)
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            n = 120
            pos = [81_000_000 + 1000 * i for i in range(n)]
            causal = 60
            pq_rows, sbp, ais = [], [], []
            for i, p in enumerate(pos):
                eaf = 0.2 + 0.5 * rng.random()
                bx = 0.4 if i == causal else rng.gauss(0, 0.01)
                pq_rows.append({"chr37": "4", "pos37": p, "allele1_pqtl": "A", "allele0_pqtl": "G",
                                "a1freq_pqtl": eaf, "beta_pqtl": bx, "se_pqtl": 0.03,
                                "p_pqtl": 1e-30 if i == causal else 0.5, "n_pqtl": 1000, "snp": f"4:{p}"})
                # SBP file uses BBJ layout with swapped alleles (ALT=G)
                bs = 0.08 if i == causal else rng.gauss(0, 0.003)
                sbp.append(f"rs{i} 4 {p} A G {1 - eaf:.3f} 0.9 {-bs:.5f} 0.005 {1e-40 if i == causal else 0.5} 30 136000")
                ba = 0.04 if i == causal else rng.gauss(0, 0.004)
                ais.append(f"4\t{p}\tA\tG\t{ba:.5f}\t0.006\t{1e-12 if i == causal else 0.5}\t{eaf:.3f}")
            # genome-wide SBP instruments elsewhere, with proportional AIS effects
            for j in range(10):
                p = 10_000_000 * (j + 1)
                bs = 0.05 + 0.01 * j
                sbp.append(f"rsx{j} 1 {p} C T 0.3 0.9 {bs:.5f} 0.005 1e-20 20 136000")
                ais.append(f"1\t{p}\tT\tC\t{0.5 * bs:.5f}\t0.006\t1e-6\t0.3")
            with gzip.open(d / "pq.tsv.gz", "wt", newline="") as fh:
                w = csv.DictWriter(fh, list(pq_rows[0]), delimiter="\t")
                w.writeheader(); w.writerows(pq_rows)
            (d / "sbp.txt").write_text("SNP CHR POS REF ALT Frq Rsq BETA SE P LOG10P N\n" + "\n".join(sbp) + "\n")
            with gzip.open(d / "ais.tsv.gz", "wt") as fh:
                fh.write("chromosome\tbase_pair_location\teffect_allele\tother_allele\tbeta\tstandard_error\tp_value\teffect_allele_frequency\n")
                fh.write("\n".join(ais) + "\n")
            res = m.run(d / "pq.tsv.gz", d / "sbp.txt", d / "ais.tsv.gz", f"4:{pos[causal]}",
                        (0.1, 0.02), d / "out")
            self.assertGreater(res["fgf5_sbp_coloc"]["PP.H4"], 0.9)
            self.assertAlmostEqual(res["fgf5_to_sbp"]["beta_sd_sbp_per_sd_fgf5"], 0.2, places=6)
            self.assertAlmostEqual(res["sbp_to_ais"]["beta"], 0.5, places=3)
            self.assertAlmostEqual(res["mediation"]["proportion_mediated"], 1.0, places=2)
            json.loads((d / "out" / "IS_PROTEOME_STAGE4_FGF5_BP.json").read_text())

    def test_prune(self):
        rows = [{"chr": "1", "pos": 100, "p": 1e-9}, {"chr": "1", "pos": 500_000, "p": 1e-10},
                {"chr": "1", "pos": 2_000_000, "p": 1e-8}]
        self.assertEqual([r["pos"] for r in m.prune(rows)], [500_000, 2_000_000])

    def test_pheweb_tab_layout_with_empty_fields(self):
        with tempfile.TemporaryDirectory() as d:
            f = Path(d) / "SBP.gz"
            with gzip.open(f, "wt") as fh:
                fh.write("chrom\tpos\tref\talt\trsids\tnearest_genes\tpval\tbeta\tsebeta\taf\n")
                fh.write("4\t81182554\tG\tA\t\t\t1e-12\t0.03\t0.004\t0.21\n")
            rows = list(m.read_sumstats(f, lambda r: True))
        self.assertEqual(len(rows), 1)
        r = rows[0]
        self.assertEqual((r["chr"], r["pos"], r["ea"], r["oa"]), ("4", 81182554, "A", "G"))
        self.assertAlmostEqual(r["se"], 0.004)
        self.assertAlmostEqual(r["eaf"], 0.21)


if __name__ == "__main__":
    unittest.main()
