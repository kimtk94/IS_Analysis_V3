"""Regression tests for the shared genepi toolkit."""
import gzip
import importlib
import io as stdio
import json
import math
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

from genepi import coloc, columns, download, harmonize, mr, stats, tsvio
from genepi.__main__ import main as cli


class HarmonizeTests(unittest.TestCase):
    def h(self, ex, ox, ey, oy, afx=None, afy=None):
        return harmonize.harmonize_alleles(ex, ox, ey, oy, afx, afy)

    def test_direct_swapped_strand(self):
        self.assertEqual(self.h("G", "A", "G", "A"), ("direct", 1))
        self.assertEqual(self.h("G", "A", "A", "G"), ("swapped", -1))
        self.assertEqual(self.h("G", "A", "C", "T"), ("strand", 1))
        self.assertEqual(self.h("G", "A", "T", "C"), ("strand_swapped", -1))
        self.assertEqual(self.h("G", "A", "G", "C"), ("allele_mismatch", None))
        self.assertEqual(self.h("G", "", "G", "A"), ("missing_allele", None))

    def test_palindromes(self):
        self.assertEqual(self.h("T", "A", "T", "A", "0.1", "0.11"), ("palindrome_freq_keep", 1))
        self.assertEqual(self.h("T", "A", "T", "A", "0.1", "0.89"), ("palindrome_freq_flip", -1))
        self.assertEqual(self.h("T", "A", "T", "A", "0.45", "0.45"), ("palindrome_ambiguous_maf", None))
        self.assertEqual(self.h("T", "A", "T", "A", "0.1", ""), ("palindrome_no_frequency", None))
        self.assertEqual(self.h("T", "A", "C", "G", "0.1", "0.1"), ("palindrome_allele_mismatch", None))

    def test_matches_ckd_stage1_semantics(self):
        spec = importlib.util.spec_from_file_location(
            "ckd1", Path(__file__).resolve().parents[1] / "scripts" / "run_ckd_stage1_mr.py")
        m = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(m)
        cases = [("A", "G", "0.2", "G", "A", "0.2"), ("A", "G", "0.2", "A", "G", "0.8"),
                 ("A", "T", "0.1", "T", "A", "0.89"), ("C", "G", "0.3", "G", "C", "0.31"),
                 ("A", "G", "0.2", "C", "T", "0.2"), ("A", "C", "0.2", "G", "T", "0.2")]
        for ref, alt, af, ea, oa, eaf in cases:
            old = m.harmonize({"ref_allele": ref, "alt_allele": alt, "alt_freq": af},
                              {"effect_allele": ea, "other_allele": oa, "eaf": eaf}, .42, .1)
            self.assertEqual(harmonize.harmonize_alleles(alt, ref, ea, oa, af, eaf), old)


class StatsMRTests(unittest.TestCase):
    def test_bh(self):
        q = stats.bh_adjust([0.01, 0.04, 0.03, None, float("nan")])
        self.assertAlmostEqual(q[0], 0.03)
        self.assertAlmostEqual(q[1], 0.04)
        self.assertAlmostEqual(q[2], 0.04)
        self.assertIsNone(q[3])
        self.assertIsNone(q[4])

    def test_logdiff(self):
        self.assertAlmostEqual(stats.logdiff(math.log(5), math.log(2)), math.log(3))
        with self.assertRaises(ValueError):
            stats.logdiff(1.0, 1.0)

    def test_ivw_and_wald(self):
        x = [{"beta_exposure": 0.2, "beta_outcome": 0.1, "se_outcome": 0.02},
             {"beta_exposure": 0.1, "beta_outcome": 0.05, "se_outcome": 0.01}]
        r = mr.ivw_fixed(x)
        self.assertAlmostEqual(r.beta, 0.5)
        self.assertAlmostEqual(r.q, 0.0)
        self.assertEqual(r.q_df, 1)
        self.assertLess(r.p, 1e-6)
        w = mr.wald_ratio(0.2, 0.1, 0.02)
        self.assertAlmostEqual(w.beta, 0.5)
        self.assertAlmostEqual(w.se, 0.1)
        w2 = mr.wald_ratio(0.2, 0.1, 0.02, se_exposure=0.01, second_order=True)
        self.assertGreater(w2.se, w.se)
        self.assertIsNone(mr.ivw_fixed([]))


class ColocTests(unittest.TestCase):
    BETA1 = [0.02, 0.15, 0.30, 0.12, -0.01, 0.05]
    SE1 = [0.03, 0.03, 0.03, 0.03, 0.03, 0.03]
    BETA2 = [0.01, 0.06, 0.14, 0.05, 0.00, 0.02]
    SE2 = [0.02, 0.02, 0.02, 0.02, 0.02, 0.02]

    def test_posteriors_sum_to_one_and_favour_h4(self):
        r = coloc.coloc_abf(self.BETA1, self.SE1, self.BETA2, self.SE2,
                            coloc.PRIOR_SD_QUANT, coloc.PRIOR_SD_CC)
        self.assertAlmostEqual(sum(r.pp), 1.0, places=12)
        self.assertAlmostEqual(sum(r.snp_pp_h4), 1.0, places=12)
        self.assertGreater(r.pp[4], 0.8)
        self.assertEqual(max(range(6), key=lambda i: r.snp_pp_h4[i]), 2)

    def test_matches_existing_repository_posterior(self):
        ref = importlib.import_module("scripts.is.replay_legacy_15_abf_sufficient")
        l1 = [coloc.log_abf(b, s, 0.15) for b, s in zip(self.BETA1, self.SE1)]
        l2 = [coloc.log_abf(b, s, 0.2) for b, s in zip(self.BETA2, self.SE2)]
        s = (stats.logsumexp(l1), stats.logsumexp(l2),
             stats.logsumexp([a + b for a, b in zip(l1, l2)]))
        for p12 in (1e-6, 1e-5, 1e-4):
            expected = ref.posterior(s, p12)
            got = coloc.combine_abf(l1, l2, p12=p12).pp
            for e, g in zip(expected, got):
                self.assertAlmostEqual(e, g, places=12)

    def test_log_abf_formula(self):
        # Wakefield: 0.5*log(V/(V+W)) + 0.5*z^2*W/(V+W)
        v, w, z = 0.03 ** 2, 0.15 ** 2, 0.3 / 0.03
        expected = 0.5 * math.log(v / (v + w)) + 0.5 * z * z * w / (v + w)
        self.assertAlmostEqual(coloc.log_abf(0.3, 0.03, 0.15), expected, places=12)


class ColumnsIOTests(unittest.TestCase):
    def test_standardize_aliases_and_missing(self):
        header = ["CHROM", "GENPOS", "ALLELE1", "ALLELE0", "BETA", "SE", "P"]
        fields, rows = columns.standardize([dict(zip(header, "1 100 G A 0.1 0.02 0.001".split()))],
                                           header)
        self.assertEqual(fields, list(columns.REQUIRED_DEFAULT))
        self.assertEqual(next(iter(rows))["effect_allele"], "G")
        with self.assertRaisesRegex(ValueError, "se"):
            columns.standardize([], ["chr", "pos", "ea", "oa", "beta", "p"])

    def test_tsv_roundtrip_gzip_and_checkpoint(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "x.tsv.gz"
            tsvio.write_tsv(path, [{"a": "1", "b": "na", "z": "ignored"}], ["a", "b"])
            rows = list(tsvio.read_tsv(path))
            self.assertEqual(rows, [{"a": "1", "b": "na"}])
            self.assertEqual(tsvio.fnum(rows[0]["a"]), 1.0)
            self.assertIsNone(tsvio.fnum(rows[0]["b"]))
            self.assertIsNone(tsvio.fnum("inf"))
            out = tsvio.checkpoint("demo", Path(d) / "cp.json", [path], {"k": 1}, n=3)
            self.assertEqual(out["inputs"][0]["sha256"], tsvio.sha256_file(path))
            self.assertEqual(json.loads((Path(d) / "cp.json").read_text())["n"], 3)


class DownloadTests(unittest.TestCase):
    class Fake(stdio.BytesIO):
        status = 200

        def __init__(self, data, url, length=None):
            super().__init__(data)
            self._url = url
            self.headers = {"Content-Length": str(length if length is not None else len(data))}

        def geturl(self):
            return self._url

    def opener(self, data, served_url=None, length=None):
        return lambda req, timeout: self.Fake(data, served_url or req.full_url, length)

    def test_stream_hash_and_caps(self):
        payload = gzip.compress(b"h\tx\n" + b"r\t1\n" * 10)
        resp, meter, rec = download.open_bounded("https://e.org/a.gz", 10_000,
                                                 opener=self.opener(payload))
        lines = list(download.iter_gzip_lines(meter, rec, 1_000))
        download.finish(meter, rec)
        self.assertEqual(len(lines), 11)
        self.assertEqual(rec.compressed_bytes, len(payload))
        import hashlib
        self.assertEqual(rec.sha256, hashlib.sha256(payload).hexdigest())
        with self.assertRaises(download.CapExceeded):
            download.open_bounded("https://e.org/a.gz", 10, opener=self.opener(payload))
        _, meter, rec = download.open_bounded("https://e.org/a.gz", 10_000,
                                              opener=self.opener(payload))
        with self.assertRaises(download.CapExceeded):
            list(download.iter_gzip_lines(meter, rec, 10))
        with self.assertRaisesRegex(ValueError, "redirect"):
            download.open_bounded("https://e.org/a.gz", 10_000,
                                  opener=self.opener(payload, "https://evil.org/"))


class CLITests(unittest.TestCase):
    def test_coloc_and_ivw_cli(self):
        fields = ["effect_allele_x", "other_allele_x", "eaf_x", "beta_x", "se_x",
                  "effect_allele_y", "other_allele_y", "eaf_y", "beta_y", "se_y"]
        rows = []
        for i, (b1, b2) in enumerate(zip(ColocTests.BETA1, ColocTests.BETA2)):
            flip = i % 2 == 1  # outcome reported on the other allele -> must be re-signed
            rows.append(dict(zip(fields, ["G", "A", "0.3", b1, 0.03,
                                          "A" if flip else "G", "G" if flip else "A",
                                          "0.7" if flip else "0.3", -b2 if flip else b2, 0.02])))
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "pairs.tsv"
            tsvio.write_tsv(path, rows, fields)
            buf = stdio.StringIO()
            with redirect_stdout(buf):
                cli(["coloc-abf", "--input", str(path), "--type1", "quant", "--type2", "cc"])
            got = json.loads(buf.getvalue())
            ref = coloc.coloc_abf(ColocTests.BETA1, ColocTests.SE1, ColocTests.BETA2,
                                  ColocTests.SE2, 0.15, 0.2)
            self.assertAlmostEqual(got["PP.H4"], ref.pp[4], places=12)
            buf = stdio.StringIO()
            with redirect_stdout(buf):
                cli(["mr-ivw", "--input", str(path)])
            self.assertEqual(json.loads(buf.getvalue())["n_snps"], 6)


if __name__ == "__main__":
    unittest.main()
