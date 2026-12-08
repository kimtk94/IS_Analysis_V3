import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts" / "is_ch1"))
import source_discovery as sd  # noqa: E402

FIX = ROOT / "tests" / "fixtures" / "is_ch1"


class FakeResponse:
    def __init__(self, url, body, status=200):
        self.url, self.status, self._b = url, status, body
        self.headers = {"Content-Length": str(len(body))}
        self._pos = 0

    def geturl(self):
        return self.url

    def read(self, n=-1):
        n = len(self._b) - self._pos if n < 0 else n
        out = self._b[self._pos:self._pos + min(n, 7)]  # deliberately short reads
        self._pos += len(out)
        return out

    def close(self):
        pass


def fake_opener(files):
    def _open(request, timeout=None):
        url = request.full_url
        if url not in files:
            raise OSError("404 " + url)
        return FakeResponse(url, files[url])
    return _open


class SourceDiscoveryTests(unittest.TestCase):
    def test_file_probe_reads_header_from_gzip(self):
        url = "https://x.example/s.tsv.gz"
        r = sd.probe_file(url, fake_opener({url: (FIX / "mini_sumstats.tsv.gz").read_bytes()}))
        self.assertEqual(r["header"][0], "chromosome")
        self.assertEqual(len(r["example_rows"]), 2)
        self.assertEqual(r["missing_core"], [])
        self.assertEqual(r["resolved_columns"]["se"], "standard_error")

    def test_index_filters_and_resolves_links(self):
        url = "https://csg.example/willer/ancestry/"
        r = sd.probe_index(url, "(?i)LDL", fake_opener({url: (FIX / "index.html").read_bytes()}))
        hrefs = [m["href"] for m in r["matches"]]
        self.assertEqual(r["n_links"], 3)
        self.assertEqual(hrefs, [url + "LDL_INV_EAS_HRC_1KGP3_others_ALL.meta.singlevar.results.gz",
                                 "https://csg.example/willer/LDL_INV_EUR_HRC_1KGP3_others_ALL.meta.singlevar.results.gz"])

    def test_errors_are_recorded_not_raised(self):
        src = [{"source_id": "a", "role": "exposure", "ancestry": "EAS", "trait": "LDL", "kind": "file",
                "url": "https://missing.example/a.gz", "bbj_overlap": "", "ukb_overlap": "", "pattern": ""}]
        rep = sd.run(src, fake_opener({}))
        self.assertEqual(rep[0]["status"], "error")

    def test_config_rows_are_complete(self):
        rows = list(sd.read_tsv(ROOT / "config" / "is_ch1" / "sources.tsv"))
        self.assertEqual(sum(r["role"] == "outcome" for r in rows), 8)
        for r in rows:
            self.assertIn(r["kind"], {"file", "index"})
            self.assertTrue(r["url"].startswith("https://"))


if __name__ == "__main__":
    unittest.main()
