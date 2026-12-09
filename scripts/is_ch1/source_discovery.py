#!/usr/bin/env python3
"""IS chapter 1 (risk factor -> stroke subtype MR, EAS vs EUR): public source discovery.

For each row of ``config/is_ch1/sources.tsv``:
  * ``file``  -> open with a byte cap, record HTTP status and Content-Length, and
                 read the header plus two data lines (gzip/bgzip) without
                 downloading the whole file.
  * ``index`` -> fetch the page (capped), list links whose text or href match
                 ``pattern``, so exact file names can be pinned in the manifest.
Nothing is written except the JSON report; no summary statistics are stored.
Run in GitHub Actions (EBI, CKDGen, BBJ, GLGC hosts are not reachable from
every environment).
"""
from __future__ import annotations

import argparse
import gzip
import io
import json
import re
import sys
import urllib.parse
import urllib.request
from html.parser import HTMLParser
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from genepi.columns import resolve  # noqa: E402
from genepi.download import CapExceeded, open_bounded  # noqa: E402
from genepi.tsvio import read_tsv  # noqa: E402

PEEK_BYTES = 4 << 20       # enough compressed bytes for a header and two rows
PAGE_BYTES = 4 << 20


class _Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links, self._href, self._text = [], None, []

    def handle_starttag(self, tag, attrs):
        if tag == "a":
            self._href, self._text = dict(attrs).get("href"), []

    def handle_data(self, data):
        if self._href is not None:
            self._text.append(data)

    def handle_endtag(self, tag):
        if tag == "a" and self._href is not None:
            self.links.append((self._href, " ".join("".join(self._text).split())))
            self._href = None


def read_up_to(meter, n: int) -> bytes:
    """Read up to ``n`` bytes; a raw stream may return short chunks."""
    buf = bytearray()
    while len(buf) < n:
        chunk = meter.read(min(1 << 20, n - len(buf)))
        if not chunk:
            break
        buf += chunk
    return bytes(buf)


def peek_lines(raw: bytes, n: int = 3) -> list[str]:
    """Return the first ``n`` lines of a possibly gzip/bgzip-compressed prefix."""
    stream = io.BytesIO(raw)
    if raw[:2] == b"\x1f\x8b":
        stream = gzip.GzipFile(fileobj=stream)
    out = []
    try:
        for line in stream:
            out.append(line.decode("utf-8", "replace").rstrip("\r\n"))
            if len(out) >= n:
                break
    except (EOFError, OSError):
        pass  # truncated prefix: keep whatever decoded
    return out


def probe_file(url: str, opener=urllib.request.urlopen) -> dict:
    resp, meter, rec = open_bounded(url, limit=1 << 40, opener=opener, allow_redirect=True)
    try:
        raw = read_up_to(meter, PEEK_BYTES)
    finally:
        resp.close()
    lines = peek_lines(raw)
    header = re.split(r"\t| +|,", lines[0].strip()) if lines else []
    cols = resolve(header) if header else {}
    return {"http_status": rec.http_status, "content_length": rec.content_length,
            "header": header, "example_rows": lines[1:],
            "resolved_columns": {k: v for k, v in cols.items() if v},
            "missing_core": [k for k in ("chr", "pos", "effect_allele", "other_allele", "beta", "se")
                             if not cols.get(k)]}


def probe_index(url: str, pattern: str, opener=urllib.request.urlopen) -> dict:
    resp, meter, rec = open_bounded(url, limit=PAGE_BYTES, opener=opener, allow_redirect=True)
    try:
        html = read_up_to(meter, PAGE_BYTES).decode("utf-8", "replace")
    finally:
        resp.close()
    parser = _Links()
    parser.feed(html)
    rx = re.compile(pattern) if pattern else None
    hits = []
    for href, text in parser.links:
        if rx is None or rx.search(href) or rx.search(text):
            hits.append({"href": urllib.parse.urljoin(url, href), "text": text})
    return {"http_status": rec.http_status, "n_links": len(parser.links), "matches": hits[:400]}


def run(sources: list[dict], opener=urllib.request.urlopen) -> list[dict]:
    report = []
    for s in sources:
        entry = {k: s[k] for k in ("source_id", "role", "ancestry", "trait", "kind", "url",
                                   "bbj_overlap", "ukb_overlap")}
        try:
            entry.update(probe_index(s["url"], s.get("pattern", ""), opener) if s["kind"] == "index"
                         else probe_file(s["url"], opener))
            entry["status"] = "ok"
        except (OSError, ValueError, CapExceeded) as exc:
            entry.update(status="error", error=f"{type(exc).__name__}: {str(exc)[:300]}")
        report.append(entry)
        print(f"{entry['source_id']}: {entry['status']}", flush=True)
    return report


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--sources", type=Path, default=Path("config/is_ch1/sources.tsv"))
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--only", help="comma-separated source_id subset")
    a = ap.parse_args(argv)
    sources = list(read_tsv(a.sources))
    if a.only:
        keep = set(a.only.split(","))
        sources = [s for s in sources if s["source_id"] in keep]
    report = run(sources)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(report, indent=2) + "\n")
    bad = [r["source_id"] for r in report if r["status"] != "ok"]
    print(json.dumps({"n": len(report), "errors": bad}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
