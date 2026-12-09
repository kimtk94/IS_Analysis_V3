#!/usr/bin/env python3
"""Reverse-direction MR for CKD candidate proteins: kidney function -> plasma protein.

Two steps, because the two data sources live in different places:

``instruments``  (GitHub Actions; CKDGen is public)
    Genome-wide significant EUR eGFRcrea variants (Stanzick 2021), greedy
    distance pruning (default 1 Mb, no LD reference), MHC removed.

``lookup``       (where the UKB-PPP Synapse archives already are, e.g. the
    machine that ran ``download_ckd_stage2_pqtl.py``)
    Finds the instruments in one UKB-PPP protein archive by GRCh37 position
    parsed from the UKB-PPP ``ID`` column, harmonizes alleles with
    ``genepi.harmonize``, and reports IVW (fixed and multiplicative random
    effects) with Cochran's Q.  Variants inside the protein's own cis window can
    be excluded with ``--exclude``.  It also writes a TwoSampleMR-format table
    so that the reported estimates are re-run with the R package
    (``scripts/ckd_reverse_mr_twosamplemr.R``); genepi numbers are a cross-check.

Only summary-level public or consortium data are read; nothing is uploaded.
"""
from __future__ import annotations

import argparse
import gzip
import io
import json
import math
import re
import sys
import tarfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from genepi.columns import ALIASES, resolve  # noqa: E402
from genepi.harmonize import harmonize_alleles, norm_allele  # noqa: E402
from genepi.mr import ivw_fixed  # noqa: E402
from genepi.stats import p_from_z  # noqa: E402
from genepi.tsvio import fnum, read_tsv, write_tsv  # noqa: E402

GWS = 5e-8
MHC = ("6", 25_000_000, 34_000_000)
INSTRUMENT_FIELDS = ["snp", "chr", "pos37", "effect_allele", "other_allele", "eaf",
                     "beta", "se", "p", "n", "f_stat"]
# CKDGen METAL headers use Pos_b37 / MarkerName; extend aliases locally only.
CKDGEN_ALIASES = {**ALIASES,
                  "pos": ALIASES["pos"] + ("pos_b37", "position_b37", "bp_hg19"),
                  "other_allele": ALIASES["other_allele"] + ("allele2",),
                  # Stanzick 2021 ships genomic-control corrected columns; prefer them.
                  "se": ("stderr.gc",) + ALIASES["se"],
                  "p_value": ("p.value.gc", "p.value") + ALIASES["p_value"],
                  "rsid": ("rsid", "rs_id", "markername", "snp")}
TSMR_FIELDS = ["SNP", "chr", "pos37", "beta.exposure", "se.exposure", "effect_allele.exposure",
               "other_allele.exposure", "eaf.exposure", "pval.exposure", "samplesize.exposure",
               "beta.outcome", "se.outcome", "effect_allele.outcome", "other_allele.outcome",
               "eaf.outcome", "pval.outcome", "samplesize.outcome", "harmonize_status",
               "exposure", "outcome"]


def norm_chr(value) -> str:
    s = str(value).strip()
    s = s[3:] if s.lower().startswith("chr") else s
    return "X" if s == "23" else s.upper()


def in_region(chrom: str, pos: int, region) -> bool:
    return region is not None and chrom == region[0] and region[1] <= pos <= region[2]


def parse_region(text: str | None):
    if not text:
        return None
    m = re.fullmatch(r"(?:chr)?(\w+):(\d+)-(\d+)", text.strip())
    if not m:
        raise SystemExit(f"bad region {text!r}; expected chr:start-end (GRCh37)")
    return norm_chr(m.group(1)), int(m.group(2)), int(m.group(3))


def prune(rows: list[dict], window: int) -> list[dict]:
    """Greedy distance pruning by P value (ties broken by chr/pos for determinism)."""
    kept: list[dict] = []
    for r in sorted(rows, key=lambda x: (x["p"], x["chr"], x["pos37"])):
        if all(k["chr"] != r["chr"] or abs(k["pos37"] - r["pos37"]) > window for k in kept):
            kept.append(r)
    return sorted(kept, key=lambda x: (x["chr"].zfill(2), x["pos37"]))


def select_instruments(lines, window: int = 1_000_000, p_max: float = GWS) -> tuple[list[dict], dict]:
    header = next(lines).rstrip("\n").split()
    col = resolve(header, ["chr", "pos", "rsid", "effect_allele", "other_allele", "eaf",
                           "beta", "se", "p_value", "n"], CKDGEN_ALIASES)
    missing = [k for k in ("chr", "pos", "effect_allele", "other_allele", "beta", "se", "p_value")
               if col[k] is None]
    if missing:
        raise SystemExit(f"eGFR file missing columns {missing}; header={header}")
    idx = {k: header.index(v) for k, v in col.items() if v is not None}
    counts = {"rows": 0, "gws": 0, "mhc_removed": 0, "bad": 0}
    hits = []
    for line in lines:
        v = line.split()
        counts["rows"] += 1
        p = fnum(v[idx["p_value"]])
        if p is None or p > p_max:
            continue
        beta, se, pos = fnum(v[idx["beta"]]), fnum(v[idx["se"]]), fnum(v[idx["pos"]])
        if beta is None or se is None or se <= 0 or pos is None:
            counts["bad"] += 1
            continue
        counts["gws"] += 1
        chrom = norm_chr(v[idx["chr"]])
        if in_region(chrom, int(pos), MHC):
            counts["mhc_removed"] += 1
            continue
        hits.append({
            "snp": v[idx["rsid"]] if "rsid" in idx else f"{chrom}:{int(pos)}",
            "chr": chrom, "pos37": int(pos),
            "effect_allele": norm_allele(v[idx["effect_allele"]]),
            "other_allele": norm_allele(v[idx["other_allele"]]),
            "eaf": fnum(v[idx["eaf"]]) if "eaf" in idx else None,
            "beta": beta, "se": se, "p": p,
            "n": fnum(v[idx["n"]]) if "n" in idx else None,
            "f_stat": (beta / se) ** 2,
        })
    kept = prune(hits, window)
    counts.update(instruments=len(kept), window_bp=window, p_max=p_max,
                  mean_f=(sum(r["f_stat"] for r in kept) / len(kept)) if kept else None)
    return kept, counts


def ukbppp_member(tar: tarfile.TarFile, chrom: str):
    pat = re.compile(rf"(^|/)discovery_chr{re.escape(chrom)}_", re.I)
    hits = [m for m in tar.getmembers() if m.isfile() and pat.search(m.name)]
    if len(hits) != 1:
        return None
    raw = tar.extractfile(hits[0])
    binary = gzip.GzipFile(fileobj=raw, mode="rb") if hits[0].name.lower().endswith(".gz") else raw
    return io.TextIOWrapper(binary, encoding="utf-8", errors="replace", newline="")


def lookup_protein(instruments: list[dict], tar_path: Path, exclude=None) -> tuple[list[dict], dict]:
    """Find instruments in a UKB-PPP archive by GRCh37 position in ``ID`` (chr:pos37:A0:A1:...)."""
    want: dict[tuple[str, int], list[dict]] = {}
    for r in instruments:
        want.setdefault((r["chr"], r["pos37"]), []).append(r)
    rows, counts = [], {"instruments": len(instruments), "found": 0, "cis_excluded": 0,
                        "dropped_harmonize": 0, "missing_chromosome": []}
    with tarfile.open(tar_path, "r:*") as tar:
        for chrom in sorted({r["chr"] for r in instruments}, key=lambda c: c.zfill(2)):
            fh = ukbppp_member(tar, chrom)
            if fh is None:
                counts["missing_chromosome"].append(chrom)
                continue
            with fh:
                header = fh.readline().split()
                idx = {k: i for i, k in enumerate(header)}
                for need in ("ID", "ALLELE0", "ALLELE1", "A1FREQ", "N", "BETA", "SE", "LOG10P"):
                    if need not in idx:
                        raise SystemExit(f"{tar_path.name}: missing {need}; header={header}")
                for line in fh:
                    v = line.split()
                    if len(v) < len(header):
                        continue
                    parts = v[idx["ID"]].split(":")
                    if len(parts) < 2 or not parts[1].isdigit():
                        continue
                    for ins in want.get((norm_chr(parts[0]), int(parts[1])), []):
                        status, sign = harmonize_alleles(
                            ins["effect_allele"], ins["other_allele"],
                            v[idx["ALLELE1"]], v[idx["ALLELE0"]], ins["eaf"], v[idx["A1FREQ"]])
                        if sign is None:
                            continue  # multiallelic sites: try the next record at this position
                        counts["found"] += 1
                        if in_region(ins["chr"], ins["pos37"], exclude):
                            counts["cis_excluded"] += 1
                            continue
                        rows.append({
                            "SNP": ins["snp"], "chr": ins["chr"], "pos37": ins["pos37"],
                            "beta.exposure": ins["beta"], "se.exposure": ins["se"],
                            "effect_allele.exposure": ins["effect_allele"],
                            "other_allele.exposure": ins["other_allele"],
                            "eaf.exposure": ins["eaf"], "pval.exposure": ins["p"],
                            "samplesize.exposure": ins["n"],
                            # outcome re-expressed on the exposure effect allele
                            "beta.outcome": sign * float(v[idx["BETA"]]),
                            "se.outcome": float(v[idx["SE"]]),
                            "effect_allele.outcome": ins["effect_allele"],
                            "other_allele.outcome": ins["other_allele"],
                            "eaf.outcome": (fnum(v[idx["A1FREQ"]]) if sign == 1
                                            else 1 - fnum(v[idx["A1FREQ"]])),
                            "pval.outcome": 10 ** -float(v[idx["LOG10P"]]),
                            "samplesize.outcome": fnum(v[idx["N"]]),
                            "harmonize_status": status,
                        })
    seen = {(r["chr"], r["pos37"]) for r in rows}
    counts["dropped_harmonize"] = len(instruments) - len(seen) - counts["cis_excluded"]
    return rows, counts


def ivw_summary(rows: list[dict]) -> dict:
    fe = ivw_fixed([{"beta_exposure": r["beta.exposure"], "beta_outcome": r["beta.outcome"],
                     "se_outcome": r["se.outcome"]} for r in rows])
    if fe is None:
        return {"n_snps": 0}
    out = {"n_snps": fe.n_snps, "ivw_fe_beta": fe.beta, "ivw_fe_se": fe.se, "ivw_fe_p": fe.p,
           "cochran_q": fe.q, "q_df": fe.q_df}
    if fe.n_snps > 1:
        phi = max(1.0, fe.q / fe.q_df)
        se = fe.se * math.sqrt(phi)
        out.update(ivw_mre_se=se, ivw_mre_p=p_from_z(fe.beta / se),
                   q_p=_chi2_sf(fe.q, fe.q_df))
    return out


def _chi2_sf(x: float, k: int) -> float:
    """Chi-square upper tail via Wilson-Hilferty (adequate for reporting Q P)."""
    if k <= 0:
        return float("nan")
    z = ((x / k) ** (1 / 3) - (1 - 2 / (9 * k))) / math.sqrt(2 / (9 * k))
    return 0.5 * math.erfc(z / math.sqrt(2))


def cmd_instruments(a) -> int:
    opener = gzip.open if str(a.egfr).endswith(".gz") else open
    with opener(a.egfr, "rt") as fh:
        kept, counts = select_instruments(iter(fh), a.window, a.p_max)
    write_tsv(a.out, kept, INSTRUMENT_FIELDS)
    counts["source"] = str(a.egfr.name)
    a.out.with_suffix(".summary.json").write_text(json.dumps(counts, indent=2) + "\n")
    print(json.dumps(counts))
    return 0 if kept else 1


def cmd_lookup(a) -> int:
    instruments = []
    for r in read_tsv(a.instruments):
        instruments.append({**r, "pos37": int(r["pos37"]), "beta": float(r["beta"]),
                            "se": float(r["se"]), "p": float(r["p"]), "eaf": fnum(r["eaf"]),
                            "n": fnum(r["n"])})
    rows, counts = lookup_protein(instruments, a.archive, parse_region(a.exclude))
    protein = a.archive.name.split("_")[0]
    for r in rows:
        r["exposure"], r["outcome"] = "eGFRcrea_EUR_Stanzick2021", f"{protein}_UKBPPP_EUR"
    a.out.mkdir(parents=True, exist_ok=True)
    write_tsv(a.out / f"{protein}_reverse_mr_harmonized.tsv", rows, TSMR_FIELDS)
    summary = {"protein": protein, "archive": a.archive.name, "exclude_region": a.exclude,
               **counts, **ivw_summary(rows),
               "note": "per 1-unit higher log eGFRcrea -> SD plasma protein; "
                       "report TwoSampleMR re-run, not these numbers"}
    if counts["found"] < 0.5 * counts["instruments"]:
        summary["warning"] = "fewer than half of instruments found; check ID build/format"
    (a.out / f"{protein}_reverse_mr_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary))
    return 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("instruments")
    s.add_argument("--egfr", type=Path, required=True)
    s.add_argument("--out", type=Path, required=True)
    s.add_argument("--window", type=int, default=1_000_000)
    s.add_argument("--p-max", type=float, default=GWS)
    s.set_defaults(fn=cmd_instruments)
    s = sub.add_parser("lookup")
    s.add_argument("--instruments", type=Path, required=True)
    s.add_argument("--archive", type=Path, required=True, help="one UKB-PPP protein .tar")
    s.add_argument("--exclude", help="GRCh37 cis window to drop, e.g. 2:162000000-164100000")
    s.add_argument("--out", type=Path, required=True)
    s.set_defaults(fn=cmd_lookup)
    a = p.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    raise SystemExit(main())
