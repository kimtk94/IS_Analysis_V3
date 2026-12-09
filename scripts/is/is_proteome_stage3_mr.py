#!/usr/bin/env python3
"""Stage 3: UKB-PPP lead cis-pQTL Wald MR + Steiger on the stage 2 coloc inputs.

Independent-source check of the stage 1 CKB screen: for each locus file written by
``prepare_is_proteome_coloc.py prepare`` (UKB-PPP EAS/EUR pQTL already harmonised to
GIGASTROKE), take the lead cis variant, compute F, a second-order Wald ratio
(``genepi.mr.wald_ratio``) and an approximate Steiger direction test, and join the
coloc posteriors from ``run_is_proteome_coloc.R``.

Steiger uses observed-scale r2 = z2/(z2+N-2) for both traits; for the case-control
outcome this is a crude approximation (no liability conversion), so the direction
flag is reported as approximate.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from genepi.mr import wald_ratio  # noqa: E402
from genepi.stats import bh_adjust, p_from_z  # noqa: E402

import importlib  # noqa: E402

prep = importlib.import_module("scripts.is.prepare_is_proteome_coloc")

GWS = 5e-8
FIELDS = ["locus", "gene_symbol", "pqtl_ancestry", "outcome", "lead_snp", "lead_p_pqtl", "F",
          "instrument", "beta_pqtl", "se_pqtl", "beta_outcome", "se_outcome", "p_outcome",
          "wald_beta", "wald_se", "wald_p", "wald_or_per_sd", "bh_q", "steiger_r2_exposure",
          "steiger_r2_outcome", "steiger_z", "steiger_direction_ok", "PP.H4", "H4_over_H3H4",
          "evidence"]


def r2_from(beta, se, n):
    z2 = (beta / se) ** 2
    return z2 / (z2 + n - 2)


def steiger(bx, sx, nx, by, sy, ny):
    """Fisher-z test of r2_exposure > r2_outcome (independent samples)."""
    rx, ry = math.sqrt(r2_from(bx, sx, nx)), math.sqrt(r2_from(by, sy, ny))
    z = (math.atanh(rx) - math.atanh(ry)) / math.sqrt(1 / (nx - 3) + 1 / (ny - 3))
    return rx * rx, ry * ry, z


def lead_row(path: Path):
    best = None
    with gzip.open(path, "rt", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            p = prep.ckd2b.fnum(r["p_pqtl"])
            if p is None:
                continue
            if best is None or p < best[0]:
                best = (p, r)
    return best


def coloc_lookup(summary: Path | None, p12=5e-6):
    out = {}
    if summary and summary.is_file():
        with summary.open() as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if abs(float(r["p12"]) - p12) < 1e-12:
                    out[r["locus"]] = r
    return out


def run(inputs: Path, outcome_n: dict[str, int], coloc_summary: Path | None, out: Path,
        h4_min=0.8):
    coloc = coloc_lookup(coloc_summary)
    rows = []
    for f in sorted(inputs.glob("*.tsv.gz")):
        locus = f.name[:-7]
        anc, outcome, gene = locus.split("__")[:3]
        best = lead_row(f)
        row = {"locus": locus, "gene_symbol": gene, "pqtl_ancestry": anc, "outcome": outcome}
        c = coloc.get(locus, {})
        row.update({"PP.H4": c.get("PP.H4"), "H4_over_H3H4": c.get("H4_over_H3H4")})
        if best is None:
            rows.append({**row, "instrument": "NONE", "evidence": "no_instrument"})
            continue
        p, r = best
        bx, sx = float(r["beta_pqtl"]), float(r["se_pqtl"])
        by, sy = float(r["beta_outcome_aligned"]), float(r["se_outcome"])
        f_stat = (bx / sx) ** 2
        w = wald_ratio(bx, by, sy, se_exposure=sx, second_order=True)
        nx, ny = int(float(r["n_pqtl"])), outcome_n.get(outcome)
        row.update(lead_snp=r["snp"], lead_p_pqtl=p, F=f_stat,
                   instrument="GWS" if p < GWS else "SUBTHRESHOLD",
                   beta_pqtl=bx, se_pqtl=sx, beta_outcome=by, se_outcome=sy,
                   p_outcome=p_from_z(by / sy), wald_beta=w.beta, wald_se=w.se, wald_p=w.p,
                   wald_or_per_sd=math.exp(w.beta))
        if ny:
            rx2, ry2, z = steiger(bx, sx, nx, by, sy, ny)
            row.update(steiger_r2_exposure=rx2, steiger_r2_outcome=ry2, steiger_z=z,
                       steiger_direction_ok=z > 0)
        rows.append(row)
    tested = [r for r in rows if r.get("instrument") == "GWS"]
    for r, q in zip(tested, bh_adjust([r["wald_p"] for r in tested])):
        r["bh_q"] = q
    for r in rows:
        if r.get("instrument") != "GWS":
            r.setdefault("evidence", "weak_instrument")
            continue
        h4 = float(r["PP.H4"]) if r.get("PP.H4") not in (None, "") else None
        mr = r["bh_q"] < 0.05
        if mr and h4 is not None and h4 >= h4_min and r.get("steiger_direction_ok"):
            r["evidence"] = "tier1_mr_coloc_steiger"
        elif mr and h4 is not None and h4 >= 0.5:
            r["evidence"] = "tier2_mr_coloc_moderate"
        elif mr:
            r["evidence"] = "tier3_mr_only"
        else:
            r["evidence"] = "null"
    out.mkdir(parents=True, exist_ok=True)
    with (out / "IS_PROTEOME_STAGE3_MR.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, FIELDS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(json.dumps([{k: r.get(k) for k in ("locus", "instrument", "F", "wald_or_per_sd", "wald_p",
                                              "bh_q", "PP.H4", "steiger_direction_ok", "evidence")}
                      for r in rows], indent=1, default=str))
    return rows


def outcome_sizes(study_json: dict[str, Path]) -> dict[str, int]:
    out = {}
    for k, p in study_json.items():
        try:
            d = json.loads(p.read_text())
            c, n, _ = prep.case_fraction(d.get("initialSampleSize") or d.get("initial_sample_size") or "")
            out[k] = c + n
        except (OSError, ValueError):
            print(f"WARNING {k}: no sample size; Steiger skipped", file=sys.stderr)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--coloc-input", type=Path, required=True)
    ap.add_argument("--coloc-summary", type=Path)
    ap.add_argument("--study", action="append", default=[], metavar="KEY=STUDY_JSON")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    sizes = outcome_sizes({k: Path(v) for k, _, v in (x.partition("=") for x in a.study)})
    run(a.coloc_input, sizes, a.coloc_summary, a.out)


if __name__ == "__main__":
    main()
