#!/usr/bin/env python3
"""Replicate a pre-specified locus (e.g. Track B rs2767060 for LAS) in an external cohort.

Input: any summary-statistics table the collaborator returns (full GWAS or a
small region), read with genepi column aliases plus optional overrides. The
target is found by position (GRCh37 or GRCh38, chosen with --build) and the
alleles are harmonized to the discovery effect allele with genepi.harmonize.

Reports, for each target:
  * replication beta/SE/P (two-sided) and one-sided P in the discovery direction
  * fixed-effect IVW meta-analysis with the discovery estimate and Cochran's Q
  * the replication sample's power at alpha 0.05 (one-sided) for the discovery
    OR and for a winner's-curse-shrunk OR (default 0.6 x discovery log-OR)

``power`` mode answers "how many cases do we need?" before any data arrive.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from genepi.harmonize import harmonize_alleles  # noqa: E402
from genepi.mr import ivw_fixed  # noqa: E402
from genepi.stats import p_from_z  # noqa: E402
from genepi.tsvio import fnum, read_tsv  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mr_pipeline import EXTRA_ALIASES, norm_chr, open_text, parse_overrides, splitter  # noqa: E402
from genepi.columns import resolve  # noqa: E402

Z_ONE_SIDED_05 = 1.6448536269514722


def norm_cdf(x: float) -> float:
    return 0.5 * math.erfc(-x / math.sqrt(2))


def expected_se(n_cases: float, n_controls: float, eaf: float) -> float:
    """Approximate SE of a per-allele log-OR from case/control counts and allele frequency."""
    v = 2 * eaf * (1 - eaf)
    return math.sqrt(1 / (n_cases * v) + 1 / (n_controls * v))


def power(log_or: float, se: float) -> float:
    return norm_cdf(abs(log_or) / se - Z_ONE_SIDED_05)


def cases_needed(log_or: float, eaf: float, target_power: float = 0.8,
                 control_ratio: float = 4.0) -> int:
    lo, hi = 10, 10_000_000
    while lo < hi:
        mid = (lo + hi) // 2
        if power(log_or, expected_se(mid, mid * control_ratio, eaf)) >= target_power:
            hi = mid
        else:
            lo = mid + 1
    return lo


def find_target(lines, target: dict, build: str, overrides: dict) -> dict | None:
    first = next(lines)
    split = splitter(first)
    header = [h.strip() for h in split(first)]
    col = resolve(header, ["chr", "pos", "rsid", "effect_allele", "other_allele", "eaf", "beta",
                           "se", "p_value", "n"], EXTRA_ALIASES)
    col.update({k: v for k, v in overrides.items() if v in header})
    missing = [k for k in ("chr", "pos", "effect_allele", "other_allele", "beta", "se") if not col.get(k)]
    if missing:
        raise SystemExit(f"missing columns {missing}; header={header}")
    idx = {k: header.index(v) for k, v in col.items() if v}
    want_pos = int(target["pos_grch38" if build == "38" else "pos_grch37"])
    for line in lines:
        v = split(line)
        if len(v) < len(header):
            continue
        if norm_chr(v[idx["chr"]]) != norm_chr(target["chr"]) or fnum(v[idx["pos"]]) != want_pos:
            continue
        status, sign = harmonize_alleles(target["effect_allele"], target["other_allele"],
                                         v[idx["effect_allele"]], v[idx["other_allele"]],
                                         fnum(target["eaf_discovery"]),
                                         v[idx["eaf"]] if "eaf" in idx else None)
        if sign is None:
            continue
        return {"beta": sign * float(v[idx["beta"]]), "se": float(v[idx["se"]]),
                "eaf": (lambda f: None if f is None else (f if sign == 1 else 1 - f))(
                    fnum(v[idx["eaf"]]) if "eaf" in idx else None),
                "harmonize_status": status}
    return None


def evaluate(target: dict, rep: dict | None, n_cases: float | None, n_controls: float | None,
             shrink: float = 0.6) -> dict:
    b_d, s_d = float(target["beta_discovery"]), float(target["se_discovery"])
    eaf = fnum(target["eaf_discovery"])
    out = {"target_id": target["target_id"], "rsid": target["rsid"], "outcome": target["outcome"],
           "discovery_or": math.exp(b_d), "discovery_p": p_from_z(b_d / s_d)}
    if n_cases and n_controls:
        se_exp = expected_se(n_cases, n_controls, eaf)
        out.update(expected_se=se_exp, power_discovery_or=power(b_d, se_exp),
                   power_shrunk_or=power(shrink * b_d, se_exp), shrink=shrink)
    if rep is None:
        out["status"] = "target_not_found"
        return out
    z = rep["beta"] / rep["se"]
    one_sided = 1 - norm_cdf(z) if b_d > 0 else norm_cdf(z)
    meta = ivw_fixed([{"beta_exposure": 1.0, "beta_outcome": b_d, "se_outcome": s_d},
                      {"beta_exposure": 1.0, "beta_outcome": rep["beta"], "se_outcome": rep["se"]}])
    out.update(status="found", replication_or=math.exp(rep["beta"]),
               replication_ci95=[math.exp(rep["beta"] - 1.96 * rep["se"]),
                                 math.exp(rep["beta"] + 1.96 * rep["se"])],
               replication_p_two_sided=p_from_z(z), replication_p_one_sided=one_sided,
               same_direction=(rep["beta"] > 0) == (b_d > 0), replication_eaf=rep["eaf"],
               harmonize_status=rep["harmonize_status"],
               meta_or=math.exp(meta.beta), meta_p=meta.p, cochran_q=meta.q,
               q_p=p_from_z(math.sqrt(meta.q)) if meta.q is not None else None,
               replicated=bool(one_sided < 0.05))
    return out


def load_target(path: Path, target_id: str) -> dict:
    for r in read_tsv(path):
        if r["target_id"] == target_id:
            return r
    raise SystemExit(f"unknown target {target_id}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--targets", type=Path, default=Path("config/is_ch1/replication_targets.tsv"))
    ap.add_argument("--target-id", default="trackb_rs2767060_las")
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("power")
    s.add_argument("--control-ratio", type=float, default=4.0)
    s.add_argument("--shrink", type=float, default=0.6)
    s = sub.add_parser("replicate")
    s.add_argument("--input", type=Path, required=True)
    s.add_argument("--build", choices=["37", "38"], required=True)
    s.add_argument("--n-cases", type=float, required=True)
    s.add_argument("--n-controls", type=float, required=True)
    s.add_argument("--columns", default="", help="overrides, e.g. beta=BETA;se=SE")
    s.add_argument("--out", type=Path)
    a = ap.parse_args(argv)
    t = load_target(a.targets, a.target_id)
    if a.cmd == "power":
        b, eaf = float(t["beta_discovery"]), float(t["eaf_discovery"])
        res = {"target_id": a.target_id,
               "cases_for_80pct_power_discovery_or": cases_needed(b, eaf, 0.8, a.control_ratio),
               "cases_for_80pct_power_shrunk_or": cases_needed(a.shrink * b, eaf, 0.8, a.control_ratio),
               "control_ratio": a.control_ratio, "shrink": a.shrink, "one_sided_alpha": 0.05}
    else:
        fh, _ = open_text(a.input)
        with fh:
            rep = find_target(iter(fh), t, a.build, parse_overrides(a.columns))
        res = evaluate(t, rep, a.n_cases, a.n_controls)
        if a.out:
            a.out.write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
