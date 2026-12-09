#!/usr/bin/env python3
"""Stage 4: is the FGF5 -> ischaemic stroke signal carried by blood pressure?

FGF5 is a known blood-pressure locus. Using BBJ SBP (default: PheWeb.jp SBP from Sakaue
2021, n=145,505, GRCh37, https://pheweb.jp/download/SBP; any GRCh37 SBP file with
chr/pos/alleles/beta/se/p works) this script:

1. colocalises the UKB-PPP FGF5 cis-pQTL with SBP, and SBP with GIGASTROKE EAS AIS, over
   the stage 2 FGF5 window (``genepi.coloc``; quantitative prior 0.15, case-control 0.2);
2. estimates FGF5 -> SBP with the stage 3 lead variant (Wald, ``genepi.mr``);
3. estimates SBP -> EAS AIS from genome-wide SBP lead variants (P<5e-8, greedy 1 Mb
   distance pruning: no LD reference, so a crude approximation) with IVW
   (multiplicative random effects);
4. reports the BP-mediated share b(FGF5->SBP) x b(SBP->AIS) / b(FGF5->AIS).

A high FGF5-SBP H4 with a large mediated share points to a BP pathway (vertical
pleiotropy) rather than a BP-independent FGF5 effect; it cannot separate the two.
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
from genepi.coloc import PRIOR_SD_CC, PRIOR_SD_QUANT, coloc_abf  # noqa: E402
from genepi.columns import resolve  # noqa: E402
from genepi.harmonize import harmonize_alleles  # noqa: E402
from genepi.mr import ivw_fixed, wald_ratio  # noqa: E402
from genepi.stats import p_from_z  # noqa: E402

ACCEPTED = {"direct", "swapped", "palindrome_freq_keep", "palindrome_freq_flip"}
GWS = 5e-8
EXTRA_EAF = ("frq", "freq", "maf_alt")


def fnum(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def open_text(path: Path):
    return gzip.open(path, "rt", newline="") if path.suffix in (".gz", ".bgz") else path.open(newline="")


def read_sumstats(path: Path, keep):
    """Stream a whitespace/tab summary file; yield canonical dicts where ``keep(row)``."""
    with open_text(path) as fh:
        first = fh.readline().rstrip("\r\n")
        # tab files may hold empty fields (PheWeb rsids/nearest_genes): split on tabs then
        sep = "\t" if "\t" in first else None
        header = first.split(sep)
        m = resolve(header)
        if m["eaf"] is None:
            low = {h.lower(): h for h in header}
            m["eaf"] = next((low[a] for a in EXTRA_EAF if a in low), None)
        need = ("chr", "pos", "effect_allele", "other_allele", "beta", "se")
        if any(m[k] is None for k in need) or (m["p_value"] is None and m["log10p"] is None):
            raise SystemExit(f"{path}: cannot map columns {header}")
        idx = {k: header.index(v) for k, v in m.items() if v is not None}
        for line in fh:
            v = line.rstrip("\r\n").split(sep)
            if len(v) < len(header):
                continue
            try:
                chrom = v[idx["chr"]].upper().removeprefix("CHR")
                r = {"chr": chrom, "pos": int(float(v[idx["pos"]])),
                     "ea": v[idx["effect_allele"]].upper(), "oa": v[idx["other_allele"]].upper(),
                     "beta": float(v[idx["beta"]]), "se": float(v[idx["se"]]),
                     "eaf": fnum(v[idx["eaf"]]) if "eaf" in idx else None}
                r["p"] = float(v[idx["p_value"]]) if "p_value" in idx else 10 ** -float(v[idx["log10p"]])
            except (ValueError, IndexError):
                continue
            if r["se"] > 0 and keep(r):
                yield r


def read_pqtl_locus(path: Path):
    with gzip.open(path, "rt", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return [{"chr": str(r["chr37"]), "pos": int(r["pos37"]), "ea": r["allele1_pqtl"], "oa": r["allele0_pqtl"],
             "eaf": float(r["a1freq_pqtl"]), "beta": float(r["beta_pqtl"]), "se": float(r["se_pqtl"]),
             "p": fnum(r["p_pqtl"]) or 1.0, "n": int(float(r["n_pqtl"])), "snp": r["snp"]} for r in rows]


def align(ref, rows, use_eaf=True):
    """Map ref variants to rows (same chr/pos), oriented to ref effect allele."""
    by = {}
    for r in rows:
        by.setdefault((r["chr"], r["pos"]), []).append(r)
    out = {}
    for x in ref:
        hits = []
        for r in by.get((x["chr"], x["pos"]), []):
            st, s = harmonize_alleles(x["ea"], x["oa"], r["ea"], r["oa"],
                                      exp_eaf=x.get("eaf") if use_eaf else None, out_eaf=r.get("eaf"))
            if st in ACCEPTED:
                hits.append((r, s))
        if len(hits) == 1:
            r, s = hits[0]
            out[(x["chr"], x["pos"])] = {**r, "beta": s * r["beta"]}
    return out


def coloc_pair(a, b, sd_a, sd_b, key_a=None):
    """genepi coloc ABF over shared variants; a and b are {key: row} oriented alike."""
    keys = sorted(set(a) & set(b))
    if len(keys) < 50:
        return {"nsnps": len(keys), "status": "TOO_FEW_SNPS"}
    res = coloc_abf([a[k]["beta"] for k in keys], [a[k]["se"] for k in keys],
                    [b[k]["beta"] for k in keys], [b[k]["se"] for k in keys],
                    prior_sd1=sd_a, prior_sd2=sd_b, p1=1e-4, p2=1e-4, p12=5e-6)
    top = max(range(len(keys)), key=lambda i: res.snp_pp_h4[i])
    return {**res.as_dict(), "top_variant": "%s:%s" % keys[top], "status": "OK"}


def prune(rows, window=1_000_000):
    kept = []
    for r in sorted(rows, key=lambda r: r["p"]):
        if all(r["chr"] != k["chr"] or abs(r["pos"] - k["pos"]) > window for k in kept):
            kept.append(r)
    return kept


def ivw_random(inst):
    res = ivw_fixed(inst)
    if res is None:
        return None
    df = res.n_snps - 1
    phi = max(1.0, res.q / df) if df > 0 else 1.0
    se = res.se * math.sqrt(phi)
    return {"beta": res.beta, "se": se, "p": p_from_z(res.beta / se), "n_snps": res.n_snps,
            "Q": res.q, "Q_df": df}


def run(pqtl_file: Path, sbp_file: Path, outcome_file: Path, fgf5_lead: str, fgf5_total: tuple,
        out: Path, window=500_000):
    pq = read_pqtl_locus(pqtl_file)
    chrom = pq[0]["chr"]
    lo, hi = min(r["pos"] for r in pq) - 1, max(r["pos"] for r in pq) + 1
    sbp_local, sbp_gws = [], []
    for r in read_sumstats(sbp_file, lambda r: (r["chr"] == chrom and lo <= r["pos"] <= hi) or r["p"] < GWS):
        if r["chr"] == chrom and lo <= r["pos"] <= hi:
            sbp_local.append(r)
        if r["p"] < GWS:
            sbp_gws.append(r)
    hit = len({(r["chr"], r["pos"]) for r in sbp_local} & {(r["chr"], r["pos"]) for r in pq})
    print(f"SBP: {len(sbp_local)} variants in FGF5 window, {hit}/{len(pq)} pQTL positions matched, "
          f"{len(sbp_gws)} genome-wide significant", file=sys.stderr)
    if hit < 0.2 * len(pq):
        raise SystemExit(f"{sbp_file}: only {hit}/{len(pq)} FGF5-window positions match; "
                         "SBP file is probably not GRCh37 or not chr:pos keyed")
    # exclude the FGF5 window itself so SBP->AIS does not reuse the locus under test
    inst = prune([r for r in sbp_gws if not (r["chr"] == chrom and lo - window <= r["pos"] <= hi + window)])
    want = {(r["chr"], r["pos"]) for r in inst} | {(r["chr"], r["pos"]) for r in pq}
    ais = list(read_sumstats(outcome_file, lambda r: (r["chr"], r["pos"]) in want))

    pq_k = {(r["chr"], r["pos"]): r for r in pq}
    sbp_k = align(pq, sbp_local)                     # oriented to pQTL ALLELE1
    ais_k = align(pq, ais)
    res = {"fgf5_sbp_coloc": coloc_pair(pq_k, sbp_k, PRIOR_SD_QUANT, PRIOR_SD_QUANT),
           "sbp_ais_coloc": coloc_pair(sbp_k, ais_k, PRIOR_SD_QUANT, PRIOR_SD_CC),
           "fgf5_ais_coloc": coloc_pair(pq_k, ais_k, PRIOR_SD_QUANT, PRIOR_SD_CC)}

    c, p = fgf5_lead.split(":")[:2]
    lead = pq_k.get((c, int(p)))
    s = sbp_k.get((c, int(p)))
    if lead and s:
        w = wald_ratio(lead["beta"], s["beta"], s["se"], se_exposure=lead["se"], second_order=True)
        res["fgf5_to_sbp"] = {"beta_sd_sbp_per_sd_fgf5": w.beta, "se": w.se, "p": w.p, "lead": fgf5_lead}
    sbp_inst = [{"chr": r["chr"], "pos": r["pos"], "ea": r["ea"], "oa": r["oa"], "eaf": r["eaf"]} for r in inst]
    ais_i = align(sbp_inst, ais)
    rows = []
    for r in inst:
        k = (r["chr"], r["pos"])
        if k in ais_i:
            rows.append({"beta_exposure": r["beta"], "beta_outcome": ais_i[k]["beta"],
                         "se_outcome": ais_i[k]["se"]})
    ivw = ivw_random(rows) if rows else None
    res["sbp_to_ais"] = (ivw or {}) | {"instruments_gws_pruned": len(inst), "matched": len(rows)}

    tb, tse = fgf5_total
    if "fgf5_to_sbp" in res and res["sbp_to_ais"].get("beta") is not None:
        a, sa = res["fgf5_to_sbp"]["beta_sd_sbp_per_sd_fgf5"], res["fgf5_to_sbp"]["se"]
        b, sb = res["sbp_to_ais"]["beta"], res["sbp_to_ais"]["se"]
        ind = a * b
        ind_se = math.sqrt((a * sb) ** 2 + (b * sa) ** 2)
        res["mediation"] = {"total_logOR_fgf5_ais": tb, "total_se": tse, "indirect_via_sbp": ind,
                            "indirect_se": ind_se, "proportion_mediated": ind / tb if tb else None,
                            "direct_logOR": tb - ind, "direct_se": math.sqrt(tse ** 2 + ind_se ** 2),
                            "direct_p": p_from_z((tb - ind) / math.sqrt(tse ** 2 + ind_se ** 2))}
    res["notes"] = ["SBP instruments pruned by 1 Mb distance without LD; IVW multiplicative random effects.",
                    "BBJ is part of GIGASTROKE EAS: SBP->AIS sample overlap.",
                    "Mediation is a product-of-coefficients approximation, not MVMR."]
    out.mkdir(parents=True, exist_ok=True)
    (out / "IS_PROTEOME_STAGE4_FGF5_BP.json").write_text(json.dumps(res, indent=2, default=str) + "\n")
    print(json.dumps(res, indent=2, default=str))
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--pqtl-locus", type=Path, required=True,
                    help="stage 2 coloc_input file, e.g. EAS__eas_ais__FGF5__*.tsv.gz")
    ap.add_argument("--sbp", type=Path, required=True, help="EAS SBP summary statistics, GRCh37 (e.g. https://pheweb.jp/download/SBP)")
    ap.add_argument("--outcome", type=Path, required=True, help="GIGASTROKE EAS AIS GRCh37 file")
    ap.add_argument("--lead", default="4:81182554", help="stage 3 FGF5 lead chr:pos (GRCh37)")
    ap.add_argument("--total", required=True, help="stage 3 FGF5->AIS 'beta,se' (log OR per SD)")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    b, s = (float(x) for x in a.total.split(","))
    run(a.pqtl_locus, a.sbp, a.outcome, a.lead, (b, s), a.out)


if __name__ == "__main__":
    main()
