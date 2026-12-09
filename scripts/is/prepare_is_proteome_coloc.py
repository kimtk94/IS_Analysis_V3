#!/usr/bin/env python3
"""Stage 2 for the IS EAS proteome screen: UKB-PPP cis-region x GIGASTROKE coloc inputs.

``select``  Olink assays with BH q<0.05 in any EAS GIGASTROKE outcome (stage 1
            ``*_assays.tsv``) plus optional positive controls -> ``hits.tsv``
            and a UKB-PPP subset manifest (EAS + EUR) for
            ``scripts/download_ckd_stage2_pqtl.py --ancestry BOTH``.
``prepare`` For each hit x pQTL ancestry, extract the GRCh38 cis window centred
            on the CKB sentinel from the UKB-PPP archive (re-uses
            ``prepare_ckd_stage2b_coloc.extract_locus``), lift to GRCh37, match
            the GIGASTROKE GWAS-SSF outcome with ``genepi.harmonize_alleles``
            (EAF-resolved palindromes only) and write per-locus coloc inputs for
            ``scripts/is/run_is_proteome_coloc.R``.

Ancestry pairing is fixed: EAS pQTL <-> GIGASTROKE EAS, EUR pQTL <-> GIGASTROKE EUR.
UKB-PPP is Olink Explore 3072, so SomaScan-only hits are listed but not prepared.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import importlib
import json
import re
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from genepi.harmonize import harmonize_alleles  # noqa: E402

stage1 = importlib.import_module("scripts.is.is_eas_proteome_screen")
ckd2b = importlib.import_module("scripts.prepare_ckd_stage2b_coloc")

ACCEPTED = stage1.ACCEPTED
ANCESTRY_OF = {k: v["ancestry"] for k, v in stage1.OUTCOMES.items()}
COLOC_FIELDS = ["gene_symbol", "assay", "pqtl_ancestry", "outcome", "snp", "chr37", "pos37",
                "allele0_pqtl", "allele1_pqtl", "a1freq_pqtl", "maf_pqtl", "n_pqtl", "beta_pqtl",
                "se_pqtl", "p_pqtl", "eaf_outcome_aligned", "maf_outcome", "beta_outcome_aligned",
                "se_outcome", "p_outcome", "harmonization", "variant_id_grch38", "pos38"]


def read_tsv(path: Path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, rows, fields, gz=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if gz else open
    with opener(path, "wt", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def select(stage1_root: Path, manifest: Path, out: Path, q_max=0.05, controls=False, genes=()):
    genes = {g.upper() for g in genes}
    hits = {}
    for key in ANCESTRY_OF:
        if not key.startswith("eas"):
            continue
        p = next(stage1_root.rglob(f"{key}_assays.tsv"), None)
        if p is None:
            continue
        for r in read_tsv(p):
            forced = r["platform"] == "Olink" and r["assay_id"].upper() in genes
            if r["platform"] != "Olink" or (r["status"] != "EXPLORATORY_WALD" and not forced):
                continue
            if forced and not re.fullmatch(r"chr\d+:\d+:[ACGT]+:[ACGT]+", r.get("sentinel") or ""):
                continue
            q = r.get("bh_q_conservative_full_family") or ""
            ctrl = controls and r["assay_id"].upper() in stage1.POSITIVE_CONTROLS
            if (q and float(q) < q_max) or ctrl or forced:
                m = re.fullmatch(r"chr(\d+):(\d+):[ACGT]+:[ACGT]+", r["sentinel"])
                g = r["assay_id"].upper()
                h = hits.setdefault(g, {"gene_symbol": g, "chr38": m[1], "sentinel_pos38": int(m[2]),
                                        "sentinel": r["sentinel"], "outcomes_bh05": [], "positive_control": ctrl,
                                        "forced": forced})
                if q and float(q) < q_max:
                    h["outcomes_bh05"].append(key)
    if not hits:
        raise SystemExit("no stage 1 Olink hits selected")
    rows = []
    for g in sorted(hits):
        h = dict(hits[g])
        h["outcomes_bh05"] = ";".join(sorted(h["outcomes_bh05"]))
        rows.append(h)
    write_tsv(out / "hits.tsv", rows, list(rows[0]))
    sub, missing = [], []
    man = read_tsv(manifest)
    for g in sorted(hits):
        mm = [r for r in man if r["gene_symbol"].upper() == g]
        if not mm:
            missing.append(g)
        for r in mm:
            pid = r["source_file"].split("_")[1] if r["source_file"].count("_") >= 2 else ""
            sub.append({**r, "protein_id": r.get("protein_id") or pid})
    if sub:
        write_tsv(out / "ukb_ppp_subset_manifest.tsv", sub, list(sub[0]))
    meta = {"hits": len(rows), "manifest_rows": len(sub),
            "manifest_ancestry": dict(Counter(r["ancestry"] for r in sub)),
            "not_in_ukb_ppp": missing}
    (out / "select_summary.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta, indent=2))
    return rows, sub, meta


def chromosome_member(tar, chrom):
    """Per-chromosome member of a UKB-PPP archive. EUR members are ``discovery_chrN_*``;
    other ancestry archives use different prefixes, so match ``chrN`` as a token in the
    basename (not followed by a digit) and require exactly one hit."""
    pat = re.compile(rf"(?<![0-9A-Za-z])chr{re.escape(str(chrom))}(?![0-9A-Za-z])", re.I)
    files = [x for x in tar.getmembers() if x.isfile()]
    hits = [x for x in files if pat.search(x.name.rsplit("/", 1)[-1])]
    if len(hits) != 1:
        raise SystemExit(f"expected one chr{chrom} member, got {[x.name for x in hits[:5]]}; "
                         f"archive members e.g. {[x.name for x in files[:5]]}")
    return hits[0]


ckd2b.chromosome_member = chromosome_member  # extract_locus resolves it from its module


def load_outcome(path: Path, wanted):
    out = {}
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not set(stage1.HEADER) <= set(reader.fieldnames or []):
            raise SystemExit("Outcome schema mismatch")
        for r in reader:
            key = (ckd2b.norm_chr(r["chromosome"]), ckd2b.fnum(r["base_pair_location"]))
            if key[1] is None:
                continue
            key = (key[0], int(key[1]))
            if key in wanted:
                out.setdefault(key, []).append(r)
    return out


def match(p, rows):
    """Orient outcome to UKB-PPP ALLELE1; returns (row, status, sign) or None."""
    hits = []
    for o in rows:
        st, sign = harmonize_alleles(p["allele1_pqtl_hg37"], p["allele0_pqtl_hg37"],
                                     o["effect_allele"], o["other_allele"],
                                     exp_eaf=p["a1freq_pqtl"], out_eaf=o["effect_allele_frequency"])
        if st in ACCEPTED:
            hits.append((o, st, sign))
    return hits[0] if len(hits) == 1 else None


def coloc_rows(gene, assay, anc, outcome, locus, outcome_rows):
    out = {}
    reasons = Counter()
    for p in locus:
        m = match(p, outcome_rows.get((str(p["chr37"]), int(p["pos37"])), []))
        if m is None:
            reasons["no_unique_harmonised_match"] += 1
            continue
        o, st, sign = m
        try:
            by, sy = float(o["beta"]), float(o["standard_error"])
            eaf = float(o["effect_allele_frequency"])
            po = ckd2b.fnum(o["p_value"])
        except (TypeError, ValueError):
            reasons["bad_outcome_numeric"] += 1
            continue
        if sy <= 0:
            reasons["bad_outcome_numeric"] += 1
            continue
        eaf = eaf if sign == 1 else 1 - eaf
        snp = f"{p['chr37']}:{p['pos37']}:{p['allele0_pqtl_hg37']}:{p['allele1_pqtl_hg37']}"
        row = {"gene_symbol": gene, "assay": assay, "pqtl_ancestry": anc, "outcome": outcome, "snp": snp,
               "chr37": p["chr37"], "pos37": p["pos37"], "allele0_pqtl": p["allele0_pqtl_hg37"],
               "allele1_pqtl": p["allele1_pqtl_hg37"], "a1freq_pqtl": p["a1freq_pqtl"],
               "maf_pqtl": p["maf_pqtl"], "n_pqtl": p["n_pqtl"], "beta_pqtl": p["beta_pqtl"],
               "se_pqtl": p["se_pqtl"], "p_pqtl": p["p_pqtl"], "eaf_outcome_aligned": eaf,
               "maf_outcome": min(eaf, 1 - eaf), "beta_outcome_aligned": sign * by, "se_outcome": sy,
               "p_outcome": po, "harmonization": st, "variant_id_grch38": p["variant_id_grch38"],
               "pos38": p["pos38"]}
        prev = out.get(snp)
        if prev is None or (p["p_pqtl"] or 1) < (prev["p_pqtl"] or 1):
            out[snp] = row
        reasons["matched"] += 1
    rows = sorted(out.values(), key=lambda r: (int(r["pos37"]), r["snp"]))
    return rows, dict(reasons)


def prepare(hits_path: Path, pqtl_root: Path, chain: Path, outcomes: dict, out: Path,
            window_bp=500_000, min_info=0.3, min_shared=50):
    from pyliftover import LiftOver
    lo = LiftOver(str(chain))
    hits = read_tsv(hits_path)
    loci = {}
    qc = []
    for h in hits:
        g = h["gene_symbol"]
        coord = {"chr": h["chr38"], "start": int(h["sentinel_pos38"]), "end": int(h["sentinel_pos38"])}
        for anc in ("EAS", "EUR"):
            tars = sorted((pqtl_root / anc / g).glob("*.tar"))
            if not tars:
                qc.append({"gene_symbol": g, "pqtl_ancestry": anc, "status": "NO_ARCHIVE"})
                continue
            for tar in tars:
                assay = tar.stem
                cand = {"gene_symbol": g, "protein_id": assay}
                rows, counts, s, e = ckd2b.extract_locus(cand, coord, tar, lo, window_bp, min_info)
                loci[(g, assay, anc)] = rows
                qc.append({"gene_symbol": g, "assay": assay, "pqtl_ancestry": anc, "status": "EXTRACTED",
                           "region_start38": s, "region_end38": e, "pqtl_snvs": len(rows),
                           "counts": json.dumps(counts, sort_keys=True)})
    results = []
    for key, path in outcomes.items():
        anc = ANCESTRY_OF[key]
        wanted = {(str(r["chr37"]), int(r["pos37"])) for (g, a, an), rows in loci.items() if an == anc for r in rows}
        orows = load_outcome(path, wanted) if wanted else {}
        for (g, assay, an), locus in sorted(loci.items()):
            if an != anc:
                continue
            rows, reasons = coloc_rows(g, assay, an, key, locus, orows)
            status = "READY" if len(rows) >= min_shared else "TOO_FEW_SHARED_SNPS"
            if rows:
                write_tsv(out / "coloc_input" / f"{an}__{key}__{g}__{assay}.tsv.gz", rows, COLOC_FIELDS, gz=True)
            results.append({"gene_symbol": g, "assay": assay, "pqtl_ancestry": an, "outcome": key,
                            "pqtl_snvs": len(locus), "shared_snps": len(rows), "status": status,
                            "reasons": json.dumps(reasons, sort_keys=True)})
    write_tsv(out / "extract_qc.tsv", qc, sorted({k for r in qc for k in r}))
    if results:
        write_tsv(out / "match_qc.tsv", results, list(results[0]))
    summary = {"window_bp": window_bp, "min_info": min_info, "min_shared_snps": min_shared,
               "pairing": "EAS pQTL<->GIGASTROKE EAS; EUR pQTL<->GIGASTROKE EUR",
               "ready": sum(r["status"] == "READY" for r in results), "loci": len(results)}
    (out / "prepare_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
    return results


def case_fraction(sample_text: str) -> tuple[int, int, float]:
    """Cases/controls from a GWAS Catalog ``initialSampleSize`` string."""
    num = r"(\d[\d,]*)\s+[^,;]*?"
    cases = sum(int(x.replace(",", "")) for x in re.findall(num + r"\bcases\b", sample_text))
    controls = sum(int(x.replace(",", "")) for x in re.findall(num + r"\bcontrols\b", sample_text))
    if cases <= 0 or controls <= 0:
        raise ValueError("cannot parse cases/controls: " + sample_text)
    return cases, controls, cases / (cases + controls)


FALLBACK_CASE_FRACTION = 0.1


def case_fractions(study_json: dict[str, Path]) -> str:
    """``key=s`` tokens for run_is_proteome_coloc.R from GWAS Catalog study JSON (v1 or v2 API).

    With beta/varbeta input, coloc's case-control prior SD is fixed at 0.2 and s does not
    change the posteriors, so an unreadable sample size falls back to 0.1 with a warning.
    """
    out = []
    for key, path in sorted(study_json.items()):
        try:
            d = json.loads(path.read_text())
            text = d.get("initialSampleSize") or d.get("initial_sample_size") or ""
            c, k, f = case_fraction(text)
            print(f"{key}: cases={c} controls={k} s={f:.5f}", file=sys.stderr)
        except (OSError, ValueError) as e:
            f = FALLBACK_CASE_FRACTION
            print(f"WARNING {key}: sample size unavailable ({e}); s={f} (does not affect ABF posteriors)",
                  file=sys.stderr)
        out.append(f"{key}={f:.6f}")
    return " ".join(out)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("select")
    s.add_argument("--stage1-root", type=Path, required=True)
    s.add_argument("--manifest", type=Path, default=Path("data/metadata/ukb_ppp_download_manifest.tsv"))
    s.add_argument("--out", type=Path, required=True)
    s.add_argument("--q-max", type=float, default=0.05)
    s.add_argument("--include-positive-controls", action="store_true")
    s.add_argument("--genes", default="", help="comma-separated Olink genes to include regardless of q")
    p = sub.add_parser("prepare")
    p.add_argument("--hits", type=Path, required=True)
    p.add_argument("--pqtl-root", type=Path, required=True, help="<root>/<EAS|EUR>/<GENE>/*.tar")
    p.add_argument("--chain", type=Path, required=True, help="hg38ToHg19.over.chain.gz")
    p.add_argument("--outcome", action="append", required=True, metavar="KEY=PATH",
                   help="e.g. eas_ais=/data/GCST90104545_buildGRCh37.tsv.gz (repeatable)")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--window-bp", type=int, default=500_000)
    p.add_argument("--min-info", type=float, default=0.3)
    p.add_argument("--min-shared-snps", type=int, default=50)
    cf = sub.add_parser("case-fractions")
    cf.add_argument("study", nargs="+", metavar="KEY=STUDY_JSON")
    a = ap.parse_args(argv)
    if a.cmd == "case-fractions":
        print(case_fractions({k: Path(v) for k, _, v in (x.partition("=") for x in a.study)}))
    elif a.cmd == "select":
        select(a.stage1_root, a.manifest, a.out, a.q_max, a.include_positive_controls,
               [g for g in a.genes.split(",") if g])
    else:
        outs = {}
        for item in a.outcome:
            k, _, v = item.partition("=")
            if k not in ANCESTRY_OF or not v:
                raise SystemExit("bad --outcome " + item)
            outs[k] = Path(v)
        prepare(a.hits, a.pqtl_root, a.chain, outs, a.out, a.window_bp, a.min_info, a.min_shared_snps)


if __name__ == "__main__":
    main()
