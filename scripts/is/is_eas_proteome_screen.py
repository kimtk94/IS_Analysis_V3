#!/usr/bin/env python3
"""Exploratory EAS cis-pQTL proteome screen for ischaemic stroke and TOAST subtypes.

Exposure: the same pinned CKB public supplement used by the CKD screen
(Wang et al. 2025 Nat Commun, Supplementary Data 4, Olink + SomaScan cis
sentinels, GRCh38). Strongest-F eligible cis sentinel per assay is frozen
before outcome access (re-used from ``scripts/ckd_eas_proteome_screen.py``).

Outcomes: GIGASTROKE (Mishra 2022) GWAS Catalog GRCh37 harmonised files:
EAS AIS/CES/LAS/SVS (GCST90104545-48) and EUR AIS (GCST90104540) as a
cross-ancestry outcome check of the same EAS instruments.

Differences from the CKD screen:
* GWAS-SSF outcome schema (chromosome/base_pair_location/...).
* Per assay the strongest non-palindromic eligible sentinel is preferred
  (exposure-only rule, fixed before outcome access); palindromic sentinels are kept when ``genepi.harmonize_alleles`` can orient
  them by EAF (GIGASTROKE reports EAF); otherwise held.
* EAS outcome EAF discordance gate for non-palindromic SNPs.
* Fixed positive-control panel (Yao 2025 Stroke EAS proteome-MR proteins).

This is a screen, not causal evidence: single sentinel Wald ratio, no
colocalization, CKB participants are part of GIGASTROKE EAS (sample overlap),
Olink and SomaScan share CKB samples. See ``LIMITS``.
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import importlib
import json
import math
import re
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from genepi.harmonize import harmonize_alleles, is_palindromic  # noqa: E402

ckd = importlib.import_module("scripts.ckd_eas_proteome_screen")
gate = importlib.import_module("scripts.is.p3a_publisher_md5_gate")

BASE = gate.BASE
OUTCOMES = {
    "eas_ais": {"accession": "GCST90104545", "ancestry": "EAS", "trait": "AIS", "pinned": "EAS"},
    "eas_ces": {"accession": "GCST90104546", "ancestry": "EAS", "trait": "CES"},
    "eas_las": {"accession": "GCST90104547", "ancestry": "EAS", "trait": "LAS"},
    "eas_svs": {"accession": "GCST90104548", "ancestry": "EAS", "trait": "SVS"},
    "eur_ais": {"accession": "GCST90104540", "ancestry": "EUR", "trait": "AIS", "pinned": "EUR"},
}
HEADER = ("chromosome", "base_pair_location", "effect_allele", "other_allele",
          "beta", "standard_error", "p_value", "effect_allele_frequency")
ACCEPTED = {"direct", "swapped", "palindrome_freq_keep", "palindrome_freq_flip"}
EAF_DISCORDANCE_MAX = 0.2
MIN_ROWS = 1_000_000
# Yao et al. 2025 Stroke (doi:10.1161/STROKEAHA.125.050982) EAS+EUR proteome-MR proteins.
POSITIVE_CONTROLS = ("FGF5", "TMPRSS5", "FURIN", "F11", "ALDH2", "ABO", "GRK5",
                     "KIAA0319", "PROCR", "MMP12")
LIMITS = [
    "Exposure is the public CKB supplement (published cis sentinels only), not decrypted full summary statistics.",
    "Single-sentinel Wald ratio per assay; no colocalization or fine-mapping in this screen.",
    "CKB contributes to GIGASTROKE EAS (about a quarter of EAS cases): two-sample sample overlap biases towards the observational estimate.",
    "Olink and SomaScan exposures come from overlapping CKB samples: paired-platform agreement is not independent replication.",
    "EUR AIS uses EAS instruments; it is an outcome-ancestry consistency check, not an EUR MR.",
    "Exposure-selected sentinels carry winner's curse; Wald SE uses delta method assuming independence.",
    "Assay-specific cis signal: a null on one platform or derived instrument table is not evidence against the protein.",
]
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def write(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, allow_nan=False, default=str) + "\n")


def outcome_meta(root: Path, key: str) -> dict:
    """Verify publisher YAML identity and file MD5; AIS files also vs repository pins."""
    spec = OUTCOMES[key]
    acc = spec["accession"]
    data = root / f"{key}.tsv.gz"
    text = (root / f"{key}.yaml").read_text(encoding="utf-8-sig")
    fields = {}
    for field in ("gwas_id", "genome_assembly", "data_file_name", "data_file_md5sum"):
        m = re.search(r"(?m)^\s*" + re.escape(field) + r":\s*[^a-fA-F0-9_-]*?([^\r\n#]+)", text)
        if m is None:
            raise ValueError("Publisher YAML missing " + field)
        fields[field] = m.group(1).strip().strip("\"'")
    if (fields["gwas_id"] != acc or fields["genome_assembly"] != "GRCh37"
            or fields["data_file_name"] != f"{acc}_buildGRCh37.tsv.gz"):
        raise ValueError("Publisher YAML identity mismatch " + acc)
    md5 = ckd.digest(data, "md5")
    if md5 != fields["data_file_md5sum"].lower():
        raise ValueError("Outcome file does not match publisher MD5 " + acc)
    meta = dict(accession=acc, bytes=data.stat().st_size, md5=md5, sha256=ckd.digest(data),
                publisher_yaml=fields, repository_pin="none")
    if "pinned" in spec:
        pin = gate.SOURCES[spec["pinned"]]
        if (meta["bytes"], md5, meta["sha256"]) != (pin["bytes"], pin["publisher_md5_pinned"],
                                                    pin["full_sha256_pinned"]):
            raise ValueError("Outcome differs from repository-pinned bytes " + acc)
        meta["repository_pin"] = "scripts/is/p3a_publisher_md5_gate.py:" + spec["pinned"]
    return meta


def lift_keep_palindromes(rows, forward, reverse):
    """Reciprocal unique GRCh38->GRCh37 lift; palindromes kept for EAF orientation."""
    out = []
    for r in rows:
        m = re.fullmatch(r"chr(\d+):(\d+):([ACGT]):([ACGT])", r["sentinel"])
        rec = dict(r)
        if not m:
            out.append({**rec, "status": "HOLD_NON_SNV"})
            continue
        chrom, pos, ref, alt = m.groups()
        pos = int(pos)
        ea, oa = r["effect_allele"], r["other_allele"]
        if {ea, oa} != {ref, alt}:
            raise ValueError("Exposure allele pair mismatch")
        hits = forward.convert_coordinate("chr" + chrom, pos - 1)
        if not hits or len(hits) != 1:
            out.append({**rec, "status": "HOLD_NONUNIQUE_LIFT"})
            continue
        c, p, s, _ = hits[0]
        back = reverse.convert_coordinate(c, p)
        if c != "chr" + chrom or not back or len(back) != 1 or back[0][:3] != ("chr" + chrom, pos - 1, s):
            out.append({**rec, "status": "HOLD_RECIPROCAL_LIFT"})
            continue
        if s not in ("+", "-"):
            raise ValueError("Invalid chain strand")
        if s == "-":
            ea, oa = ea.translate(COMPLEMENT), oa.translate(COMPLEMENT)
        out.append({**rec, "chr37": int(c[3:]), "pos37": p + 1, "strand": s,
                    "ea37": ea, "oa37": oa, "palindromic": is_palindromic(ea, oa), "status": "MAPPED"})
    return out


def scan(path: Path, rows, families, ancestry: str, min_rows: int = MIN_ROWS):
    """Single streaming pass; harmonise, gate and compute Wald for each mapped anchor."""
    targets = {(r["chr37"], r["pos37"]) for r in rows if r["status"] == "MAPPED"}
    found = collections.defaultdict(list)
    total = malformed = 0
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        h = reader.fieldnames or []
        if len(set(h)) != len(h) or not set(HEADER) <= set(h):
            raise ValueError("Outcome schema mismatch " + repr(h))
        for row in reader:
            total += 1
            try:
                key = (int(str(row["chromosome"]).strip().upper().removeprefix("CHR")),
                       int(row["base_pair_location"]))
            except (TypeError, ValueError):
                malformed += 1
                continue
            if key in targets:
                found[key].append(row)
    if total < min_rows:
        raise ValueError("Incomplete outcome: " + str(total))
    for r in rows:
        if r["status"] != "MAPPED":
            continue
        cands = found[r["chr37"], r["pos37"]]
        matches = []
        for q in cands:
            status, sign = harmonize_alleles(r["ea37"], r["oa37"], q["effect_allele"], q["other_allele"],
                                             # EAF orientation only within ancestry: EAS exposure EAF
                                             # cannot orient a palindrome in an EUR outcome.
                                             exp_eaf=r["eaf"] if ancestry == "EAS" else None,
                                             out_eaf=q["effect_allele_frequency"])
            if status in ACCEPTED:
                matches.append((q, status, sign))
        r["outcome_coordinate_rows"] = len(cands)
        if len(matches) != 1:
            r["status"] = "HOLD_PALINDROMIC_UNRESOLVED" if r["palindromic"] and cands else \
                "HOLD_MISSING_OR_AMBIGUOUS_OUTCOME"
            continue
        q, hstatus, sign = matches[0]
        try:
            by, sy, p = (float(q[k]) for k in ("beta", "standard_error", "p_value"))
            if not all(math.isfinite(x) for x in (by, sy, p)) or sy <= 0 or not 0 <= p <= 1:
                raise ValueError("Invalid outcome")
            try:
                oeaf = float(q["effect_allele_frequency"])
                oeaf = oeaf if sign == 1 else 1 - oeaf
            except (TypeError, ValueError):
                oeaf = None
            if (ancestry == "EAS" and not r["palindromic"] and oeaf is not None
                    and abs(oeaf - r["eaf"]) > EAF_DISCORDANCE_MAX):
                r.update(status="HOLD_EAF_DISCORDANT", outcome_eaf_aligned=oeaf)
                continue
            res = ckd.wald(float(r["beta"]), float(r["se"]), sign * by, sy)
            if set(res) & set(r):
                raise ValueError("Derived field collision")
            r.update(res)
        except (ValueError, OverflowError):
            r["status"] = "HOLD_OUTCOME_NUMERIC"
            continue
        family = families[r["platform"]]
        r.update(status="EXPLORATORY_WALD", harmonise_status=hstatus,
                 rsid=q.get("variant_id") or f"{r['chr37']}:{r['pos37']}",
                 outcome_beta_aligned=sign * by, outcome_se=sy, outcome_source_p=p,
                 outcome_eaf_aligned=oeaf, bonferroni_family=family,
                 bonferroni_p=min(1.0, r["mr_p"] * family))
    return total, malformed, h, rows


PC_NOTES = {"F11": "Strong cis-pQTL in CKB Olink/SomaScan and UKB-PPP EUR raw files (rs3756011 region); "
                   "UKB-PPP EAS is small (N~255). An earlier derived UKB-PPP instrument table missed it."}


def positive_controls(rows, pairs=()):
    """Olink and (via the published one-to-one reagent map) SomaScan status per control."""
    by = {(r["platform"], r["assay_id"].upper()): r for r in rows}
    soma = {p["olink_id"].upper(): p["somascan_id"] for p in pairs}
    keys = ("assay_id", "status", "rsid", "mr_beta", "mr_p", "bh_q_conservative_full_family", "F")
    out = []
    for g in POSITIVE_CONTROLS:
        o = by.get(("Olink", g), {})
        s = by.get(("SomaScan", str(soma.get(g, "")).upper()), {})
        out.append({"gene": g, "olink": {k: o.get(k) for k in keys},
                    "somascan": {k: s.get(k) for k in keys}, "note": PC_NOTES.get(g)})
    return out


def run(key: str, root: Path, out: Path) -> dict:
    from pyliftover import LiftOver
    spec = OUTCOMES[key]
    meta = outcome_meta(root, key)
    anchors, held, families, counts = ckd.assay_anchors(root / "ckb.xlsx", prefer_non_palindromic=True)
    pairs, pair_counts = ckd.mapping(root / "mapping.xlsx")
    fwd = LiftOver(str(ckd.checked_chain(root, "hg38ToHg19.over.chain.gz", "hg38.md5")))
    rev = LiftOver(str(ckd.checked_chain(root, "hg19ToHg38.over.chain.gz", "hg19.md5")))
    rows = lift_keep_palindromes(anchors, fwd, rev)
    n, bad, h, rows = scan(root / f"{key}.tsv.gz", rows, families, spec["ancestry"])
    rows += held
    by, ps, comparisons, top = ckd.summarize(rows, families, pairs)
    result = dict(schema="is-eas-proteome-screen-v1", outcome=key, **{k: spec[k] for k in ("accession", "ancestry", "trait")},
                  outcome_source=meta, outcome_rows=n, outcome_unparsed_rows=bad, outcome_header=h,
                  exposure_source_sha256=ckd.EXPOSURE_SOURCE, exposure_counts=counts,
                  mapping_counts=pair_counts, platform_summary=by, paired_platform=ps,
                  positive_controls_yao2025=positive_controls(rows, pairs), top_bonferroni=top,
                  limits=LIMITS)
    out.mkdir(parents=True, exist_ok=True)
    write(out / f"{key}_summary.json", result)
    fields = ["platform", "assay_id", "status", "sentinel", "rsid", "chr37", "pos37", "effect_allele",
              "other_allele", "eaf", "beta", "se", "F", "eligible_sentinels", "harmonise_status",
              "outcome_beta_aligned", "outcome_se", "outcome_source_p", "outcome_eaf_aligned",
              "mr_beta", "mr_se_delta_independence", "mr_p", "bonferroni_p", "bh_q_conservative_full_family"]
    with (out / f"{key}_assays.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: (r["platform"], r["assay_id"])))
    print(json.dumps({"outcome": key, "platform_summary": by, "top_bonferroni": top[:20],
                      "positive_controls_yao2025": result["positive_controls_yao2025"],
                      "paired_platform": {k: v for k, v in ps.items() if k != "joint_hits"}}, indent=2, default=str))
    return result


def combine(root: Path, out: Path) -> dict:
    """Subtype/ancestry matrix for assays with BH q<0.05 in any EAS outcome."""
    tables = {}
    for key in OUTCOMES:
        p = next(root.rglob(f"{key}_assays.tsv"), None)
        if p is not None:
            with p.open() as f:
                tables[key] = {(r["platform"], r["assay_id"]): r for r in csv.DictReader(f, delimiter="\t")}
    if "eas_ais" not in tables:
        raise ValueError("eas_ais result required")
    hits = sorted({k for key, t in tables.items() if key.startswith("eas")
                   for k, r in t.items() if r["bh_q_conservative_full_family"] not in ("", None)
                   and float(r["bh_q_conservative_full_family"]) < .05})
    matrix = []
    for k in hits:
        row = {"platform": k[0], "assay_id": k[1]}
        for key, t in tables.items():
            r = t.get(k, {})
            for col in ("mr_beta", "mr_p", "bh_q_conservative_full_family"):
                row[f"{key}_{col}"] = r.get(col) or None
        ref = row.get("eas_ais_mr_beta")
        eur = row.get("eur_ais_mr_beta")
        row["eur_same_direction"] = (float(ref) * float(eur) > 0) if ref and eur else None
        matrix.append(row)
    result = {"schema": "is-eas-proteome-screen-combined-v1", "outcomes": sorted(tables),
              "hits_any_eas_bh05": len(matrix), "matrix": matrix, "limits": LIMITS}
    write(out / "combined.json", result)
    if matrix:
        with (out / "combined_hits.tsv").open("w", newline="") as f:
            w = csv.DictWriter(f, list(matrix[0]), delimiter="\t")
            w.writeheader()
            w.writerows(matrix)
    print(json.dumps({k: result[k] for k in ("outcomes", "hits_any_eas_bh05", "matrix")}, indent=2))
    return result


def selftest() -> None:
    """Synthetic GWAS-SSF scan: direct, swapped, EAF-resolved palindrome, ambiguous palindrome."""
    anchors = [
        dict(platform="Olink", assay_id="AAA", status="MAPPED", chr37=1, pos37=100, ea37="A", oa37="G",
             palindromic=False, eaf=.3, beta=.5, se=.02),
        dict(platform="Olink", assay_id="BBB", status="MAPPED", chr37=1, pos37=200, ea37="C", oa37="T",
             palindromic=False, eaf=.2, beta=.4, se=.02),
        dict(platform="Olink", assay_id="CCC", status="MAPPED", chr37=2, pos37=300, ea37="A", oa37="T",
             palindromic=True, eaf=.1, beta=.3, se=.02),
        dict(platform="Olink", assay_id="DDD", status="MAPPED", chr37=2, pos37=400, ea37="C", oa37="G",
             palindromic=True, eaf=.48, beta=.3, se=.02),
        dict(platform="Olink", assay_id="EEE", status="MAPPED", chr37=3, pos37=500, ea37="A", oa37="C",
             palindromic=False, eaf=.1, beta=.3, se=.02),
    ]
    lines = ["\t".join(HEADER + ("variant_id",)),
             "1\t100\tA\tG\t-0.1\t0.01\t1e-20\t0.31\trs1",
             "1\t200\tT\tC\t0.08\t0.01\t1e-15\t0.79\trs2",
             "2\t300\tT\tA\t-0.06\t0.01\t1e-9\t0.91\trs3",
             "2\t400\tC\tG\t0.06\t0.01\t1e-9\t0.50\trs4",
             "3\t500\tA\tC\t0.06\t0.01\t1e-9\t0.80\trs5"]
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "o.tsv.gz"
        with gzip.open(p, "wt") as f:
            f.write("\n".join(lines) + "\n")
        _, _, _, rows = scan(p, [dict(a) for a in anchors], {"Olink": 5}, "EAS", min_rows=1)
    s = {r["assay_id"]: r for r in rows}
    assert s["AAA"]["status"] == "EXPLORATORY_WALD" and abs(s["AAA"]["mr_beta"] + .2) < 1e-12
    assert s["BBB"]["harmonise_status"] == "swapped" and abs(s["BBB"]["mr_beta"] + .2) < 1e-12
    assert s["CCC"]["harmonise_status"] == "palindrome_freq_flip" and abs(s["CCC"]["mr_beta"] - .2) < 1e-12
    assert s["DDD"]["status"] == "HOLD_PALINDROMIC_UNRESOLVED"
    assert s["EEE"]["status"] == "HOLD_EAF_DISCORDANT"
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "o.tsv.gz"
        with gzip.open(p, "wt") as f:
            f.write("\n".join(lines) + "\n")
        _, _, _, eur = scan(p, [dict(a) for a in anchors], {"Olink": 5}, "EUR", min_rows=1)
    e = {r["assay_id"]: r for r in eur}
    assert e["CCC"]["status"] == "HOLD_PALINDROMIC_UNRESOLVED" and e["AAA"]["status"] == "EXPLORATORY_WALD"
    assert abs(s["AAA"]["bonferroni_p"] - min(1, s["AAA"]["mr_p"] * 5)) < 1e-15
    pc = positive_controls(rows)
    assert len(pc) == len(POSITIVE_CONTROLS) and all(x["olink"]["status"] is None for x in pc)
    assert pc[POSITIVE_CONTROLS.index("F11")]["note"]
    print("Synthetic GWAS-SSF harmonisation, palindrome, EAF-gate and Wald tests passed.")


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("selftest")
    r = sub.add_parser("run")
    r.add_argument("outcome", choices=sorted(OUTCOMES))
    r.add_argument("--root", type=Path, required=True)
    r.add_argument("--out", type=Path, default=Path("outputs"))
    c = sub.add_parser("combine")
    c.add_argument("--root", type=Path, required=True)
    c.add_argument("--out", type=Path, default=Path("outputs"))
    a = ap.parse_args(argv)
    if a.cmd == "selftest":
        selftest()
    elif a.cmd == "run":
        run(a.outcome, a.root, a.out)
    else:
        combine(a.root, a.out)


if __name__ == "__main__":
    main()
