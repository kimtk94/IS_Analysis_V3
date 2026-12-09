#!/usr/bin/env python3
"""IS chapter 1: risk factor -> ischemic stroke subtype MR, EAS vs EUR.

Steps (run in GitHub Actions; each reads local files the workflow downloaded):

``instruments``  one exposure file -> GWS hits (P < 5e-8), MHC removed,
                 1 Mb distance pruning (genepi.clump; re-clump with LD before
                 reporting), F statistic.
``lookup``       one GIGASTROKE GRCh37 file -> instruments found by chr:pos,
                 harmonized with genepi.harmonize (TwoSampleMR column names).
``mr``           all harmonized tables -> IVW fixed / multiplicative random
                 effects, Cochran's Q, and EAS minus EUR differences per
                 trait x outcome.  Reported numbers come from the R re-run.

All coordinates GRCh37.  No summary statistics are written, only instruments
and per-instrument outcome rows.
"""
from __future__ import annotations

import argparse
import fnmatch
import gzip
import io
import json
import math
import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from genepi.clump import distance_prune  # noqa: E402
from genepi.columns import ALIASES, resolve  # noqa: E402
from genepi.harmonize import harmonize_alleles, norm_allele  # noqa: E402
from genepi.mr import ivw_fixed  # noqa: E402
from genepi.stats import bh_adjust, p_from_z  # noqa: E402
from genepi.tsvio import fnum, read_tsv, write_tsv  # noqa: E402

GWS = 5e-8
MHC = ("6", 25_000_000, 34_000_000)
SUBTYPES = ("AIS", "LAS", "SVS", "CES")
EXTRA_ALIASES = {
    **ALIASES,
    "chr": ALIASES["chr"] + ("chrom_b37",),
    "pos": ("pos_b37", "position_b37", "bp_hg19") + ALIASES["pos"],
    "beta": ALIASES["beta"] + ("effect_size",),
    "eaf": ALIASES["eaf"] + ("pooled_alt_af", "frq"),
    "rsid": ALIASES["rsid"] + ("rsid",),
}
INST_FIELDS = ["exposure_id", "ancestry", "trait", "snp", "chr", "pos", "effect_allele",
               "other_allele", "eaf", "beta", "se", "p", "f_stat"]
HARM_FIELDS = ["exposure", "outcome", "SNP", "chr", "pos", "beta.exposure", "se.exposure",
               "effect_allele.exposure", "other_allele.exposure", "eaf.exposure", "pval.exposure",
               "beta.outcome", "se.outcome", "eaf.outcome", "pval.outcome", "harmonize_status"]


def norm_chr(value) -> str:
    s = str(value).strip()
    s = s[3:] if s.lower().startswith("chr") else s
    return "X" if s == "23" else s.upper()


def open_text(path: Path, member_glob: str = ""):
    """Open plain, gzip/bgzip or zip (optionally gzip inside) as text."""
    path = Path(path)
    if zipfile.is_zipfile(path):
        zf = zipfile.ZipFile(path)
        names = [n for n in zf.namelist() if not n.endswith("/")]
        if member_glob:
            names = [n for n in names if fnmatch.fnmatch(n, member_glob)] or names
        names = [n for n in names if not n.lower().endswith((".pdf", ".md", ".txt.readme", "readme"))]
        if not names:
            raise SystemExit(f"{path.name}: no data member")
        name = max(names, key=lambda n: zf.getinfo(n).file_size)
        raw = zf.open(name)
        if name.endswith((".gz", ".bgz")):
            raw = gzip.GzipFile(fileobj=raw)
        return io.TextIOWrapper(raw, encoding="utf-8", errors="replace"), name
    with path.open("rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace"), path.name
    return path.open(encoding="utf-8", errors="replace"), path.name


def splitter(header_line: str):
    return (lambda s: s.rstrip("\r\n").split("\t")) if "\t" in header_line else (lambda s: s.split())


def parse_overrides(text: str) -> dict[str, str]:
    out = {}
    for part in filter(None, (text or "").split(";")):
        k, _, v = part.partition("=")
        out[k.strip()] = v.strip()
    return out


def select_instruments(lines, meta: dict, overrides: dict | None = None,
                       window: int = 1_000_000) -> tuple[list[dict], dict]:
    first = next(lines)
    split = splitter(first)
    header = [h.strip() for h in split(first)]
    col = resolve(header, ["chr", "pos", "rsid", "effect_allele", "other_allele", "eaf",
                           "beta", "se", "p_value", "log10p"], EXTRA_ALIASES)
    col.update({k: v for k, v in (overrides or {}).items() if v in header})
    need = ["chr", "pos", "effect_allele", "other_allele", "beta", "se"]
    missing = [k for k in need if not col.get(k)] + ([] if col.get("p_value") or col.get("log10p")
                                                      else ["p_value|log10p"])
    if missing:
        raise SystemExit(f"{meta['exposure_id']}: missing {missing}; header={header}")
    idx = {k: header.index(v) for k, v in col.items() if v}
    counts = {"rows": 0, "gws": 0, "mhc_removed": 0, "bad": 0}
    hits = []
    for line in lines:
        v = split(line)
        if len(v) < len(header):
            continue
        counts["rows"] += 1
        if "p_value" in idx and (overrides or {}).get("log10p") is None:
            p = fnum(v[idx["p_value"]])
        else:
            lp = fnum(v[idx["log10p"]])
            p = None if lp is None else 10 ** -lp
        if p is None or p > GWS:
            continue
        beta, se, pos = fnum(v[idx["beta"]]), fnum(v[idx["se"]]), fnum(v[idx["pos"]])
        if beta is None or se is None or se <= 0 or pos is None:
            counts["bad"] += 1
            continue
        counts["gws"] += 1
        chrom = norm_chr(v[idx["chr"]])
        if chrom == MHC[0] and MHC[1] <= pos <= MHC[2]:
            counts["mhc_removed"] += 1
            continue
        hits.append({**meta, "snp": v[idx["rsid"]] if "rsid" in idx else f"{chrom}:{int(pos)}",
                     "chr": chrom, "pos": int(pos),
                     "effect_allele": norm_allele(v[idx["effect_allele"]]),
                     "other_allele": norm_allele(v[idx["other_allele"]]),
                     "eaf": fnum(v[idx["eaf"]]) if "eaf" in idx else None,
                     "beta": beta, "se": se, "p": max(p, 1e-300), "f_stat": (beta / se) ** 2})
    kept = distance_prune(hits, window)
    betas = sorted(abs(r["beta"]) for r in kept)
    counts.update(instruments=len(kept), columns={k: v for k, v in col.items() if v},
                  median_abs_beta=betas[len(betas) // 2] if betas else None,
                  mean_f=round(sum(r["f_stat"] for r in kept) / len(kept), 2) if kept else None)
    counts["_hits"] = hits
    return kept, counts


def lookup(instruments: list[dict], lines, outcome_id: str) -> tuple[list[dict], dict]:
    want: dict[tuple[str, int], list[dict]] = {}
    for r in instruments:
        want.setdefault((r["chr"], int(r["pos"])), []).append(r)
    first = next(lines)
    split = splitter(first)
    header = split(first)
    col = resolve(header, ["chr", "pos", "effect_allele", "other_allele", "eaf", "beta", "se",
                           "p_value"], EXTRA_ALIASES)
    idx = {k: header.index(v) for k, v in col.items() if v}
    rows, seen = [], set()
    for line in lines:
        v = split(line)
        if len(v) < len(header):
            continue
        pos = fnum(v[idx["pos"]])
        if pos is None:
            continue
        key = (norm_chr(v[idx["chr"]]), int(pos))
        for ins in want.get(key, []):
            tag = (ins["exposure_id"], key)
            if tag in seen:
                continue
            status, sign = harmonize_alleles(ins["effect_allele"], ins["other_allele"],
                                             v[idx["effect_allele"]], v[idx["other_allele"]],
                                             ins.get("eaf"), v[idx["eaf"]] if "eaf" in idx else None)
            b, s = fnum(v[idx["beta"]]), fnum(v[idx["se"]])
            if sign is None or b is None or s is None or s <= 0:
                continue
            seen.add(tag)
            eaf_o = fnum(v[idx["eaf"]]) if "eaf" in idx else None
            rows.append({"exposure": ins["exposure_id"], "outcome": outcome_id, "SNP": ins["snp"],
                         "chr": ins["chr"], "pos": ins["pos"],
                         "beta.exposure": ins["beta"], "se.exposure": ins["se"],
                         "effect_allele.exposure": ins["effect_allele"],
                         "other_allele.exposure": ins["other_allele"],
                         "eaf.exposure": ins.get("eaf"), "pval.exposure": ins["p"],
                         "beta.outcome": sign * b, "se.outcome": s,
                         "eaf.outcome": None if eaf_o is None else (eaf_o if sign == 1 else 1 - eaf_o),
                         "pval.outcome": fnum(v[idx["p_value"]]) if "p_value" in idx else None,
                         "harmonize_status": status})
    per = {}
    for r in instruments:
        per.setdefault(r["exposure_id"], [0, 0])[0] += 1
    for r in rows:
        per[r["exposure"]][1] += 1
    return rows, {e: {"instruments": a, "found": b} for e, (a, b) in per.items()}


def ivw(rows: list[dict]) -> dict:
    fe = ivw_fixed([{"beta_exposure": float(r["beta.exposure"]), "beta_outcome": float(r["beta.outcome"]),
                     "se_outcome": float(r["se.outcome"])} for r in rows])
    if fe is None:
        return {"n_snps": 0}
    phi = max(1.0, fe.q / fe.q_df) if fe.n_snps > 1 else 1.0
    se = fe.se * math.sqrt(phi)
    return {"n_snps": fe.n_snps, "beta": fe.beta, "se_fe": fe.se, "se": se,
            "p": p_from_z(fe.beta / se), "q": fe.q, "q_df": fe.q_df}


def mr_tables(harmonized: list[dict], exposures: dict[str, dict]) -> tuple[list[dict], list[dict]]:
    groups: dict[tuple[str, str], list[dict]] = {}
    for r in harmonized:
        groups.setdefault((r["exposure"], r["outcome"]), []).append(r)
    est = []
    for (exp, out), rows in sorted(groups.items()):
        e = exposures[exp]
        est.append({"exposure": exp, "trait": e["trait"], "exposure_ancestry": e["ancestry"],
                    "outcome": out, **ivw(rows)})
    by = {(r["trait"], r["exposure_ancestry"], r["outcome"].split("_")[-1].upper()): r
          for r in est if r.get("n_snps")}
    diffs = []
    for (trait, anc, sub), r in sorted(by.items()):
        if anc != "EAS":
            continue
        eur = by.get((trait, "EUR", sub))
        if not eur:
            continue
        d = r["beta"] - eur["beta"]
        sd = math.hypot(r["se"], eur["se"])
        diffs.append({"trait": trait, "subtype": sub, "beta_eas": r["beta"], "se_eas": r["se"],
                      "beta_eur": eur["beta"], "se_eur": eur["se"], "diff": d, "se_diff": sd,
                      "p_diff": p_from_z(d / sd)})
    for d, q in zip(diffs, bh_adjust([d["p_diff"] for d in diffs])):
        d["q_diff_bh"] = q
    return est, diffs


def cmd_instruments(a) -> int:
    meta_row = next(r for r in read_tsv(a.config) if r["exposure_id"] == a.exposure_id)
    meta = {k: meta_row[k] for k in ("exposure_id", "ancestry", "trait")}
    fh, member = open_text(a.input, meta_row.get("zip_member", ""))
    with fh:
        kept, counts = select_instruments(iter(fh), meta, parse_overrides(meta_row.get("columns", "")))
    hits = counts.pop("_hits")
    write_tsv(a.out, kept, INST_FIELDS)
    if a.gws_out:
        for h in hits:
            h["snp"] = f"{h['chr']}:{h['pos']}"  # IDs matched to the LD panel by position
        write_tsv(a.gws_out, hits, INST_FIELDS)
    counts.update(member=member, exposure_id=a.exposure_id)
    print(json.dumps(counts))
    return 0 if kept else 1


def apply_clump(gws_rows: list[dict], clumped_lines) -> list[dict]:
    """Keep GWS rows whose chr:pos ID is an index SNP in a PLINK ``.clumped`` file."""
    lines = iter(clumped_lines)
    header = None
    for line in lines:
        if line.strip():
            header = line.split()
            break
    if header is None:
        return []
    i = header.index("SNP")
    index = {line.split()[i] for line in lines if line.strip() and len(line.split()) > i}
    return [r for r in gws_rows if r["snp"] in index]


def cmd_apply_clump(a) -> int:
    rows = list(read_tsv(a.gws))
    with open(a.clumped) as fh:
        kept = apply_clump(rows, fh)
    for r in kept:
        r.pop(None, None)
    write_tsv(a.out, kept, INST_FIELDS)
    print(json.dumps({"gws": len(rows), "clumped_instruments": len(kept)}))
    return 0 if kept else 1


def _load_instruments(paths):
    out = []
    for p in paths:
        for r in read_tsv(p):
            r["pos"] = int(r["pos"])
            for k in ("beta", "se", "p", "eaf", "f_stat"):
                r[k] = fnum(r[k])
            out.append(r)
    return out


def cmd_lookup(a) -> int:
    anc = a.outcome_id.split("_")[1].upper()  # gigastroke_<anc>_<subtype>
    inst = [r for r in _load_instruments(a.instruments) if r["ancestry"] == anc]
    fh, _ = open_text(a.outcome)
    with fh:
        rows, counts = lookup(inst, iter(fh), a.outcome_id)
    write_tsv(a.out, rows, HARM_FIELDS)
    print(json.dumps({"outcome": a.outcome_id, **counts}))
    return 0


def cmd_mr(a) -> int:
    exposures = {r["exposure_id"]: r for r in read_tsv(a.config)}
    rows = [r for p in a.harmonized for r in read_tsv(p)]
    est, diffs = mr_tables(rows, exposures)
    a.out.mkdir(parents=True, exist_ok=True)
    write_tsv(a.out / "ivw_estimates.tsv", est,
              ["exposure", "trait", "exposure_ancestry", "outcome", "n_snps", "beta", "se_fe", "se",
               "p", "q", "q_df"])
    write_tsv(a.out / "eas_minus_eur.tsv", diffs,
              ["trait", "subtype", "beta_eas", "se_eas", "beta_eur", "se_eur", "diff", "se_diff",
               "p_diff", "q_diff_bh"])
    for r in est:
        if r.get("n_snps"):
            print(f"{r['exposure']:8s} {r['outcome']:20s} n={r['n_snps']:4d} "
                  f"OR={math.exp(r['beta']):.3f} ({math.exp(r['beta']-1.96*r['se']):.3f}-"
                  f"{math.exp(r['beta']+1.96*r['se']):.3f}) p={r['p']:.2e} Q/df={r['q']:.0f}/{r['q_df']}")
    for d in diffs:
        print(f"DIFF {d['trait']:4s} {d['subtype']}: EAS {d['beta_eas']:+.3f} vs EUR {d['beta_eur']:+.3f}"
              f"  diff {d['diff']:+.3f} (SE {d['se_diff']:.3f}) p={d['p_diff']:.3g} q={d['q_diff_bh']:.3g}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--config", type=Path, default=Path("config/is_ch1/exposures.tsv"))
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("instruments")
    s.add_argument("--exposure-id", required=True)
    s.add_argument("--input", type=Path, required=True)
    s.add_argument("--out", type=Path, required=True)
    s.add_argument("--gws-out", type=Path, help="also write every GWS hit (for LD clumping)")
    s.set_defaults(fn=cmd_instruments)
    s = sub.add_parser("apply-clump")
    s.add_argument("--gws", type=Path, required=True)
    s.add_argument("--clumped", type=Path, required=True)
    s.add_argument("--out", type=Path, required=True)
    s.set_defaults(fn=cmd_apply_clump)
    s = sub.add_parser("lookup")
    s.add_argument("--instruments", type=Path, nargs="+", required=True)
    s.add_argument("--outcome", type=Path, required=True)
    s.add_argument("--outcome-id", required=True)
    s.add_argument("--out", type=Path, required=True)
    s.set_defaults(fn=cmd_lookup)
    s = sub.add_parser("mr")
    s.add_argument("--harmonized", type=Path, nargs="+", required=True)
    s.add_argument("--out", type=Path, required=True)
    s.set_defaults(fn=cmd_mr)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    raise SystemExit(main())
