"""Command line entry points: ``python -m genepi <command> ...``."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import columns
from . import tsvio as io
from .coloc import PRIOR_SD_CC, PRIOR_SD_QUANT, coloc_abf
from .harmonize import harmonize_alleles
from .mr import ivw_fixed


def _standardize(a) -> int:
    rows = io.read_tsv(a.input)
    first = next(rows, None)
    if first is None:
        raise SystemExit("input contains no rows")
    import itertools
    fields, out = columns.standardize(itertools.chain([first], rows), first.keys(),
                                      required=a.required.split(","),
                                      optional=a.optional.split(",") if a.optional else ())
    io.write_tsv(a.output, out, fields)
    return 0


def _pairs(a):
    """Yield harmonized (row, sign) pairs from one TSV with _x/_y columns."""
    for row in io.read_tsv(a.input):
        status, sign = harmonize_alleles(row["effect_allele_x"], row["other_allele_x"],
                                         row["effect_allele_y"], row["other_allele_y"],
                                         row.get("eaf_x"), row.get("eaf_y"))
        bx, sx = io.fnum(row["beta_x"]), io.fnum(row["se_x"])
        by, sy = io.fnum(row["beta_y"]), io.fnum(row["se_y"])
        if sign is None or None in (bx, sx, by, sy) or sx <= 0 or sy <= 0:
            continue
        yield bx, sx, by * sign, sy


def _coloc(a) -> int:
    data = list(_pairs(a))
    if not data:
        raise SystemExit("no harmonized SNPs")
    sd = {"quant": PRIOR_SD_QUANT, "cc": PRIOR_SD_CC}
    res = coloc_abf([d[0] for d in data], [d[1] for d in data],
                    [d[2] for d in data], [d[3] for d in data],
                    sd[a.type1], sd[a.type2], a.p1, a.p2, a.p12)
    json.dump(res.as_dict(), sys.stdout, indent=2)
    print()
    return 0


def _ivw(a) -> int:
    data = [{"beta_exposure": d[0], "beta_outcome": d[2], "se_outcome": d[3]}
            for d in _pairs(a)]
    res = ivw_fixed(data)
    if res is None:
        raise SystemExit("no usable instruments")
    json.dump({**res.__dict__, "q_df": res.q_df}, sys.stdout, indent=2)
    print()
    return 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="genepi")
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("standardize", help="rename summary-stat columns to canonical names")
    s.add_argument("--input", type=Path, required=True)
    s.add_argument("--output", type=Path, required=True)
    s.add_argument("--required", default=",".join(columns.REQUIRED_DEFAULT))
    s.add_argument("--optional", default="")
    s.set_defaults(func=_standardize)
    pair_help = ("TSV with effect_allele_x/other_allele_x/eaf_x/beta_x/se_x and the "
                 "same *_y columns for the second trait, one row per shared SNP")
    c = sub.add_parser("coloc-abf", help="coloc ABF posteriors; " + pair_help)
    c.add_argument("--input", type=Path, required=True)
    c.add_argument("--type1", choices=("quant", "cc"), default="quant")
    c.add_argument("--type2", choices=("quant", "cc"), default="cc")
    c.add_argument("--p1", type=float, default=1e-4)
    c.add_argument("--p2", type=float, default=1e-4)
    c.add_argument("--p12", type=float, default=1e-5)
    c.set_defaults(func=_coloc)
    m = sub.add_parser("mr-ivw", help="fixed-effect IVW MR; " + pair_help)
    m.add_argument("--input", type=Path, required=True)
    m.set_defaults(func=_ivw)
    a = p.parse_args(argv)
    return a.func(a)


if __name__ == "__main__":
    raise SystemExit(main())
