#!/usr/bin/env python3
"""Standardize common GIGASTROKE column aliases to a canonical TSV (via genepi.columns)."""
import argparse, csv, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow.common import existing_file
from genepi.columns import REQUIRED_DEFAULT, standardize
def main():
    p=argparse.ArgumentParser(); p.add_argument("--input",type=existing_file,required=True); p.add_argument("--output",type=Path,required=True); a=p.parse_args()
    with a.input.open(newline="") as f: rows=list(csv.DictReader(f,delimiter="\t"))
    if not rows: raise SystemExit("input contains no rows")
    try: fields,out=standardize(rows,rows[0].keys(),REQUIRED_DEFAULT)
    except ValueError as e: raise SystemExit(str(e))
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t",lineterminator="\n"); w.writeheader(); w.writerows(out)
if __name__ == "__main__": main()
