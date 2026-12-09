"""Distance-based pruning of association hits (no LD reference).

A stand-in for LD clumping when no reference panel is available; results
should be re-clumped with PLINK or ieugwasr against a matched-ancestry panel
before reporting.
"""
from __future__ import annotations

from typing import Iterable, Mapping


def distance_prune(rows: Iterable[Mapping], window: int = 1_000_000,
                   p_key: str = "p", chr_key: str = "chr", pos_key: str = "pos") -> list:
    """Keep the smallest-P variant, drop others within ``window`` bp; repeat.

    Ties are broken by (chr, pos) so the output is deterministic.  Returned in
    genomic order.
    """
    kept: list = []
    by_chr: dict[str, list[int]] = {}
    for r in sorted(rows, key=lambda x: (x[p_key], str(x[chr_key]), x[pos_key])):
        positions = by_chr.setdefault(str(r[chr_key]), [])
        if all(abs(p - r[pos_key]) > window for p in positions):
            positions.append(r[pos_key])
            kept.append(r)
    return sorted(kept, key=lambda x: (str(x[chr_key]).zfill(2), x[pos_key]))
