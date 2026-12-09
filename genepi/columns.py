"""Standardize summary-statistic column names across sources."""
from __future__ import annotations

from typing import Iterable, Mapping

# Canonical name -> accepted aliases (case-insensitive).  Order matters: the
# first alias present wins.  Extend here, not in study scripts.
ALIASES: dict[str, tuple[str, ...]] = {
    "chr": ("chr", "chrom", "chromosome", "#chrom", "chr_name"),
    "pos": ("pos", "position", "bp", "genpos", "base_pair_location", "pos_b38"),
    "rsid": ("rsid", "snp", "variant_id", "markername", "id"),
    "effect_allele": ("effect_allele", "ea", "alt", "allele1", "a1", "tested_allele"),
    "other_allele": ("other_allele", "oa", "nea", "ref", "allele0", "a2", "non_effect_allele"),
    "eaf": ("eaf", "effect_allele_frequency", "a1freq", "af", "freq1", "alt_freq"),
    "beta": ("beta", "effect", "b", "logor"),
    "se": ("se", "stderr", "standard_error", "sebeta"),
    "p_value": ("p_value", "p", "pval", "p-value", "pvalue"),
    "log10p": ("log10p", "mlog10p", "neg_log10_p", "minus_log10_pval"),
    "n": ("n", "n_total", "samplesize", "neff", "obs_ct"),
}

REQUIRED_DEFAULT = ("chr", "pos", "effect_allele", "other_allele", "beta", "se", "p_value")


def resolve(header: Iterable[str], wanted: Iterable[str] = tuple(ALIASES),
            aliases: Mapping[str, tuple[str, ...]] = ALIASES) -> dict[str, str | None]:
    """Map canonical names to the actual header column (or None)."""
    lookup = {name.strip().lower(): name for name in header}
    return {canon: next((lookup[a] for a in aliases[canon] if a in lookup), None)
            for canon in wanted}


def standardize(rows: Iterable[Mapping[str, str]], header: Iterable[str],
                required: Iterable[str] = REQUIRED_DEFAULT,
                optional: Iterable[str] = ()) -> tuple[list[str], Iterable[dict]]:
    """Return (fields, row iterator) renamed to canonical columns.

    Raises ``ValueError`` listing every required column that has no alias match.
    """
    required, optional = list(required), list(optional)
    mapping = resolve(header, required + optional)
    missing = [k for k in required if mapping[k] is None]
    if missing:
        raise ValueError("missing columns: " + ", ".join(missing))
    fields = [k for k in required + optional if mapping[k] is not None]
    return fields, ({k: row[mapping[k]] for k in fields} for row in rows)
