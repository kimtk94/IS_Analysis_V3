"""Allele harmonization between an exposure and an outcome/second trait."""
from __future__ import annotations

from .tsvio import fnum

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
PALINDROMIC = {frozenset(("A", "T")), frozenset(("C", "G"))}


def norm_allele(value) -> str:
    return "" if value is None else str(value).strip().upper()


def complement(allele: str) -> str | None:
    return COMPLEMENT.get(allele) if len(allele) == 1 else None


def is_palindromic(a: str, b: str) -> bool:
    return len(a) == 1 and len(b) == 1 and frozenset((a, b)) in PALINDROMIC


def harmonize_alleles(exp_effect: str, exp_other: str, out_effect: str, out_other: str,
                      exp_eaf=None, out_eaf=None, maf_threshold: float = 0.42,
                      freq_tolerance: float = 0.1,
                      ambiguity_margin: float = 0.05) -> tuple[str, int | None]:
    """Return ``(status, sign)`` orienting the outcome beta to the exposure effect allele.

    ``sign`` is +1 (keep), -1 (flip the outcome beta) or None (drop).
    Palindromic SNPs are resolved by allele frequency only when the exposure MAF
    is <= ``maf_threshold`` and the two frequency hypotheses are separated by
    more than ``ambiguity_margin``; otherwise they are dropped.
    """
    ea_x, oa_x = norm_allele(exp_effect), norm_allele(exp_other)
    ea_y, oa_y = norm_allele(out_effect), norm_allele(out_other)
    if not (ea_x and oa_x and ea_y and oa_y):
        return "missing_allele", None

    if is_palindromic(ea_x, oa_x):
        if frozenset((ea_y, oa_y)) != frozenset((ea_x, oa_x)):
            return "palindrome_allele_mismatch", None
        afx, afy = fnum(exp_eaf), fnum(out_eaf)
        if afx is None or afy is None:
            return "palindrome_no_frequency", None
        if min(afx, 1.0 - afx) > maf_threshold:
            return "palindrome_ambiguous_maf", None
        d_keep, d_flip = abs(afy - afx), abs(afy - (1.0 - afx))
        if min(d_keep, d_flip) > freq_tolerance:
            return "palindrome_frequency_mismatch", None
        if abs(d_keep - d_flip) < ambiguity_margin:
            return "palindrome_frequency_ambiguous", None
        return ("palindrome_freq_keep", 1) if d_keep < d_flip else ("palindrome_freq_flip", -1)

    if (ea_y, oa_y) == (ea_x, oa_x):
        return "direct", 1
    if (ea_y, oa_y) == (oa_x, ea_x):
        return "swapped", -1
    c_ea, c_oa = complement(ea_y), complement(oa_y)
    if c_ea is not None and c_oa is not None:
        if (c_ea, c_oa) == (ea_x, oa_x):
            return "strand", 1
        if (c_ea, c_oa) == (oa_x, ea_x):
            return "strand_swapped", -1
    return "allele_mismatch", None
