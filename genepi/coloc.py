"""Approximate Bayes factor colocalization (Giambartolomei et al. 2014).

Matches ``coloc::coloc.abf`` for a single causal variant per trait given
beta/SE input.  Use the R package (``coloc.abf``/``coloc.susie``) for
production runs and this module for dependency-free checks, CI parity tests,
and quick screens.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Sequence

from .stats import logdiff, logsumexp

PRIOR_SD_QUANT = 0.15
PRIOR_SD_CC = 0.2


def log_abf(beta: float, se: float, prior_sd: float) -> float:
    """Wakefield log approximate Bayes factor for one variant."""
    if se <= 0:
        raise ValueError("se must be positive")
    v = se * se
    r = prior_sd ** 2 / (prior_sd ** 2 + v)
    z = beta / se
    return 0.5 * (math.log1p(-r) + r * z * z)


@dataclass(frozen=True)
class ColocResult:
    nsnps: int
    pp: tuple[float, float, float, float, float]
    snp_pp_h4: tuple[float, ...]

    @property
    def h4_over_h3h4(self) -> float:
        h3, h4 = self.pp[3], self.pp[4]
        return h4 / (h3 + h4) if h3 + h4 > 0 else 0.0

    def as_dict(self) -> dict:
        out = {f"PP.H{i}": v for i, v in enumerate(self.pp)}
        out.update(nsnps=self.nsnps, H4_over_H3H4=self.h4_over_h3h4)
        return out


def combine_abf(labf1: Sequence[float], labf2: Sequence[float],
                p1: float = 1e-4, p2: float = 1e-4, p12: float = 1e-5) -> ColocResult:
    """Posterior probabilities H0..H4 from per-SNP log ABFs on shared SNPs."""
    if len(labf1) != len(labf2) or not labf1:
        raise ValueError("log ABF vectors must be non-empty and the same length")
    l1, l2 = logsumexp(labf1), logsumexp(labf2)
    joint = [a + b for a, b in zip(labf1, labf2)]
    l12 = logsumexp(joint)
    log_h3 = math.log(p1) + math.log(p2) + logdiff(l1 + l2, l12) if l1 + l2 > l12 else -math.inf
    logs = [0.0, math.log(p1) + l1, math.log(p2) + l2, log_h3, math.log(p12) + l12]
    denom = logsumexp(logs)
    pp = tuple(math.exp(v - denom) for v in logs)
    snp = tuple(math.exp(v - l12) for v in joint)
    return ColocResult(len(joint), pp, snp)  # type: ignore[arg-type]


def coloc_abf(beta1: Sequence[float], se1: Sequence[float],
              beta2: Sequence[float], se2: Sequence[float],
              prior_sd1: float = PRIOR_SD_QUANT, prior_sd2: float = PRIOR_SD_QUANT,
              p1: float = 1e-4, p2: float = 1e-4, p12: float = 1e-5) -> ColocResult:
    """coloc ABF from harmonized beta/SE vectors over the same SNPs.

    For case-control traits pass ``prior_sd=PRIOR_SD_CC`` with log-odds betas.
    For quantitative traits, betas should be on the sdY scale (or pass a
    prior_sd multiplied by sdY, as coloc does internally).
    """
    labf1 = [log_abf(b, s, prior_sd1) for b, s in zip(beta1, se1)]
    labf2 = [log_abf(b, s, prior_sd2) for b, s in zip(beta2, se2)]
    return combine_abf(labf1, labf2, p1, p2, p12)
