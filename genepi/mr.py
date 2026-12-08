"""Two-sample Mendelian randomization estimators (summary statistics)."""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Iterable, Mapping

from .stats import p_from_z


@dataclass(frozen=True)
class MRResult:
    method: str
    beta: float
    se: float
    p: float
    n_snps: int
    q: float | None = None

    @property
    def q_df(self) -> int | None:
        return None if self.q is None else self.n_snps - 1


def wald_ratio(beta_exposure: float, beta_outcome: float, se_outcome: float,
               se_exposure: float | None = None, second_order: bool = False) -> MRResult:
    """Wald ratio; first-order SE by default (delta method if ``second_order``)."""
    if beta_exposure == 0 or se_outcome <= 0:
        raise ValueError("beta_exposure must be non-zero and se_outcome positive")
    beta = beta_outcome / beta_exposure
    var = se_outcome ** 2 / beta_exposure ** 2
    if second_order:
        if se_exposure is None:
            raise ValueError("second_order requires se_exposure")
        var += beta_outcome ** 2 * se_exposure ** 2 / beta_exposure ** 4
    se = math.sqrt(var)
    return MRResult("wald_ratio", beta, se, p_from_z(beta / se), 1)


def ivw_fixed(instruments: Iterable[Mapping[str, float]]) -> MRResult | None:
    """Fixed-effect IVW with Cochran's Q.

    Each instrument needs ``beta_exposure``, ``beta_outcome``, ``se_outcome``
    (already harmonized to the same effect allele).
    """
    good = [x for x in instruments if x["se_outcome"] > 0 and x["beta_exposure"] != 0]
    if not good:
        return None
    den = math.fsum(x["beta_exposure"] ** 2 / x["se_outcome"] ** 2 for x in good)
    if den <= 0:
        return None
    num = math.fsum(x["beta_exposure"] * x["beta_outcome"] / x["se_outcome"] ** 2 for x in good)
    beta, se = num / den, math.sqrt(1.0 / den)
    q = math.fsum((x["beta_outcome"] - beta * x["beta_exposure"]) ** 2 / x["se_outcome"] ** 2
                  for x in good)
    return MRResult("ivw_fixed", beta, se, p_from_z(beta / se), len(good), q)
