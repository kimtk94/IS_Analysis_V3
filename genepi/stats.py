"""Small statistical helpers shared by MR and colocalization."""
from __future__ import annotations

import math
from typing import Sequence


def p_from_z(z: float) -> float:
    """Two-sided normal P value."""
    return math.erfc(abs(z) / math.sqrt(2.0))


def bh_adjust(pvalues: Sequence[float | None]) -> list[float | None]:
    """Benjamini-Hochberg q-values; None/non-finite entries stay None."""
    valid = [(i, p) for i, p in enumerate(pvalues) if p is not None and math.isfinite(p)]
    out: list[float | None] = [None] * len(pvalues)
    if not valid:
        return out
    valid.sort(key=lambda item: item[1])
    m, previous = len(valid), 1.0
    for rank in range(m, 0, -1):
        index, p = valid[rank - 1]
        previous = min(previous, p * m / rank, 1.0)
        out[index] = previous
    return out


def logsumexp(values: Sequence[float]) -> float:
    if not values:
        return -math.inf
    top = max(values)
    if top == -math.inf:
        return -math.inf
    return top + math.log(math.fsum(math.exp(v - top) for v in values))


def logdiff(a: float, b: float) -> float:
    """log(exp(a) - exp(b)) for a > b, computed stably."""
    if not a > b:
        raise ValueError("logdiff requires a > b")
    return a + math.log1p(-math.exp(b - a))
