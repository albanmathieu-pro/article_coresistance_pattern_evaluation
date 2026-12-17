"""The enrichment test of the COG part: a Mantel-Haenszel odds ratio and a CMH test, stratified
by species, and the Benjamini-Hochberg correction. Pulled out of the analysis so that it can be
tested on data whose answer is known."""
import numpy as np
from scipy.stats import chi2

def cmh(a, b, c, d):
    """Mantel-Haenszel common odds ratio and continuity-corrected CMH test over strata.

    Each stratum is a 2x2 table
                      with item   without item
        close copies      a            b
        other copies      c            d
    Strata with fewer than two observations carry no information and are dropped.
    Returns (odds ratio, p-value); the odds ratio is nan when a margin is empty throughout.
    """
    a, b, c, d = (np.asarray(x, float) for x in (a, b, c, d))
    n = a + b + c + d
    keep = n > 1
    a, b, c, d, n = a[keep], b[keep], c[keep], d[keep], n[keep]
    if len(n) == 0:
        return np.nan, 1.0
    num, den = (a * d / n).sum(), (b * c / n).sum()
    orr = num / den if den > 0 else np.inf if num > 0 else np.nan
    e = (a + b) * (a + c) / n
    v = (a + b) * (c + d) * (a + c) * (b + d) / (n ** 2 * (n - 1))
    V = v.sum()
    if V <= 0:
        return orr, 1.0
    chi = (abs((a - e).sum()) - 0.5) ** 2 / V
    return orr, float(chi2.sf(chi, 1))

def bh(p):
    """Benjamini-Hochberg adjusted p-values, in the order given."""
    p = np.asarray(p, float)
    n = len(p)
    if n == 0:
        return p
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1.0)
