#!/usr/bin/env python3
"""Check the COG enrichment test on tables whose answer is known.

    python3 test_cog_cmh.py

Six checks: a known common odds ratio is recovered; a null gives p-values that are uniform and
survives the BH correction; stratifying undoes a confounding that the pooled table gets wrong;
with one stratum the test agrees with a chi-square computed another way; the odds ratio reads the
right way round; and the BH correction holds the false discovery rate.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from scipy.stats import chi2, chi2_contingency
from cog_cmh import cmh, bh

FAILS = []
def check(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  — {detail}" if detail else ""))
    if not ok:
        FAILS.append(name)

def draw(rng, n_species, n_close, n_other, base, true_or):
    """One 2x2 table per species: the item's prevalence differs between species, the odds ratio
    between close and other copies is the same everywhere."""
    a = b = c = d = []
    A, B, C, D = [], [], [], []
    for p0 in base:
        o0 = p0 / (1 - p0)
        p1 = (o0 * true_or) / (1 + o0 * true_or)
        x1 = rng.binomial(n_close, p1); x0 = rng.binomial(n_other, p0)
        A.append(x1); B.append(n_close - x1); C.append(x0); D.append(n_other - x0)
    return map(np.array, (A, B, C, D))

rng = np.random.default_rng(20261216)

# 1. a known common odds ratio
for true_or in (1.0, 2.5, 8.0, 0.3):
    ests = []
    for _ in range(200):
        base = rng.uniform(0.05, 0.5, 30)
        A, B, C, D = draw(rng, 30, 200, 200, base, true_or)
        ests.append(cmh(A, B, C, D)[0])
    med = float(np.median(ests))
    check(f"a common odds ratio of {true_or} is recovered", abs(np.log(med / true_or)) < 0.08,
          f"median over 200 runs: {med:.3f}")

# 2. the null: p-values uniform, and nothing survives BH
ps = []
for _ in range(2000):
    base = rng.uniform(0.05, 0.5, 20)
    A, B, C, D = draw(rng, 20, 100, 100, base, 1.0)
    ps.append(cmh(A, B, C, D)[1])
ps = np.array(ps)
share05 = (ps < 0.05).mean()
check("under the null, 5 % of the tests fall below p = 0.05", 0.03 < share05 < 0.07, f"{share05:.3f}")
check("under the null, the continuity correction makes the test conservative, not liberal",
      share05 <= 0.055, f"{share05:.3f} at the 0.05 level")
check("under the null, BH at 0.01 keeps nothing", (bh(ps) <= 0.01).sum() == 0,
      f"{int((bh(ps) <= 0.01).sum())} of {len(ps)}")

# 3. confounding by species: the pooled table is wrong, the stratified one is not
#    Species 1 carries the item often and holds most of the close copies; species 2 is the other way
#    round. Inside each species the item is no commoner among close copies than among the others.
#              close with / without      other with / without
#    species 1       80  /  20                 8  /   2        (4 in 5 either way)
#    species 2        1  /   9                10  /  90        (1 in 10 either way)
A = np.array([80, 1]); B = np.array([20, 9]); C = np.array([8, 10]); D = np.array([2, 90])
orr, p = cmh(A, B, C, D)
pooled = (A.sum() * D.sum()) / (B.sum() * C.sum())
check("stratified by species, a confounded table gives an odds ratio of 1",
      abs(np.log(orr)) < 0.05, f"Mantel-Haenszel {orr:.3f}, pooled over species {pooled:.3f}")
check("the pooled table is the one that goes wrong", pooled > 3,
      f"pooled {pooled:.2f} where the truth is 1")

# 4. one stratum: the Mantel-Haenszel statistic is the corrected chi-square times (n-1)/n
A, B, C, D = np.array([30]), np.array([70]), np.array([15]), np.array([85])
orr, p = cmh(A, B, C, D)
n = 200
chi_yates, p_yates, _, _ = chi2_contingency(np.array([[30, 70], [15, 85]]), correction=True)
p_expected = float(chi2.sf(chi_yates * (n - 1) / n, 1))
check("with one stratum the p-value is the corrected chi-square scaled by (n-1)/n",
      abs(p - p_expected) < 1e-12, f"{p:.6g} against {p_expected:.6g}; uncorrected scaling gives {p_yates:.6g}")
check("that scaling makes the test slightly more conservative than the plain chi-square", p > p_yates,
      f"{p:.6g} > {p_yates:.6g}")
check("with one stratum the odds ratio is the plain one", abs(orr - (30 * 85) / (70 * 15)) < 1e-10,
      f"{orr:.4f}")

# 5. direction
A, B, C, D = np.array([80]), np.array([20]), np.array([20]), np.array([80])
check("an item commoner among close copies gives an odds ratio above 1", cmh(A, B, C, D)[0] > 1,
      f"{cmh(A, B, C, D)[0]:.2f}")
check("an item rarer among close copies gives an odds ratio below 1", cmh(C, D, A, B)[0] < 1,
      f"{cmh(C, D, A, B)[0]:.3f}")

# 6. the BH correction holds the false discovery rate
fdrs = []
for _ in range(60):
    ps, truth = [], []
    for i in range(400):
        real = i < 40                      # one in ten items is a real effect
        base = rng.uniform(0.05, 0.4, 15)
        A, B, C, D = draw(rng, 15, 150, 150, base, 3.0 if real else 1.0)
        ps.append(cmh(A, B, C, D)[1]); truth.append(real)
    q = bh(ps); sel = q <= 0.05
    if sel.sum():
        fdrs.append((~np.array(truth)[sel]).mean())
check("BH at 0.05 holds the false discovery rate under 5 %", np.mean(fdrs) <= 0.05,
      f"mean false discovery rate over {len(fdrs)} runs: {np.mean(fdrs):.4f}")

print("\n" + ("ALL CHECKS PASSED" if not FAILS else f"{len(FAILS)} CHECK(S) FAILED: " + ", ".join(FAILS)))
sys.exit(1 if FAILS else 0)
