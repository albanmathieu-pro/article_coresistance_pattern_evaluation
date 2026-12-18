#!/usr/bin/env python3
"""Check blast_glmm_rank_paper_60k.R against the synthetic set.

    python3 check_glmm.py --set /path/to/testset --glmm /path/to/glmm_output

Each ARG class was simulated with a known probability of landing in the 2 % band and below the
median. With no variance between species, the model's odds ratio must be the odds of the observed
share divided by the odds under H0, and its confidence interval must cover the simulated value.
"""
import argparse, sys
from pathlib import Path
import numpy as np
import pandas as pd

FAILS = []
def check(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  — {detail}" if detail else ""))
    if not ok:
        FAILS.append(name)

def odds(p):
    return p / (1 - p)

ap = argparse.ArgumentParser(); ap.add_argument("--set", required=True); ap.add_argument("--glmm", required=True)
a = ap.parse_args()
S, G = Path(a.set), Path(a.glmm)
T = pd.read_csv(S / "expected_ranks.csv")
M = pd.read_csv(S / "expected_models.csv").set_index("ARG_Class")
ref = []
for g in T.Genome.unique():
    ref.append(pd.read_csv(S / "contig_reference" / g / f"{g}_ARG-CONTIG_reference.csv.gz"))
R = pd.concat(ref, ignore_index=True).merge(T, on=["Genome", "ARG_gene_id", "MRG_gene_id"])
N = int(R.n_ref_all.iloc[0]) + 1
cut2 = int(np.floor(0.02 * N + 0.5))
p0 = (np.floor(0.02 * N - 0.5 + 1e-9) + 1) / N
R["in2"] = (R.rank_position <= cut2).astype(int)
print(f"{len(R)} couples, |S| = {N}, 2 % band = {cut2} genes, p0 = {p0:.6f}\n")

def flagged(r):
    """The rule the analysis uses. Two reasons, one label: the fit is unstable (Hessian not positive
    definite, or a random-effect SD above 5), or a random-effect SD is estimated at 0, which leaves the
    Wald test treating a group's couples as independent. Both are left uninterpreted."""
    return (not bool(r.Hessian_PD)) or bool(r.Large_SD) or bool(r.Boundary_SD)

def sds_flat(r):
    """All random-effect standard deviations at zero: the model's odds ratio is then the pooled one."""
    return all(np.isnan(x) or x < 0.05 for x in (r.SD_species, r.SD_genome, r.SD_ARG_copy))

n_couples_per_copy = len(R) / R.groupby(["Genome", "ARG_gene_id"]).ngroups
print(f"couples per ARG copy in this set: {n_couples_per_copy:.2f}")
print("With one couple per copy the ARG-copy random effect of M3 cannot be told from the "
      "observation itself, so M3 must come back flagged, not right.\n")

P2 = pd.read_csv(G / "P2_ARG_class.csv")
main = P2[(P2.Response == "rank02_all") & (P2.Model == "M1_copy")]
check("part 2 fitted both ARG classes at the 2 % threshold", len(main) == 2, f"{len(main)} rows")
for r in main.itertuples():
    cls = r.ARG_Class
    obs = R[R.ARG_Class == cls].in2.mean()
    want = odds(obs) / odds(p0)
    sim = M.loc[cls, "expected_OR_2pct"]
    check(f"{cls}: the fit is usable", not flagged(r),
          f"Hessian positive definite {r.Hessian_PD}, large SD {r.Large_SD}")
    check(f"{cls}: the model returns the odds ratio of the share it was given",
          abs(np.log(r.OR_vs_H0 / want)) < 0.10,
          f"model {r.OR_vs_H0:.3f}, share {obs:.4f} gives {want:.3f}")
    check(f"{cls}: the confidence interval covers the simulated odds ratio",
          r.OR_low <= sim <= r.OR_high, f"{r.OR_low:.3f}–{r.OR_high:.3f} against {sim:.3f}")
    want_dir = "MRG closer" if sim > 1 else "MRG farther"
    check(f"{cls}: called {want_dir}", r.Direction == want_dir, f"{r.Direction}, BH p = {r.p_BH:.2e}")

med = P2[(P2.Response == "median_all") & (P2.Model == "M3_couple")]
for r in med.itertuples():
    cls = r.ARG_Class
    obs = R[R.ARG_Class == cls].Below_median_all.mean()
    sim = M.loc[cls, "expected_OR_median"]
    if flagged(r):
        check(f"{cls}, median with M3: the unusable fit is flagged and set aside",
              r.Direction == "fit flagged",
              f"Hessian positive definite {r.Hessian_PD}, SD of the ARG copy {r.SD_ARG_copy:.3f}")
    elif sds_flat(r):
        check(f"{cls}, median with M3: the model returns the odds ratio of its share",
              abs(np.log(r.OR_vs_H0 / odds(obs))) < 0.10,
              f"model {r.OR_vs_H0:.3f}, share {obs:.4f} gives {odds(obs):.3f}")
    else:
        # a non-zero ARG-copy variance makes the typical-copy odds ratio smaller than the pooled one
        check(f"{cls}, median with M3: the typical copy sits below the pooled share, as it must "
              f"when the copy variance is not zero",
              0 < r.OR_vs_H0 <= odds(obs) * 1.02 and r.Direction != "fit flagged",
              f"model {r.OR_vs_H0:.3f}, pooled {odds(obs):.3f}, SD of the ARG copy {r.SD_ARG_copy:.3f}")
    check(f"{cls}, median: the direction is the simulated one",
          (r.OR_vs_H0 > 1) == (sim > 1), f"model {r.OR_vs_H0:.3f}, simulated {sim:.3f}")

P1 = pd.read_csv(G / "P1_global.csv")
obs = R.in2.mean(); want = odds(obs) / odds(p0)
for mdl in ("M1", "M2", "M3"):
    r = P1[(P1.Response == "rank02_all") & (P1.Model == mdl)].iloc[0]
    if mdl == "M3":
        check("global M3 at 2 % is flagged, as it must be when each ARG copy carries one couple",
              flagged(r), f"SD of the ARG copy {r.SD_ARG_copy:.1f}, large SD {r.Large_SD}")
        continue
    check(f"global {mdl} at 2 % returns the odds ratio of the pooled share",
          abs(np.log(r.OR_vs_H0 / want)) < 0.15, f"{r.OR_vs_H0:.3f} against {want:.3f}")
    check(f"global {mdl}: the species standard deviation is near zero, as simulated",
          r.SD_species < 0.35, f"SD = {r.SD_species:.3f}")

print("\n" + ("ALL CHECKS PASSED" if not FAILS else f"{len(FAILS)} CHECK(S) FAILED: " + ", ".join(FAILS)))
sys.exit(1 if FAILS else 0)
