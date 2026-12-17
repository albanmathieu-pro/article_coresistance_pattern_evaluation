#!/usr/bin/env python3
"""Check contig_reference_exact_60k.R against a synthetic set whose answers are known.

    python3 check_reference.py --set /path/to/testset

Every quantity is worked out again here from the gene coordinates, by sorting the distances,
without reading the R code; the hand-written distances of expected_distances.csv anchor the rest.
Prints one line per check and exits 1 if any fails.
"""
import argparse, sys
from pathlib import Path
import numpy as np
import pandas as pd

def dir_dist(s1, e1, s2, e2, length):
    if s1 <= e2 and s2 <= e1:
        return 0.0, False
    wrapped = e1 >= s2
    return (float(length - e1 + s2) if wrapped else float(s2 - e1)), wrapped

def pair_distance(s1, e1, s2, e2, length, closed):
    df, wf = dir_dist(s1, e1, s2, e2, length)
    dr, wr = dir_dist(s2, e2, s1, e1, length)
    fic_f, fic_r = wf and not closed, wr and not closed
    if fic_f != fic_r:
        return dr if fic_f else df
    return min(df, dr)

FAILS = []
def check(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f"  — {detail}" if detail else ""))
    if not ok:
        FAILS.append(name)

ap = argparse.ArgumentParser(); ap.add_argument("--set", required=True); a = ap.parse_args()
S = Path(a.set)
ref_dir = S / "contig_reference"
out = []
for g in (S / "genomes.txt").read_text().split():
    f = ref_dir / g / f"{g}_ARG-CONTIG_reference.csv.gz"
    out.append(pd.read_csv(f))
R = pd.concat(out, ignore_index=True)
print(f"{len(R)} couples read from the output of the R script\n")

# ---- 1. distances -----------------------------------------------------------------------------
E = pd.read_csv(S / "expected_distances.csv")
m = E.merge(R[["Genome", "ARG_gene_id", "MRG_gene_id", "ARG_MRG_distance", "is_closed"]],
            on=["Genome", "ARG_gene_id", "MRG_gene_id"], suffixes=("", "_R"))
check("every hand-built couple is in the output", len(m) == len(E), f"{len(m)} of {len(E)}")
bad = m[m.expected_by_hand != m.ARG_MRG_distance]
check("distances equal the values worked out by hand", len(bad) == 0,
      "all nine cases" if len(bad) == 0 else bad[["case", "expected_by_hand", "ARG_MRG_distance"]].to_string(index=False))
for kind, sel in [("linear contigs", ~m.is_closed_R.astype(bool)), ("closed replicons", m.is_closed_R.astype(bool))]:
    s = m[sel]
    check(f"  {kind}: {len(s)} cases", bool((s.expected_by_hand == s.ARG_MRG_distance).all()))

# ---- 2. ranks ---------------------------------------------------------------------------------
T = pd.read_csv(S / "expected_ranks.csv")
exp = []
for g, tg in T.groupby("Genome"):
    gc = pd.read_csv(S / "anvio" / g / f"{g}_summary_AA" / "bin_by_bin" / "EVERYTHING" / "EVERYTHING-gene_calls.txt", sep="\t")
    dd = pd.read_csv(S / "distance" / g / f"{g}_ARG-MRG_distances.csv")
    length = dict(zip(dd.contig, dd.contig_length)); closed = dict(zip(dd.contig, dd.is_closed))
    for r in tg.itertuples():
        gs = gc[gc.contig == r.contig]
        arg = gs[gs.gene_callers_id == r.ARG_gene_id].iloc[0]
        others = gs[gs.gene_callers_id != r.ARG_gene_id]
        d = np.array([pair_distance(arg.start, arg.stop, o.start, o.stop, length[r.contig], bool(closed[r.contig]))
                      for o in others.itertuples()])
        ids = others.gene_callers_id.values
        dm = d[ids == r.MRG_gene_id][0]
        ref = d[ids != r.MRG_gene_id]
        n_closer = int((ref < dm).sum()); n_tie = int((ref == dm).sum())
        n_ref = len(ref)
        exp.append({"Genome": g, "ARG_gene_id": r.ARG_gene_id, "MRG_gene_id": r.MRG_gene_id,
                    "ARG_Class": r.ARG_Class, "rank_position": r.rank_position, "zone": r.zone,
                    "e_dist": dm, "e_n_ref": n_ref, "e_n_closer": n_closer, "e_n_tie": n_tie,
                    "e_median": float(np.median(ref)),
                    "e_below": int(dm < np.median(ref)),
                    "e_rank_mid": (n_closer + 0.5 * n_tie + 0.5) / (n_ref + 1)})
X = pd.DataFrame(exp).merge(R, on=["Genome", "ARG_gene_id", "MRG_gene_id"])
check("every couple of the rank set is in the output", len(X) == len(T), f"{len(X)} of {len(T)}")
for col, ecol in [("ARG_MRG_distance", "e_dist"), ("n_ref_all", "e_n_ref"), ("n_closer_all", "e_n_closer"),
                  ("n_tie_all", "e_n_tie"), ("Below_median_all", "e_below")]:
    check(f"{col} matches the value computed from the coordinates", bool((X[col] == X[ecol]).all()),
          f"{int((X[col] != X[ecol]).sum())} differ")
check("Ref_median_all matches", bool(np.allclose(X.Ref_median_all, X.e_median)))
check("Rank_mid_all matches", bool(np.allclose(X.Rank_mid_all, X.e_rank_mid)))
check("the MRG drawn at position j has exactly j - 1 genes closer",
      bool((X.n_closer_all == X.rank_position - 1).all()),
      f"{int((X.n_closer_all != X.rank_position - 1).sum())} differ")
check("no ties on these contigs", bool((X.n_tie_all == 0).all()))

# ---- 3. the four thresholds -------------------------------------------------------------------
EPS = 1e-9
n_ref = int(X.n_ref_all.iloc[0]); N = n_ref + 1
for q, nm in [(0.10, "10 %"), (0.05, "5 %"), (0.02, "2 %")]:
    y = (X.n_closer_all + 0.5 * X.n_tie_all + 0.5 <= q * N + EPS).astype(int)
    p0 = (np.floor(q * N - 0.5 + EPS) + 1) / N
    cut = int(np.floor(q * N + 0.5))
    check(f"the {nm} band holds the {cut} nearest genes, p0 = {p0:.6f}",
          bool((y == (X.rank_position <= cut)).all()),
          f"observed {y.mean():.4f}, expected {p0:.4f} under H0")
check("below the median is the first half of the ranks",
      bool((X.Below_median_all == (X.rank_position <= n_ref // 2)).all()),
      f"median cut at position {n_ref // 2} of {n_ref}")

# ---- 4. what each class was simulated with ------------------------------------------------------
M = pd.read_csv(S / "expected_models.csv").set_index("ARG_Class")
cut2 = int(np.floor(0.02 * N + 0.5))
rows = []
for cls, s in X.groupby("ARG_Class"):
    rows.append({"ARG_Class": cls, "couples": len(s),
                 "observed_in_2pct": (s.rank_position <= cut2).mean(), "simulated": M.loc[cls, "simulated_P_in_2pct"],
                 "observed_below_median": s.Below_median_all.mean(), "simulated_median": M.loc[cls, "simulated_P_below_median"]})
C = pd.DataFrame(rows)
print("\n" + C.round(4).to_string(index=False))
for r in C.itertuples():
    se = np.sqrt(r.simulated * (1 - r.simulated) / r.couples)
    check(f"{r.ARG_Class}: share in the 2 % band is the simulated one",
          abs(r.observed_in_2pct - r.simulated) < 4 * se + 1e-12,
          f"{r.observed_in_2pct:.4f} against {r.simulated:.4f} (4 SE = {4 * se:.4f})")
    se = np.sqrt(r.simulated_median * (1 - r.simulated_median) / r.couples)
    check(f"{r.ARG_Class}: share below the median is the simulated one",
          abs(r.observed_below_median - r.simulated_median) < 4 * se,
          f"{r.observed_below_median:.4f} against {r.simulated_median:.4f}")

print("\n" + ("ALL CHECKS PASSED" if not FAILS else f"{len(FAILS)} CHECK(S) FAILED: " + ", ".join(FAILS)))
sys.exit(1 if FAILS else 0)
