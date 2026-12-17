#!/usr/bin/env python3
"""Build a synthetic ARG-MRG data set whose answers are known, in the exact input format of
contig_reference_exact_60k.R and blast_glmm_rank_paper_60k.R.

    python3 make_test_data.py --out /path/to/testset

It writes, under --out:
    distance/<genome>/<genome>_ARG-MRG_distances.csv
    anvio/<genome>/<genome>_summary_AA/bin_by_bin/EVERYTHING/EVERYTHING-gene_calls.txt
    pairs.csv.gz (every couple), pairs_rank.csv.gz (the rank set alone), species.csv, genomes.txt
    expected_distances.csv   one row per hand-built couple, with the distance worked out by hand
    expected_ranks.csv       one row per couple of the rank set, with its rank worked out from the
                             sorted distances, independently of the R code
    expected_models.csv      the odds ratio each ARG class was simulated with

Two genomes carry the hand-built distance cases (linear and circular, both directions, overlap,
wrap). The rest carry the rank and class cases: a linear contig whose genes sit at increasing
distances from the ARG, so the rank of a gene is its position and no two genes tie.
"""
import argparse, gzip, os
from pathlib import Path
import numpy as np
import pandas as pd

# ---- the distance of the analysis, written again from its definition --------------------------
def dir_dist(s1, e1, s2, e2, length):
    """End of gene 1 to start of gene 2, going one way round; 0 if they overlap."""
    overlap = s1 <= e2 and s2 <= e1
    if overlap:
        return 0.0, False, True
    wrapped = e1 >= s2
    return (float(length - e1 + s2) if wrapped else float(s2 - e1)), wrapped, False

def pair_distance(s1, e1, s2, e2, length, closed):
    """The distance kept: on a closed replicon the shorter arc, on a linear contig the direct gap."""
    df, wf, ov = dir_dist(s1, e1, s2, e2, length)
    dr, wr, _ = dir_dist(s2, e2, s1, e1, length)
    fic_f = wf and not closed          # going this way would cross an origin a linear contig has not got
    fic_r = wr and not closed
    if fic_f != fic_r:
        return dr if fic_f else df
    return min(df, dr)

# ---- hand-built distance cases ---------------------------------------------------------------
# contig, closed, ARG start/stop, MRG start/stop, distance worked out by hand, what it tests
HAND = [
    ("lin1", False, 10000, 11000, 12000, 13000,  1000.0, "linear, MRG to the right: 12000 - 11000"),
    ("lin1", False, 10000, 11000,  5000,  6000,  4000.0, "linear, MRG to the left: 10000 - 6000"),
    ("lin1", False, 10000, 11000, 10500, 11500,     0.0, "overlapping genes"),
    ("lin1", False, 10000, 11000, 11001, 11900,     1.0, "adjacent genes, one base apart"),
    ("cir1", True,  10000, 11000, 95000, 96000, 14000.0, "closed, shorter the other way round: 100000 - 96000 + 10000"),
    ("cir1", True,  10000, 11000, 20000, 21000,  9000.0, "closed, shorter the direct way: 20000 - 11000"),
    ("cir2", True,  98000, 99000,  2000,  3000,  3000.0, "closed, crossing the origin: 100000 - 99000 + 2000"),
    ("lin2", False, 98000, 99000,  2000,  3000, 95000.0, "same genes on a linear contig: no crossing, 98000 - 3000"),
    ("cir3", True,  10000, 11000, 60500, 61500, 48500.0, "closed, the two arcs nearly equal: 48500 against 49500"),
]
LEN = 100000

def hand_genome(out, genome="TESTDIST"):
    genes, couples, expected = [], [], []
    gid = 1
    by_contig = {}
    for contig, closed, a1, a2, m1, m2, d, note in HAND:
        by_contig.setdefault((contig, closed), {"arg": (a1, a2), "mrgs": []})
        by_contig[(contig, closed)]["mrgs"].append((m1, m2, d, note))
    for (contig, closed), v in by_contig.items():
        a1, a2 = v["arg"]
        arg_id = gid; gid += 1
        genes.append((arg_id, contig, a1, a2))
        for m1, m2, d, note in v["mrgs"]:
            mid = gid; gid += 1
            genes.append((mid, contig, m1, m2))
            fwd, _, _ = dir_dist(a1, a2, m1, m2, LEN)
            got = pair_distance(a1, a2, m1, m2, LEN, closed)
            couples.append((arg_id, mid, m1, m2, a1, a2, contig, LEN, closed, fwd))
            expected.append((genome, arg_id, mid, contig, closed, d, got, note))
        # two filler genes, so that the contig has a reference of its own
        for off in (30000, 45000):
            genes.append((gid, contig, off, off + 800)); gid += 1
    return genes, couples, expected

# ---- rank and class cases --------------------------------------------------------------------
# One contig per ARG copy: the ARG first, then genes at increasing distance from it, so that the
# rank of a gene is its position and no two genes of the contig tie. Each couple's MRG is drawn
# from one of three zones, with the probabilities the class is simulated with:
#   A  the closest 2 % of the contig's genes
#   B  below the median but outside the 2 % band
#   C  beyond the median
ZONES = {
    "short_class": {"A": 0.30, "B": 0.45, "C": 0.25},   # MRGs close to the ARG
    "long_class":  {"A": 0.005, "B": 0.195, "C": 0.80},  # MRGs far from the ARG
}

def copy_contig(contig, n_genes, first_id):
    """The genes of one contig: the ARG, then n_genes - 1 genes at 1 kb steps away from it."""
    length = n_genes * 1000 + 20000
    genes = [(first_id, contig, 1000, 1500)]
    for i in range(n_genes - 1):
        s = 3000 + i * 1000
        genes.append((first_id + 1 + i, contig, s, s + 500))
    return genes, length

def draw_rank(rng, cls, n_other):
    """A rank position in 1..n_other, in the zone the class is simulated with."""
    cut2 = int(np.floor(0.02 * n_other + 0.5))      # last position inside the 2 % band
    cutmed = n_other // 2                            # last position below the median
    z = ZONES[cls]
    u = rng.random()
    if u < z["A"]:
        return rng.integers(1, cut2 + 1), "A"
    if u < z["A"] + z["B"]:
        return rng.integers(cut2 + 1, cutmed + 1), "B"
    return rng.integers(cutmed + 1, n_other + 1), "C"

def write_genome(out, g, genes, couples):
    d = Path(out) / "distance" / g; d.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(couples, columns=["ARG_gene_id", "MRG_gene_id", "MRG_start", "MRG_stop", "ARG_start",
                                   "ARG_stop", "contig", "contig_length", "is_closed", "Distance"]
                 ).to_csv(d / f"{g}_ARG-MRG_distances.csv", index=False)
    a = Path(out) / "anvio" / g / f"{g}_summary_AA" / "bin_by_bin" / "EVERYTHING"
    a.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(genes, columns=["gene_callers_id", "contig", "start", "stop"]
                 ).to_csv(a / "EVERYTHING-gene_calls.txt", sep="\t", index=False)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--genomes", type=int, default=400, help="genomes of the rank and class set")
    ap.add_argument("--species", type=int, default=20)
    ap.add_argument("--genes", type=int, default=200, help="genes on each contig of the rank set")
    ap.add_argument("--copies", type=int, default=5, help="ARG copies per class and per genome")
    ap.add_argument("--seed", type=int, default=20261216)
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(a.seed)

    genes, couples, expected = hand_genome(out)
    write_genome(out, "TESTDIST", genes, couples)
    pd.DataFrame(expected, columns=["Genome", "ARG_gene_id", "MRG_gene_id", "contig", "is_closed",
                                    "expected_by_hand", "from_this_script", "case"]
                 ).to_csv(out / "expected_distances.csv", index=False)

    pairs = [pd.DataFrame([("TESTDIST", "Test species 0", c[0], c[1], "ARG|handARG", "MRG|handMRG",
                            pair_distance(c[4], c[5], c[2], c[3], c[7], c[8]), "hand_class", "Hand compound")
                           for c in couples],
                          columns=["Genome", "Species", "ARG_gene_id", "Target_gene_id", "ARG", "MRG",
                                   "ARG_MRG_distance", "ARG_Class", "MRG_Class"])]
    glist, truth_all = ["TESTDIST"], []
    n_other = a.genes - 1
    for k in range(a.genomes):
        g = f"TESTR{k + 1:05d}"; glist.append(g)
        sp = f"Test species {k % a.species + 1}"
        genes_g, couples_g, rows = [], [], []
        copies = [(c, i) for c in ZONES for i in range(a.copies)]
        for ci, (cls, _) in enumerate(copies):
            contig = f"c{ci + 1:02d}"
            first = 1 + ci * a.genes
            gg, length = copy_contig(contig, a.genes, first)
            genes_g.extend(gg)
            j, zone = draw_rank(rng, cls, n_other)
            arg = gg[0]; mrg = gg[j]
            fwd, _, _ = dir_dist(arg[2], arg[3], mrg[2], mrg[3], length)
            couples_g.append((arg[0], mrg[0], mrg[2], mrg[3], arg[2], arg[3], contig, length, False, fwd))
            dist = pair_distance(arg[2], arg[3], mrg[2], mrg[3], length, False)
            rows.append((g, sp, arg[0], mrg[0], f"ARG|{cls}", "MRG|testmrg", dist, cls, "Test compound"))
            truth_all.append((g, sp, contig, arg[0], mrg[0], cls, int(j), zone, n_other))
        write_genome(out, g, genes_g, couples_g)
        pairs.append(pd.DataFrame(rows, columns=["Genome", "Species", "ARG_gene_id", "Target_gene_id",
                                                 "ARG", "MRG", "ARG_MRG_distance", "ARG_Class", "MRG_Class"]))
    P = pd.concat(pairs, ignore_index=True)
    with gzip.open(out / "pairs.csv.gz", "wt") as f:
        P.to_csv(f, index=False)
    # The hand-built genome has contigs of four to seven genes. The closest 2 % of so few genes is
    # empty, so the models have no null probability to offset against and the GLMM script stops on
    # purpose. Those couples are for the distances; the models get the rank genomes alone.
    PR = pd.concat(pairs[1:], ignore_index=True)
    with gzip.open(out / "pairs_rank.csv.gz", "wt") as f:
        PR.to_csv(f, index=False)
    pd.DataFrame({"Genome": glist, "Genus": ["Testus"] * len(glist)}).to_csv(out / "species.csv", index=False)
    (out / "genomes.txt").write_text("\n".join(glist) + "\n")
    T = pd.DataFrame(truth_all, columns=["Genome", "Species", "contig", "ARG_gene_id", "MRG_gene_id",
                                         "ARG_Class", "rank_position", "zone", "n_other"])
    T.to_csv(out / "expected_ranks.csv", index=False)
    cut2 = int(np.floor(0.02 * n_other + 0.5)); p0 = cut2 / n_other
    rows = []
    for cls, z in ZONES.items():
        q = z["A"]; qm = z["A"] + z["B"]
        rows.append({"ARG_Class": cls, "simulated_P_in_2pct": q, "p0_2pct": p0,
                     "expected_OR_2pct": (q / (1 - q)) / (p0 / (1 - p0)),
                     "simulated_P_below_median": qm, "expected_OR_median": (qm / (1 - qm)) / 1.0})
    pd.DataFrame(rows).to_csv(out / "expected_models.csv", index=False)
    print(f"{len(glist)} genomes, {len(P)} couples, {len(T)} in the rank set")
    print(f"pairs.csv.gz: every couple; pairs_rank.csv.gz: {len(PR)} couples for the models")
    print(f"2 % band: {cut2} of {n_other} genes, p0 = {p0:.6f}; median cut at position {n_other // 2}")
