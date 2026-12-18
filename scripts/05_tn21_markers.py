#!/usr/bin/env python3
"""Tn21 markers around the mercury-resistance genes (Figure 7).

    python3 05_tn21_markers.py --pairs data/PAIRS_classified_random.csv.gz \
        --gene-calls data/gene_calls --out results/tn21
    python3 05_tn21_markers.py --table figures_data/tn21_mer_markers.csv   # the test alone

Downloads the Tn21 reference (GenBank AF071413) from NCBI, keeps five marker proteins,
collects the proteins encoded within 10 kb of every mercury-resistance gene, and searches
them with DIAMOND. Needs diamond >= 2.0 on the PATH, pandas, numpy and scipy.
"""
import argparse, re, subprocess, sys, urllib.request
from pathlib import Path
import numpy as np, pandas as pd

EUTILS = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
          "?db=nuccore&id=AF071413&rettype=fasta_cds_aa&retmode=text")
MARKERS = {"TnpA_Tn21": r"\[gene=tnpA\]", "TnpR_Tn21": r"\[gene=tnpR\]",
           "TnpM_Tn21": r"\[gene=tnpM\]", "Urf2_Tn21": r"\[gene=urf2\]",
           "IntI1_Tn21": r"\[gene=intI1\]"}
WIN, CLOSE, FAR, MIN_ID = 10_000, 50_000, 500_000, 90.0
# In2 cut the ancestral urf2M in two: Tn21 keeps a 235-aa fragment, integron-free mercury
# transposons keep the whole gene at about 329 aa. Length tells the two states apart.
CUT_AA, WHOLE_AA = (215, 255), 300

def fetch_markers(out):
    txt = urllib.request.urlopen(EUTILS).read().decode()
    seqs, cur = {}, None
    for line in txt.splitlines():
        if line.startswith(">"): cur = line; seqs[cur] = []
        elif cur: seqs[cur].append(line.strip())
    with open(out / "markers.faa", "w") as f:
        for name, pat in MARKERS.items():
            hit = next((h for h in seqs if re.search(pat, h)), None)
            if hit is None: raise SystemExit(f"{name} not found in AF071413")
            f.write(f">{name}\n{''.join(seqs[hit])}\n")
    return out / "markers.faa"

def gene_calls(folder, genome):
    """(id, contig, start, stop, aa) for one genome, streamed."""
    p = Path(folder) / f"{genome}.gene_calls.txt"
    out = []
    with open(p) as f:
        head = f.readline().rstrip("\n").split("\t")
        i = [head.index(c) for c in ("gene_callers_id", "contig", "start", "stop", "aa_sequence")]
        for line in f:
            v = line.rstrip("\n").split("\t")
            out.append((int(v[i[0]]), v[i[1]], int(v[i[2]]), int(v[i[3]]), v[i[4]]))
    return out

def collect(df, folder, label):
    recs = []
    for g in sorted(df.Genome.unique()):
        try: gc = gene_calls(folder, g)
        except OSError: continue
        by_id = {r[0]: r for r in gc}
        for r in df[df.Genome == g].itertuples():
            m = by_id.get(r.Target_gene_id)
            if m is None: continue
            _, ctg, s, e, _ = m
            for gid, c2, s2, e2, aa in gc:
                if c2 == ctg and gid != r.Target_gene_id and s2 < e + WIN and e2 > s - WIN and aa:
                    recs.append((label, g, r.Target_gene_id, r.mer_gene,
                                 int(r.ARG_MRG_distance), gid, aa.replace("*", "")))
    return recs

def search(a, out):
    """Fetch the markers, collect the neighbours of every mer gene, run DIAMOND; one row per mer gene."""
    markers = fetch_markers(out)
    P = pd.read_csv(a.pairs, usecols=["Genome", "Species", "ARG_gene_id", "Target_gene_id",
                                      "ARG", "MRG", "ARG_Class", "MRG_Class", "ARG_MRG_distance"])
    hg = P[P.MRG_Class == "Mercury (Hg)"].copy()
    hg["mer_gene"] = hg.MRG.str.split("|").str[1]
    sets = {"close": hg[hg.ARG_MRG_distance <= CLOSE], "far": hg[hg.ARG_MRG_distance > FAR]}
    recs = [r for lab, d in sets.items() for r in collect(d, a.gene_calls, lab)]

    seq_by = {(g, gid): aa for _, g, _, _, _, gid, aa in recs}
    with open(out / "neighbours.faa", "w") as f:
        for (g, gid), aa in seq_by.items(): f.write(f">{g}|{gid}\n{aa}\n")
    subprocess.run(["diamond", "makedb", "--in", str(markers), "-d", str(out / "markers")],
                   check=True, capture_output=True)
    subprocess.run(["diamond", "blastp", "-q", str(out / "neighbours.faa"), "-d", str(out / "markers"),
                    "-o", str(out / "hits.tsv"), "-p", str(a.threads), "--max-target-seqs", "5",
                    "-e", "1e-10", "--query-cover", "50", "--subject-cover", "50", "--quiet",
                    "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "evalue", "bitscore"],
                   check=True)
    H = pd.read_csv(out / "hits.tsv", sep="\t",
                    names=["q", "marker", "pident", "len", "evalue", "bits"])
    best = H.sort_values("bits", ascending=False).drop_duplicates("q").set_index("q")

    length = {f"{g}|{gid}": len(aa) for _, g, _, _, _, gid, aa in recs}
    rows = {}
    for lab, g, mer_id, mer_name, d, gid, _ in recs:
        r = rows.setdefault((lab, g, mer_id),
                            {"mer": mer_name, "dist": d, "mk": {}, "cut": False, "whole": False})
        key = f"{g}|{gid}"
        if key in best.index:
            h = best.loc[key]
            r["mk"][h["marker"]] = max(r["mk"].get(h["marker"], 0), float(h["pident"]))
            if h["marker"] == "Urf2_Tn21":
                pid, ln = float(h["pident"]), length[key]
                if pid >= MIN_ID and CUT_AA[0] <= ln <= CUT_AA[1]: r["cut"] = True
                elif pid < MIN_ID and ln >= WHOLE_AA: r["whole"] = True
    T = pd.DataFrame([{"set": k[0], "Genome": k[1], "mer_id": k[2], "mer": v["mer"], "dist": v["dist"],
                       "urf2_cut": v["cut"], "urf2M_whole": v["whole"],
                       **{m: v["mk"].get(m, np.nan) for m in MARKERS}} for k, v in rows.items()])
    T["Species"] = T.Genome.map(P.drop_duplicates("Genome").set_index("Genome").Species)
    T.to_csv(out / "mer_markers.csv", index=False)
    return T

def main(a):
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    if a.table:      # replay the test from a saved table, without NCBI or DIAMOND
        T = pd.read_csv(a.table)
    else:
        if not (a.pairs and a.gene_calls):
            raise SystemExit("--pairs and --gene-calls are needed unless --table is given")
        T = search(a, out)

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from cog_cmh import cmh, bh                      # the statistic of the COG part, reused here

    def rbg(a, b, c, d):
        """Robins-Breslow-Greenland 95 % interval for the Mantel-Haenszel odds ratio."""
        a, b, c, d = (np.asarray(x, float) for x in (a, b, c, d))
        n = a + b + c + d
        k = n > 1
        a, b, c, d, n = a[k], b[k], c[k], d[k], n[k]
        R, S = a * d / n, b * c / n
        P, Q = (a + d) / n, (b + c) / n
        Rt, St = R.sum(), S.sum()
        if Rt <= 0 or St <= 0:
            return float("nan"), float("nan")
        v = ((P * R).sum() / (2 * Rt ** 2) + (P * S + Q * R).sum() / (2 * Rt * St)
             + (Q * S).sum() / (2 * St ** 2))
        return float(np.exp(np.log(Rt / St) - 1.96 * v ** .5)), float(np.exp(np.log(Rt / St) + 1.96 * v ** .5))

    # Species is a strong confounder: a test on the pooled table would be far too small. Every
    # marker is therefore tested by a CMH over species, exactly as the COG part does.
    marks = list(MARKERS) + ["urf2_cut", "urf2M_whole"]
    res = []
    for m in marks:
        hit = T[m] if m in ("urf2_cut", "urf2M_whole") else T[m] >= MIN_ID
        A, B, C, D = [], [], [], []
        for _, g in T.assign(hit=hit).groupby("Species"):
            cl, fr = g.set == "close", g.set == "far"
            A.append(int((cl & g.hit).sum())); B.append(int((cl & ~g.hit).sum()))
            C.append(int((fr & g.hit).sum())); D.append(int((fr & ~g.hit).sum()))
        orr, p = cmh(A, B, C, D)
        lo, hi = rbg(A, B, C, D)
        share = T.assign(hit=hit).groupby("set").hit.mean() * 100
        res.append((m, share.get("close", 0), share.get("far", 0), orr, lo, hi, p,
                    int((np.array(A) + np.array(B) + np.array(C) + np.array(D) > 1).sum())))
    # Benjamini-Hochberg over the five tests the paper reports; the raw TnpM and Urf2 identities are
    # printed for information, unadjusted (Urf2 is split into its two states above).
    REPORTED = ("urf2_cut", "IntI1_Tn21", "TnpA_Tn21", "urf2M_whole", "TnpR_Tn21")
    idx = [i for i, r in enumerate(res) if r[0] in REPORTED]
    q = [float("nan")] * len(res)
    for i, v in zip(idx, bh([res[i][6] for i in idx])): q[i] = float(v)
    print(f"\n{'marker':12s} {'close':>7s} {'far':>7s} {'OR MH':>7s} {'95 % CI':>15s} {'p CMH':>10s} {'p BH':>10s} {'strata':>7s}")
    for (m, cl, fr, orr, lo, hi, p, k), qq in zip(res, q):
        print(f"{m:12s} {cl:6.2f}% {fr:6.2f}% {orr:7.2f} {lo:6.2f}-{hi:<8.2f} {p:10.2e} {qq:10.2e} {k:7d}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--pairs")
    ap.add_argument("--gene-calls", help="folder of <genome>.gene_calls.txt files")
    ap.add_argument("--table", help="replay the test from a saved mer_markers table, e.g. figures_data/tn21_mer_markers.csv")
    ap.add_argument("--out", default="results/tn21")
    ap.add_argument("--threads", type=int, default=8)
    main(ap.parse_args())
