#!/usr/bin/env python3
"""Graphical abstract for the ARG-MRG paper.

    python3 make_graphical_abstract.py --out ../final_report/graphical_abstract --format pdf

Left: one contig, schematic, with the band that the closest 2 % of its genes covers and the
elements the analysis finds enriched there. Right: the odds that an MRG lands in that band,
mercury against all other MRGs. Edit the text and the positions below; nothing else depends
on this file.
"""
import argparse
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
GLMM_DIR = Path("/mnt/projects_tn03/these_emilie/snakemake/all_refseq/output/blast_distance_analysis/"
                "glmm_rank_paper_species_ncbi_gtdb_single_substrate_20261214")
HG, DK, GY, AR, INT, TNP = "#c2410c", "#374151", "#9ca3af", "#1d4ed8", "#7c3aed", "#0f766e"
BASE, MID, SMALL = 10, 9, 8
plt.rcParams.update({
    "font.size": BASE, "axes.titlesize": BASE, "axes.labelsize": BASE, "legend.fontsize": MID,
    "xtick.labelsize": SMALL, "ytick.labelsize": SMALL, "axes.spines.top": False,
    "axes.spines.right": False, "axes.spines.left": False, "xtick.direction": "out",
    "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42,
})
HEADLINE = "Metal-resistance genes flank antibiotic-resistance genes only when they are mercury genes"
SUBLINE = "819 477 ARG–MRG pairs · 36 693 bacterial genomes · 311 species"

def draw(out, ext):
    HJ = pd.read_csv(GLMM_DIR / "P2_mercury_vs_other.csv")
    kb = pd.read_csv(DATA / "S1_rank_threshold_kb.csv").set_index("threshold")["median"]["2 %"]
    fig = plt.figure(figsize=(7.0, 2.9))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.62, 1], wspace=0.26, left=0.015, right=0.975, top=0.70, bottom=0.20)
    a = fig.add_subplot(gs[0]); b = fig.add_subplot(gs[1])
    a.set_xlim(0, 100); a.set_ylim(-1.35, 1.25); a.axis("off")
    a.add_patch(Rectangle((33, -0.62), 34, 1.55, facecolor=HG, alpha=0.10, edgecolor="none", zorder=0))
    a.plot([2, 98], [0, 0], color=DK, lw=1.1, zorder=1, solid_capstyle="butt")
    def gene(x, w, col):
        a.add_patch(Rectangle((x, -0.22), w, 0.44, facecolor=col, edgecolor="white", lw=0.6, zorder=3))
    gene(46.5, 7.0, AR); a.text(50.0, 0.26, "ARG", ha="center", va="bottom", fontsize=MID, color=AR)
    for i in range(4): gene(56.5 + i * 2.6, 2.1, HG)
    a.text(61.4, -0.34, "mercury operon", ha="center", va="top", fontsize=SMALL, color=HG)
    gene(39.5, 5.5, INT); a.text(42.2, -0.34, "integron", ha="center", va="top", fontsize=SMALL, color=INT)
    gene(33.6, 4.2, TNP); a.text(35.7, 0.26, "transposase", ha="center", va="bottom", fontsize=SMALL, color=TNP)
    for x, lab in [(8, "Cu"), (16, "Zn"), (80, "As"), (90, "Fe")]:
        gene(x, 3.2, GY); a.text(x + 1.6, -0.34, lab, ha="center", va="top", fontsize=SMALL, color=GY)
    a.text(13.6, -0.66, "other metal-\nresistance genes", ha="center", va="top", fontsize=SMALL, color=GY, linespacing=1.15)
    a.annotate("", xy=(33, 0.78), xytext=(67, 0.78), arrowprops=dict(arrowstyle="<->", color=HG, lw=0.9))
    a.text(50, 0.86, f"closest 2 % of the contig's genes  ·  ≈ {kb:.0f} kb",
           ha="center", va="bottom", fontsize=SMALL, color=HG)
    for yy, term, col, nm in [(1, "mercury MRGs", HG, "mercury MRGs"), (0, "other MRGs", DK, "all other MRGs")]:
        r = HJ[(HJ.Response == "rank02_all") & (HJ.Term == term)].iloc[0]
        b.hlines(yy, r.OR_low, r.OR_high, color=col, lw=2.0)
        b.plot(r.OR_vs_H0, yy, "o", color=col, ms=7)
        b.text(r.OR_vs_H0, yy + 0.20, f"×{r.OR_vs_H0:.1f}" if r.OR_vs_H0 > 1 else f"×{r.OR_vs_H0:.3g}",
               ha="center", va="bottom", fontsize=9.5, color=col, fontweight="bold")
        b.text(r.OR_vs_H0, yy - 0.24, nm, ha="center", va="top", fontsize=SMALL, color=col)
    b.axvline(1, color=DK, lw=0.9, ls="--", zorder=0)
    b.set_xscale("log"); b.set_xlim(0.006, 60); b.set_ylim(-0.8, 1.8)
    b.set_xticks([0.01, 0.1, 1, 10]); b.set_xticklabels(["0.01", "0.1", "1", "10"])
    b.set_yticks([]); b.tick_params(axis="y", length=0); b.tick_params(axis="x", length=3)
    b.set_xlabel("odds of landing in that band, against a gene\ndrawn at random from the same contig", fontsize=SMALL)
    fig.text(0.015, 0.945, HEADLINE, ha="left", va="center", fontsize=10.5, color="#111827")
    fig.text(0.015, 0.845, SUBLINE, ha="left", va="center", fontsize=SMALL, color=GY)
    fig.savefig(Path(out) / f"graphical_abstract.{ext}")
    plt.close(fig)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(HERE / "figures"))
    ap.add_argument("--glmm-dir", default=str(GLMM_DIR))
    ap.add_argument("--format", default="png", choices=["png", "pdf", "svg"])
    a = ap.parse_args()
    GLMM_DIR = Path(a.glmm_dir); Path(a.out).mkdir(parents=True, exist_ok=True)
    draw(a.out, a.format); print("written graphical_abstract." + a.format)
