#!/usr/bin/env python3
"""Graphical abstract for the ARG-MRG paper.

    python3 make_graphical_abstract.py --out ../final_report/graphical_abstract --format pdf

Top row, three forest panels: the overall models, the models by antibiotic class, and
mercury against every other metal. Bottom, the element the result points at: Tn21,
drawn to scale from GenBank AF071413, inside the band the analysis calls short range.
Edit the text and the positions below; nothing else depends on this file.
"""
import argparse
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
DATA = HERE.parent.parent / "figures_data"   # the tables shipped in this repository
GLMM_DIR = DATA                           # --glmm-dir: the model tables of a fresh run instead
TN21 = DATA / "tn21_markers_summary.csv"

HG, DK, GY = "#c2410c", "#374151", "#9ca3af"          # closer / farther / not significant
AR, INT, TNP, URF = "#1d4ed8", "#7c3aed", "#9ca3af", "#0f766e"
BASE, MID, SMALL = 10, 9, 8
plt.rcParams.update({
    "font.size": BASE, "axes.titlesize": BASE, "axes.labelsize": BASE, "legend.fontsize": MID,
    "xtick.labelsize": SMALL, "ytick.labelsize": SMALL, "axes.spines.top": False,
    "axes.spines.right": False, "axes.spines.left": False, "xtick.direction": "out",
    "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42,
})
HEADLINE = "Closeness of metal- to antibiotic-resistance genes depends on scale, class and metal"
SUBLINE = ("819k ARG\u2013MRG pairs \u00b7 36.7k bacterial genomes \u00b7 311 species \u00b7 "
           "rank of the MRG among the genes of its own contig")
RESP = ["median_all", "rank10_all", "rank05_all", "rank02_all"]
COL = {"MRG closer": HG, "MRG farther": DK, "not significant": GY}

# Tn21, GenBank AF071413: every CDS, with the start and end the record gives.
TN21_CDS = [("tnpA", 34, 3000, TNP), ("tnpR", 3003, 3563, TNP), ("tnpM", 3689, 4039, TNP),
            ("intI1", 4242, 5255, INT), ("aadA1", 5416, 6195, AR),
            ("qacE\u03941", 6359, 6706, AR), ("sul1", 6700, 7539, AR),
            ("IS1326", 8343, 10638, TNP), ("tni", 12356, 14934, TNP),
            ("urf2", 14973, 15680, URF), ("merE", 15677, 15913, HG), ("merD", 15910, 16272, HG),
            ("merA", 16290, 17984, HG), ("merC", 18036, 18458, HG), ("merP", 18494, 18769, HG),
            ("merT", 18783, 19133, HG), ("merR", 19205, 19639, HG)]
ARG_END = 6195          # end of aadA1: the origin of the bottom panel's scale, in bp

def rows(df, labels):
    """(label, OR, low, high, colour) in the order the panel draws them, bottom first."""
    out = []
    for lab, r in labels:
        out.append((lab, r.OR_vs_H0, r.OR_low, r.OR_high, COL.get(getattr(r, "Direction", ""), GY)))
    return out

def forest(ax, rs, xlim, xticks, dy=0.0):
    for i, (lab, orr, lo, hi, col) in enumerate(rs):
        ax.hlines(i + dy, lo, hi, color=col, lw=1.8)
        ax.plot(orr, i + dy, "o", color=col, ms=5.6)
    ax.axvline(1, color=GY, lw=0.9, ls="--", zorder=0)
    ax.set_xscale("log"); ax.set_xlim(*xlim); ax.set_ylim(-0.75, len(rs) - 0.25)
    ax.set_xticks(xticks); ax.set_xticklabels([f"{v:g}" for v in xticks])
    ax.set_yticks(range(len(rs))); ax.set_yticklabels([lab for lab, *_ in rs])
    ax.tick_params(axis="y", length=0); ax.tick_params(axis="x", length=3)
    ax.minorticks_off()

def gene(ax, x0, x1, col, y=0.0, h=0.44):
    ax.add_patch(Rectangle((x0, y - h/2), x1 - x0, h, facecolor=col, edgecolor="white", lw=0.5, zorder=3))

def draw(out, ext):
    P1 = pd.read_csv(GLMM_DIR / "P1_global.csv")
    PC = pd.read_csv(GLMM_DIR / "P2_ARG_class.csv")
    HJ = pd.read_csv(GLMM_DIR / "P2_mercury_vs_other.csv")
    kb = pd.read_csv(DATA / "S1_rank_threshold_kb.csv").set_index("threshold")["median"]["2 %"]
    tn = pd.read_csv(TN21).set_index("marker") if TN21.exists() else None

    g = P1[P1.Model == "M3"].set_index("Response").loc[RESP]
    sig = lambda r: ("MRG closer" if r.OR_vs_H0 > 1 else "MRG farther") if r.p_Wald <= 0.01 else "not significant"
    rb = [(lab, r.OR_vs_H0, r.OR_low, r.OR_high, COL[sig(r)])
          for lab, r in list(zip(["median", "10 %", "5 %", "2 %"], [g.loc[x] for x in RESP]))[::-1]]
    odds = lambda p: p / (1 - p)
    rb_pool = [odds(g.loc[x].Observed_pooled) / odds(g.loc[x].Expected_pooled) for x in RESP][::-1]

    m = PC[(PC.Response == "median_all") & (PC.Main_model.astype(str) == "True")]
    n_flag = int((m.Direction == "fit flagged").sum())
    k = m[m.Direction != "fit flagged"].sort_values("OR_vs_H0")
    rc = [(r.ARG_Class.replace(" antibiotic", ""), r.OR_vs_H0, r.OR_low, r.OR_high, COL[r.Direction])
          for r in k.itertuples()]
    h = HJ[HJ.Response == "rank02_all"].set_index("Term")
    rd = [("all other\nmetal genes", h.loc["other MRGs"].OR_vs_H0, h.loc["other MRGs"].OR_low,
           h.loc["other MRGs"].OR_high, DK),
          ("mercury\ngenes", h.loc["mercury MRGs"].OR_vs_H0, h.loc["mercury MRGs"].OR_low,
           h.loc["mercury MRGs"].OR_high, HG)]

    FW = 6.72
    fig = plt.figure(figsize=(FW, 5.75))
    gtop = fig.add_gridspec(1, 5, left=0.090, right=0.983, top=0.760, bottom=0.470,
                            width_ratios=[1.36, 1.30, 1.46, 1.22, 1.10], wspace=0.0)
    gbot = fig.add_gridspec(1, 1, left=0.02, right=0.99, top=0.400, bottom=0.150)
    b = fig.add_subplot(gtop[0]); c = fig.add_subplot(gtop[2]); d = fig.add_subplot(gtop[4])
    a = fig.add_subplot(gbot[0])

    forest(b, rb, (0.06, 4), [0.1, 1], dy=0.17)
    for i, p in enumerate(rb_pool):
        b.plot(p, i - 0.17, "D", mfc="white", mec=DK, mew=1.1, ms=4.6)
    b.set_ylabel("rank threshold", fontsize=8, labelpad=2)
    forest(c, rc, (0.35, 12), [1, 10])
    forest(d, rd, (0.008, 60), [0.01, 1, 10])
    for lab, orr, lo, hi, col in rd:
        d.text(orr, (0 if "other" in lab else 1) + 0.22, f"\u00d7{orr:.1f}" if orr > 1 else f"\u00d7{orr:.3f}",
               ha="center", va="bottom", fontsize=8.5, color=col, fontweight="bold")

    # ---- bottom: Tn21 to scale ----
    a.set_xlim(-8.2, 15.4); a.set_ylim(-2.35, 1.35); a.axis("off")
    a.plot([-7.6, 14.8], [0, 0], color=DK, lw=1.1, zorder=1, solid_capstyle="butt")
    for nm, s, e, col in TN21_CDS:
        gene(a, s / 1000 - ARG_END / 1000, e / 1000 - ARG_END / 1000,
             URF if nm in ("tnpM", "urf2") else col)
    a.text(-4.6, 0.30, "transposase", ha="center", va="bottom", fontsize=SMALL, color=TNP)
    a.text(-0.4, 0.30, "ARG", ha="center", va="bottom", fontsize=MID, color=AR)
    a.text(9.13, 0.30, "$\\it{urf2}$", ha="center", va="bottom", fontsize=SMALL, color=URF)
    a.text(-2.34, 0.30, "$\\it{tnpM}$", ha="center", va="bottom", fontsize=SMALL, color=URF)
    a.text(-1.45, -0.32, "$\\it{intI1}$", ha="center", va="top", fontsize=SMALL, color=INT)
    a.text(0.93, -0.32, "$\\it{sul1}$", ha="center", va="top", fontsize=SMALL, color=AR)
    a.text(11.7, -0.32, "mercury operon", ha="center", va="top", fontsize=SMALL, color=HG)
    a.annotate("", xy=(0, 0.80), xytext=(9.48, 0.80), arrowprops=dict(arrowstyle="<->", color=DK, lw=0.9))
    a.text(4.74, 0.86, "9.5 kb", ha="center", va="bottom", fontsize=SMALL, color=DK)
    a.annotate("", xy=(-2.155, -0.72), xytext=(8.843, -0.72),
               arrowprops=dict(arrowstyle="|-|,widthA=0.25,widthB=0.25", color=INT, lw=0.9))
    a.text(3.34, -0.80, "In2 integron, inserted into $\\it{urf2M}$ and cutting it in two",
           ha="center", va="top", fontsize=SMALL, color=INT)
    a.text(-8.0, -1.26, f"Tn$\\it{{21}}$, GenBank AF071413, drawn to scale: 19.7 kb, inside the "
           f"\u2248 {kb:.0f} kb of the closest 2 %", ha="left", va="top", fontsize=SMALL, color=DK)
    if tn is not None:
        a.text(-8.0, -1.62, f"the cut $\\it{{urf2}}$ within 10 kb of a mercury gene: "
               f"{tn.loc['urf2','close']:.0f} % when an ARG is close by, {tn.loc['urf2','far']:.0f} % when far",
               ha="left", va="top", fontsize=SMALL, color=URF)
        a.text(-8.0, -1.98, f"the same gene found whole: {tn.loc['urf2M','close']:.0f} % and "
               f"{tn.loc['urf2M','far']:.0f} %", ha="left", va="top", fontsize=SMALL, color=GY)

    titles = {}
    for ax, t_ in [(b, "Overall: TSGC and\npooled data go\nopposite ways"),
                   (c, "By antibiotic class,\nmedian threshold:\n5 of 10 closer than chance"),
                   (d, "By metal, closest 2 %:\nonly mercury is enriched")]:
        titles[ax] = fig.text(ax.get_position().x0, 0.858, t_, ha="left", va="top",
                              fontsize=8.5, color=DK, linespacing=1.35)
    fig.text(0.02, 0.962, HEADLINE, ha="left", va="center", fontsize=10.5, color="#111827")
    fig.text(0.02, 0.912, SUBLINE, ha="left", va="center", fontsize=8, color=GY)
    for yy, txt in [(0.086, "odds that the MRG lands in the band, against a gene drawn at random from the same contig  \u00b7  log scale"),
                    (0.046, "filled dot = TSGC, a typical species, genome and ARG copy (model, 95 % CI)  \u00b7  open diamond = pooled counts, all couples"),
                    (0.006, f"orange = closer than chance \u00b7 dark = farther \u00b7 grey = not significant (BH \u2264 0.01) \u00b7 {n_flag} unstable class fits left out")]:
        fig.text(0.5, yy, txt, ha="center", va="bottom", fontsize=8, color=GY)

    # A rule goes in the corridor between two panels, and the corridor is bounded by the ink,
    # not by the axes: tick labels, the y labels of the class panel and the panel titles all
    # stick out. Measure what each panel actually covers, then put the rule halfway between.
    fig.canvas.draw(); rend = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    def span(ax):
        bb = ax.get_tightbbox(rend)
        x0, x1 = inv.transform((bb.x0, 0))[0], inv.transform((bb.x1, 0))[0]
        tb = titles[ax].get_window_extent(rend)
        return min(x0, inv.transform((tb.x0, 0))[0]), max(x1, inv.transform((tb.x1, 0))[0])
    for u, v in ((b, c), (c, d)):
        right, left = span(u)[1], span(v)[0]
        print("corridor:", round((left - right) * FW, 3), "in")
        fig.add_artist(Line2D([(right + left) / 2] * 2, [0.460, 0.866], transform=fig.transFigure,
                              color="#aab2bd", lw=1.0))
    Path(out).mkdir(parents=True, exist_ok=True)
    fig.savefig(Path(out) / f"graphical_abstract.{ext}")
    return fig

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(HERE / "figures"))
    ap.add_argument("--glmm-dir", default=str(GLMM_DIR))
    ap.add_argument("--format", default="png", choices=["png", "pdf", "svg"])
    ar = ap.parse_args()
    GLMM_DIR = Path(ar.glmm_dir)
    draw(ar.out, ar.format); print("written graphical_abstract." + ar.format)
