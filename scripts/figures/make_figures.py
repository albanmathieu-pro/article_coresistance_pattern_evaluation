#!/usr/bin/env python3
"""Regenerate Figures 1-6 of report_rank_ARG_MRG_paper.html.

Usage:
    python3 make_figures.py                 # all figures into ./figures
    python3 make_figures.py --only 2 6      # some figures
    python3 make_figures.py --out /path/to/folder --glmm-dir /path/to/glmm_rank_paper_...

Needs Python 3.8+, numpy, pandas, matplotlib. Edit the STYLE / COLOURS blocks or a
fig*() function to change a figure; nothing else depends on them.
"""
import argparse, re
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.colors as mcolors
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
GLMM_DIR = Path("/mnt/projects_tn03/these_emilie/snakemake/all_refseq/output/blast_distance_analysis/"
                "glmm_rank_paper_species_ncbi_gtdb_single_substrate_20261214")
DATA = HERE / "data"

# ---- STYLE (what the report figures used) -----------------------------------------
BASE, MID, SMALL = 9, 8, 7            # titles/axis labels, legends/annotations, ticks
plt.rcParams.update({
    "font.size": BASE, "axes.titlesize": BASE, "axes.labelsize": BASE, "legend.fontsize": MID,
    "xtick.labelsize": SMALL, "ytick.labelsize": SMALL, "axes.titlelocation": "left",
    "axes.titleweight": "regular", "axes.spines.top": False, "axes.spines.right": False,
    "xtick.direction": "out", "ytick.direction": "out", "legend.frameon": False,
    "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42,
})
FOC, GREY, DARK, BLUE = "#c2410c", "#9ca3af", "#374151", "#2563eb"   # mercury / other / text / M2
WIDTH = 7.2                           # inches, full page width

PLAIN = False   # --plain: drop the takeaway titles, for a manuscript where the caption carries them
EXT = "png"     # --format pdf: vector files for a journal that asks for them

def save(fig, out, name):
    """One figure, one file, in the chosen format."""
    fig.savefig(out / f"{name}.{EXT}")

def ttl(ax, text, **kw):
    """A panel's takeaway title, dropped in --plain mode. Descriptive headers are set directly."""
    ax.set_title("" if PLAIN else text, **kw)

def panel_letter(ax, letter, dx=-0.18, dy=1.02):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=BASE + 1, fontweight="bold", va="bottom", ha="left")

RESP = ["median_all", "rank10_all", "rank05_all", "rank02_all"]
LABS = ["Below the median", "Closest 10 %", "Closest 5 %", "Closest 2 %"]

def _kb(x):
    """A rank threshold as a physical distance: the median over the 819,477 couples."""
    return f"{x / 1e3:.2f} Mb" if x >= 1000 else f"{x:.0f} kb"
_T = pd.read_csv(DATA / "S1_rank_threshold_kb.csv").set_index("threshold")["median"]
KB = {k: _kb(_T[k]) for k in ("median", "10 %", "5 %", "2 %")}
# the same labels with the physical distance under them, for the figures that carry the thresholds
LABS_KB = [f"{l}\n(\u2248 {KB[k]})" for l, k in zip(LABS, ("median", "10 %", "5 %", "2 %"))]
SHORT_KB = [f"Median\n{KB['median']}", f"10 %\n{KB['10 %']}", f"5 %\n{KB['5 %']}", f"2 %\n{KB['2 %']}"]

# ---- Figure 1: global models M1-M3 --------------------------------------------------
def fig1(out):
    P1 = pd.read_csv(GLMM_DIR / "P1_global.csv")
    fig, ax = plt.subplots(figsize=(WIDTH, 3.0))
    for m, c, o, lab in [("M1", GREY, -0.33, "M1: species"), ("M2", BLUE, -0.11, "M2: + genome"), ("M3", DARK, 0.11, "M3: + ARG copy")]:
        sub = P1[P1.Model == m].set_index("Response").loc[RESP]
        x = np.arange(4) + o
        ax.vlines(x, sub.OR_low, sub.OR_high, color=c, lw=1.5); ax.plot(x, sub.OR_vs_H0, "o", color=c, ms=5.5, label=lab)
    # The same ratio without any model: the odds of the share observed over all couples against the
    # odds expected under H0. Open marker, no interval: the couples are not independent.
    sub = P1[P1.Model == "M1"].set_index("Response").loc[RESP]
    odds = lambda p: p / (1 - p)
    ax.plot(np.arange(4) + 0.33, odds(sub.Observed_pooled) / odds(sub.Expected_pooled), "D",
            mfc="none", mec=DARK, mew=1.2, ms=5.2, label="pooled counts, no model")
    ax.axhline(1, color=DARK, lw=0.8, ls="--")
    ax.set_yscale("log"); ax.set_yticks([0.1, 0.2, 0.5, 1, 2]); ax.set_yticklabels(["0.1", "0.2", "0.5", "1", "2"]); ax.set_ylim(0.08, 3)
    ax.set_xlim(-0.62, 3.62)
    ax.set_xticks(range(4)); ax.set_xticklabels(LABS_KB); ax.set_ylabel("Odds ratio vs. any gene\nof the contig (log)")
    ttl(ax, "In the typical species MRGs grow rarer as the window tightens, while the pooled counts rise")
    ax.legend(loc="lower left", ncol=4)
    fig.tight_layout(); save(fig, out, "fig1_global_models"); plt.close(fig)

# ---- Figure 2: ARG classes and MRG compounds (main models) -------------------------
RENAME = {"Carbonyl cyanide 3-chlorophenylhydrazone (CCCP)": "CCCP", "Cetyltrimethylammonium bromide (CTAB)": "CTAB",
          "Sodium Deoxycholate (SDC)": "Deoxycholate (SDC)", "Hydrogen Peroxide (H2O2)": "H₂O₂", "Hydrochloric acid (HCl)": "HCl"}
def fig2(out):
    # one row per cell drawn in the report: Level, Group, Response, OR (NaN = flagged / not fitted), Direction, OR_fit
    S = pd.read_csv(DATA / "P2_main_models_summary.csv")
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 5.6), gridspec_kw={"wspace": 1.15})
    cmap = plt.get_cmap("RdBu_r"); norm = mcolors.TwoSlopeNorm(vmin=-4, vcenter=0, vmax=4)
    for ax, lv, ttl in [(axes[0], "ARG_Class", "ARG class"), (axes[1], "MRG_Class", "MRG compound")]:
        s = S[S.Level == lv]
        # rows ordered by the fitted 2 % odds ratio (OR_fit, kept even when the fit is flagged and drawn as "–")
        key = s[s.Response == "rank02_all"].set_index("Group").OR_fit.fillna(-1)
        groups = sorted(s.Group.unique(), key=lambda g: -key.get(g, -1))
        for i, g in enumerate(groups):
            for j, r in enumerate(RESP):
                row = s[(s.Group == g) & (s.Response == r)]
                if len(row) == 0 or pd.isna(row.OR.iloc[0]):
                    ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, facecolor="#f3f4f6", edgecolor="white"))
                    ax.text(j, i, "–", ha="center", va="center", fontsize=SMALL, color="#6b7280"); continue
                orv, d = row.OR.iloc[0], row.Direction.iloc[0]
                v = np.log2(orv); sig = d in ("MRG closer", "MRG farther")
                ax.add_patch(plt.Rectangle((j - .5, i - .5), 1, 1, facecolor=cmap(norm(np.clip(v, -4, 4))), edgecolor="white"))
                txt = (f"{orv:.2g}" if orv >= 0.01 else "<0.01") + ("*" if sig else "")
                ax.text(j, i, txt, ha="center", va="center", fontsize=SMALL, fontweight="bold" if sig else "normal",
                        color="white" if abs(v) > 2.5 else "#111827")
        ax.set_xlim(-.5, 3.5); ax.set_ylim(len(groups) - .5, -.5)
        ax.set_xticks(range(4)); ax.set_xticklabels(SHORT_KB); ax.xaxis.tick_top()
        ax.set_yticks(range(len(groups))); ax.set_yticklabels([RENAME.get(g, g) for g in groups])
        for sp in ax.spines.values(): sp.set_visible(False)
        ax.tick_params(length=0); ax.set_title(ttl, pad=18)
    cax = fig.add_axes([0.25, 0.04, 0.5, 0.018])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    cb.set_ticks([-4, -2, 0, 2, 4]); cb.set_ticklabels(["1/16", "1/4", "1", "4", "16"])
    cb.set_label("Odds ratio vs. any gene of the contig (* BH ≤ 0.01; – unstable or not fitted)")
    fig.subplots_adjust(left=0.2, right=0.98, top=0.9, bottom=0.12)
    save(fig, out, "fig2_classes_heatmap"); plt.close(fig)

# ---- Figure 3: mercury vs other MRGs (joint M3 with species random slope) ----------
def fig3(out):
    HJ = pd.read_csv(GLMM_DIR / "P2_mercury_vs_other.csv")
    fig, ax = plt.subplots(figsize=(WIDTH, 3.0))
    for term, c, o in [("mercury MRGs", FOC, -0.12), ("other MRGs", GREY, 0.12)]:
        sub = HJ[HJ.Term == term].set_index("Response").loc[RESP]
        x = np.arange(4) + o
        ax.vlines(x, sub.OR_low, sub.OR_high, color=c, lw=1.6); ax.plot(x, sub.OR_vs_H0, "o", color=c, ms=6, label=term)
    ax.axhline(1, color=DARK, lw=0.8, ls="--")
    t = [0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20]
    ax.set_yscale("log"); ax.set_yticks(t); ax.set_yticklabels([f"{v:g}" for v in t]); ax.set_ylim(0.012, 30)
    ax.set_xticks(range(4)); ax.set_xticklabels(LABS_KB); ax.set_ylabel("Odds ratio vs. any gene\nof the contig (log)")
    ttl(ax, "Mercury MRGs sit close to ARGs at every scale; other MRGs do not")
    ax.legend(loc="lower left", ncol=2)
    fig.tight_layout(); save(fig, out, "fig3_mercury_vs_other"); plt.close(fig)

# ---- Figure 4: top 30 gene pairs at 2 % ---------------------------------------------
def fig4(out, n_top=30):
    P3 = pd.read_csv(GLMM_DIR / "P3_gene_pairs.csv")
    def direction(r):
        if pd.isna(r.p_Wald): return "not fitted"
        if str(r.Hessian_PD) == "False" or str(r.Large_SD) == "True": return "fit flagged"
        if r.p_BH > 0.01: return "not significant"
        return "MRG closer" if r.Logit_vs_H0 > 0 else "MRG farther"
    P3["Direction2"] = P3.apply(direction, axis=1)
    t = P3[(P3.Response == "rank02_all") & (P3.Direction2 == "MRG closer")].copy()
    t["Rank2"] = t.OR_low.rank(ascending=False, method="min")
    t = t.sort_values("Rank2").head(n_top).iloc[::-1]
    cm = {"Mercury (Hg)": FOC, "Copper (Cu)": BLUE, "Arsenic (As)": "#7c3aed", "Silver (Ag)": "#0f766e",
          "Triclosan [class: Phenolic compounds]": "#a16207"}
    fig, ax = plt.subplots(figsize=(WIDTH, 6.2))
    y = np.arange(len(t)); c = [cm.get(m, DARK) for m in t.MRG_Class]
    ax.hlines(y, t.OR_low, t.OR_high, color=c, lw=1.4); ax.scatter(t.OR_vs_H0, y, color=c, s=20, zorder=3)
    ax.set_yticks(y); ax.set_yticklabels([f"{a} – {b}  ({n} sp.)" for a, b, n in zip(t.ARG_gene, t.MRG_gene, t.Species_pair)], fontstyle="italic")
    ax.set_xscale("log"); ax.set_xlabel("Odds ratio vs. any gene of the contig, closest 2 % (log)")
    ttl(ax, "Top ARG–MRG gene pairs at short range: mercury operon partners dominate")
    used = list(dict.fromkeys(t.MRG_Class))
    ax.legend([Line2D([0], [0], marker="o", color=cm.get(u, DARK), ls="none") for u in used], [u.split(" [")[0] for u in used],
              loc="lower right", title="MRG compound")
    ax.margins(y=0.01)
    fig.tight_layout(); save(fig, out, "fig4_top_pairs"); plt.close(fig)

# ---- Figure 5: integron context by rank group ---------------------------------------
def fig5(out):
    T1 = pd.read_csv(DATA / "T1_rank_group.csv", index_col=0)
    fig, (a, b) = plt.subplots(1, 2, figsize=(WIDTH, 2.8))
    g = ["closest 2 %", "closest 2-5 %", "5-50 %", "beyond median"]; lab = ["Closest\n2 %", "2-5 %", "5-50 %", "Beyond\nmedian"]
    cols = [FOC, "#f59e0b", GREY, GREY]
    for ax, col, t_, yl in [(a, "ARG <=5 kb", "ARGs of close couples sit near integrons", "ARG in or ≤ 5 kb\nfrom an integron (%)"),
                             (b, "Integron module", "Close couples often share an integron", "ARG and MRG near the\nsame integron (%)")]:
        v = T1.loc[g, col].values * 100
        ax.bar(range(4), v, color=cols, width=0.65)
        for i, x in enumerate(v): ax.text(i, x + max(v) * 0.02, f"{x:.1f}", ha="center", va="bottom", fontsize=SMALL)
        ax.set_xticks(range(4)); ax.set_xticklabels(lab); ax.set_ylabel(yl); ttl(ax, t_); ax.set_ylim(0, max(v) * 1.18)
        ax.set_xlabel("Rank of the MRG among the genes of the contig")
    panel_letter(a, "a"); panel_letter(b, "b")
    fig.tight_layout(); save(fig, out, "fig5_integrons"); plt.close(fig)

# ---- Figure 6: COG enrichment --------------------------------------------------------
CAT_SHORT = {"U": "Intracellular trafficking and secretion", "D": "Cell cycle control and division",
             "O": "Post-translational modification, chaperones", "J": "Translation, ribosome",
             "Q": "Secondary metabolites", "X": "Mobilome: prophages, transposons"}
FUN_LAB = {"FUN:COG2608": "CopZ-type HMA metal chaperone", "FUN:COG1249": "Lpd-family disulfide oxidoreductase",
           "FUN:COG0789": "MerR-family regulator", "FUN:COG3335": "Transposase", "FUN:COG1662": "IS1-family transposase",
           "FUN:COG3316": "DDE transposase (Rve)", "FUN:COG1961": "Serine recombinase / resolvase",
           "FUN:COG0294": "Dihydropteroate synthase (FolP)", "FUN:COG2367": "Class A beta-lactamase",
           "FUN:COG2076": "EmrE-type multidrug transporter", "FUN:COG2200": "EAL-domain phosphodiesterase",
           "FUN:COG3598": "RecA-family ATPase (RepA)", "FUN:COG3267": "GspA/ExeA-type ATPase",
           "FUN:COG0747": "ABC transporter periplasmic (DdpA)"}     # panel b rows, in this order
COLS6 = [("A", 2, 25), ("A", 5, 25), ("A", 10, 25), ("C", None, 10), ("C", None, 25), ("C", None, 50)]
def fig6(out, alpha=0.01):
    A = pd.read_csv(DATA / "P5_COG_A_close_vs_other_copies.csv"); C = pd.read_csv(DATA / "P5_COG_C_near_vs_far.csv")
    cmap = plt.get_cmap("RdBu_r"); norm = mcolors.TwoSlopeNorm(vmin=-4, vcenter=0, vmax=4)
    def heat(ax, items, labels):
        M = np.full((len(items), 6), np.nan); O = M.copy(); S = np.zeros(M.shape, bool)
        for j, (k, q, w) in enumerate(COLS6):
            x = A[(A.q == q) & (A.window == w)] if k == "A" else C[C.window == w]
            x = x.set_index("item").reindex(items)
            O[:, j] = x.OR_MH.values; M[:, j] = np.log2(np.clip(x.OR_MH.values, 1e-3, 1e3)); S[:, j] = x.p_BH.values <= alpha
        ax.imshow(np.zeros_like(M), cmap=mcolors.ListedColormap(["#f0f0f0"]), aspect="auto")
        ax.imshow(np.where(S, M, np.nan), cmap=cmap, norm=norm, aspect="auto")
        for r in range(M.shape[0]):
            for c in range(6):
                v = O[r, c]
                txt = "n.t." if np.isnan(v) else ("ns" if not S[r, c] else (f"{v:.2g}" if v < 100 else f"{v:.0f}"))
                ax.text(c, r, txt, ha="center", va="center", fontsize=SMALL, color="white" if (S[r, c] and abs(M[r, c]) > 2.6) else "black")
        ax.set_yticks(range(len(items))); ax.set_yticklabels(labels)
        ax.set_xticks(range(6)); ax.set_xticklabels(["2 %", "5 %", "10 %", "±10", "±25", "±50"]); ax.xaxis.set_ticks_position("top")
        ax.axvline(2.5, color="white", lw=3); ax.tick_params(length=0)
        for sp in ax.spines.values(): sp.set_visible(False)
        ax.text(1, -1.6, "Closest q % vs other ARG copies\n(±25 genes)", ha="center", va="bottom", fontsize=MID)
        ax.text(4, -1.6, "Near vs far genes, all ARG copies\n(window, genes)", ha="center", va="bottom", fontsize=MID)
    ca = A[(A.level == "category") & (A.q == 2) & (A.window == 25) & (A.item != "CAT:none")].sort_values("OR_MH", ascending=False)
    cat_items = list(ca.item)
    cat_labels = [f"{i[4:]}  {CAT_SHORT.get(i[4:], n)[:44]}" for i, n in zip(ca.item, ca.name)]
    fun_items = list(FUN_LAB); fun_labels = [f"{FUN_LAB[i]} ({i[4:]})" for i in fun_items]
    fig = plt.figure(figsize=(WIDTH, 9.6))
    gs = GridSpec(2, 1, height_ratios=[len(cat_items), len(fun_items)], hspace=0.22, figure=fig, left=0.41, right=0.985, top=0.93, bottom=0.08)
    ax1 = fig.add_subplot(gs[0]); heat(ax1, cat_items, cat_labels)
    ax2 = fig.add_subplot(gs[1]); heat(ax2, fun_items, fun_labels)
    panel_letter(ax1, "a", dx=-0.72, dy=1.07); panel_letter(ax2, "b", dx=-0.72, dy=1.12)
    cax = fig.add_axes([0.78, 0.035, 0.2, 0.01])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    cb.set_ticks([-4, -2, 0, 2, 4]); cb.set_ticklabels(["1/16", "1/4", "1", "4", "16"])
    cb.set_label("Mantel–Haenszel OR (BH ≤ 0.01)", fontsize=SMALL); cb.ax.tick_params(labelsize=SMALL)
    save(fig, out, "fig6_cog_enrichment"); plt.close(fig)


# ---- Supplementary figure S2: what the rank thresholds are worth in base pairs -------
def figS2(out):
    B = pd.read_csv(DATA / "S1_threshold_kb_by_contig_size.csv")
    Q = pd.read_csv(DATA / "S1_distance_quantiles.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(WIDTH, 3.1), gridspec_kw={"width_ratios": [1, 1.15]})
    stats = [{"med": r.median, "q1": r.q1, "q3": r.q3, "whislo": r.p5, "whishi": r.p95, "fliers": [],
              "label": l} for r, l in zip(B.itertuples(), ["<0.2k", "0.2-1k", "1-3k", "3-5k", ">5k"])]
    bp = a.bxp(stats, showfliers=False, widths=0.6, patch_artist=True, medianprops=dict(color="white", lw=1.2))
    for q in bp["boxes"]: q.set_facecolor(BLUE); q.set_edgecolor(BLUE)
    for w in bp["whiskers"] + bp["caps"]: w.set_color(DARK)
    a.set_yscale("log"); a.set_yticks([0.1, 1, 10, 100]); a.set_yticklabels(["0.1", "1", "10", "100"])
    a.set_xlabel("Genes on the contig"); a.set_ylabel("Distance covered by the\nclosest 2 % of genes (kb)")
    ttl(a, "A rank threshold is not a\nfixed physical distance")
    cols = {"closest 2 %": FOC, "2-5 %": "#f59e0b", "5-50 %": BLUE, "beyond median": GREY}
    for g, c in cols.items(): b.plot(Q[g], Q["q"], color=c, lw=1.5, label=g)
    for v in (1e4, 5e4): b.axvline(v, color=DARK, lw=0.7, ls="--", zorder=0)
    b.set_xscale("log"); b.set_xlim(40, 2e7); b.set_ylim(-0.03, 1.52)
    b.set_xticks([1e2, 1e3, 1e4, 1e5, 1e6, 1e7]); b.set_xticklabels(["100 bp", "1 kb", "10 kb", "100 kb", "1 Mb", "10 Mb"])
    b.set_yticks([0, 0.25, 0.5, 0.75, 1.0]); b.set_xlabel("ARG-MRG distance")
    b.set_ylabel("Share of couples at most\nthis far apart")
    ttl(b, "How far apart the couples of\neach rank group really are")
    b.legend(loc="upper left", ncol=2, title="Rank of the MRG", title_fontsize=SMALL)
    dy = 1.02 if PLAIN else 1.14
    panel_letter(a, "a", dx=-0.27, dy=dy); panel_letter(b, "b", dx=-0.22, dy=dy)
    fig.tight_layout(); save(fig, out, "figS2_thresholds_in_bp"); plt.close(fig)

# ---- Supplementary figure S1: the pipeline run on a gene drawn at random -------------
def figS1(out):
    P = pd.read_csv(DATA / "S2_perm_global.csv")
    order = ["perm_median", "perm_rank10", "perm_rank05", "perm_rank02", "perm_le_5kb", "perm_le_10kb", "perm_le_50kb"]
    nice = {"perm_median": "median", "perm_rank10": "rank 10 %", "perm_rank05": "rank 5 %", "perm_rank02": "rank 2 %",
            "perm_le_5kb": "$\\leq$ 5 kb", "perm_le_10kb": "$\\leq$ 10 kb", "perm_le_50kb": "$\\leq$ 50 kb"}
    cm = {"M1": GREY, "M2": BLUE, "M3": DARK}; offs = {"M1": -0.22, "M2": 0.0, "M3": 0.22}
    fig, ax = plt.subplots(figsize=(WIDTH, 2.8))
    for i, r in enumerate(order):
        for m, o in offs.items():
            s = P[(P.Response == r) & (P.Model == m)]
            if not len(s): continue
            s = s.iloc[0]; ok = bool(s.Hessian_PD)
            ax.vlines(i + o, s.OR_low, s.OR_high, color=cm[m], lw=1.3)
            ax.plot(i + o, s.OR_vs_H0, "o", ms=4.5, color=cm[m] if ok else "white", mec=cm[m], mew=1.1,
                    label=m if i == 0 else None)
    ax.axhline(1, color=DARK, lw=0.8, ls="--", zorder=0)
    ax.set_xticks(range(len(order))); ax.set_xticklabels([nice[r] for r in order])
    ax.set_ylim(0.5, 1.32); ax.set_yticks([0.6, 0.8, 1.0, 1.2]); ax.set_yticklabels(["0.6", "0.8", "1", "1.2"])
    ax.set_ylabel("Odds ratio vs. H$_0$"); ax.set_xlabel("Response, computed on the drawn gene")
    ttl(ax, "A gene drawn at random in place of the MRG leaves no effect to find")
    ax.legend(loc="upper left", ncol=3, columnspacing=0.7, handletextpad=0.25, fontsize=SMALL)
    fig.tight_layout(); save(fig, out, "figS1_permutation"); plt.close(fig)

FIGS = {1: fig1, 2: fig2, 3: fig3, 4: fig4, 5: fig5, 6: fig6, 7: figS1, 8: figS2}
if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(HERE / "figures"))
    ap.add_argument("--glmm-dir", default=str(GLMM_DIR))
    ap.add_argument("--only", nargs="*", type=int, default=list(FIGS))
    ap.add_argument("--plain", action="store_true", help="no takeaway titles, for the manuscript")
    ap.add_argument("--format", default="png", choices=["png", "pdf", "svg"], help="file format of each figure")
    a = ap.parse_args()
    GLMM_DIR = Path(a.glmm_dir); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    PLAIN = a.plain; EXT = a.format
    for k in a.only:
        FIGS[k](out); print("written", FIGS[k].__name__, "as", EXT)
