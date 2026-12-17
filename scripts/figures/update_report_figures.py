#!/usr/bin/env python3
"""Put new PNG figures into the HTML report (the images are embedded as base64).

Usage:
    python3 update_report_figures.py report_rank_ARG_MRG_paper.html figures/ [-o new_report.html]

Each <figure> is matched to its PNG through the caption that follows it ("Figure N."),
so the order of figures in the HTML does not matter. Text edits are made directly in the
HTML (any text editor); this script only replaces the images.
"""
import argparse, base64, re
from pathlib import Path
NAMES = {"1": "fig1_global_models.png", "2": "fig2_classes_heatmap.png", "3": "fig3_mercury_vs_other.png",
         "4": "fig4_top_pairs.png", "5": "fig5_integrons.png", "6": "fig6_cog_enrichment.png",
         "S1": "figS1_permutation.png", "S2": "figS2_thresholds_in_bp.png"}
ap = argparse.ArgumentParser(); ap.add_argument("html"); ap.add_argument("figdir"); ap.add_argument("-o", "--out")
a = ap.parse_args()
html = Path(a.html).read_text(encoding="utf-8")
pat = re.compile(r'(<figure><img src="data:image/png;base64,)([A-Za-z0-9+/=]+)("[^>]*>\s*</figure>\s*<p class="cap"><b>Figure (S?\d+)\.</b>)')
def sub(m):
    n = m.group(4); f = Path(a.figdir) / NAMES.get(n, "")
    if n not in NAMES or not f.exists():
        print(f"Figure {n}: kept (no {f.name if n in NAMES else 'file'})"); return m.group(0)
    print(f"Figure {n}: replaced by {f}")
    return m.group(1) + base64.b64encode(f.read_bytes()).decode() + m.group(3)
new, k = pat.subn(sub, html)
out = Path(a.out or a.html); out.write_text(new, encoding="utf-8"); print(k, "figures found;", "written", out)
