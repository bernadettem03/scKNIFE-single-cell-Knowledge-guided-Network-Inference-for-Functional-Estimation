#!/usr/bin/env python3
"""Render a slim vector version of the 12 Human-GEM lipid pathways x 6 compartments heatmap for merged Figure 5.

Reads 05_figures/Figure_5/data/lipid_change_12_summary.csv directly so every value, patient count,
nominal Wilcoxon asterisk and cell outline matches Fig_06 panel t exactly, with compact tile width
and crisp Carlito typography.
Run in the scknife_may environment. Writes panels/fig5_h_lipid_heatmap.pdf.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib import font_manager

HERE = Path(__file__).resolve().parents[1]
CLEAN = HERE.parents[1]
DATA = CLEAN / "05_figures" / "Figure_5" / "data" / "lipid_change_12_summary.csv"
OUT = HERE / "outputs" / "panels_merged" / "fig5_h_lipid_heatmap.pdf"

for fp in ("/usr/share/fonts/truetype/crosextra/Carlito-Regular.ttf",
           "/usr/share/fonts/truetype/crosextra/Carlito-Bold.ttf"):
    if Path(fp).exists():
        font_manager.fontManager.addfont(fp)
mpl.rcParams["font.family"] = "Carlito"
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["svg.fonttype"] = "none"


def main():
    OUT.parent.mkdir(parents=True, exist_ok=True)
    frame = pd.read_csv(DATA)
    pathways = [
        "Fatty_acid_activation_cytosolic",
        "Fatty_acid_activation_endoplasmic_reticular",
        "Fatty_acid_metabolism",
        "Fatty_acid_biosynthesis",
        "Fatty_acid_elongation_even_chain",
        "Fatty_acid_oxidation",
        "Carnitine_shuttle_peroxisomal",
        "Glycerolipid_metabolism",
        "Glycerophospholipid_metabolism",
        "Sphingolipid_metabolism",
        "Ether_lipid_metabolism",
        "Cholesterol_metabolism",
    ]
    names = [
        "Fatty acid activation · cytosolic",
        "Fatty acid activation · ER",
        "Fatty acid metabolism",
        "Fatty acid biosynthesis",
        "Fatty acid elongation",
        "Fatty acid oxidation",
        "Peroxisomal carnitine shuttle",
        "Glycerolipid metabolism",
        "Glycerophospholipid metabolism",
        "Sphingolipid metabolism",
        "Ether lipid metabolism",
        "Cholesterol metabolism",
    ]
    celltypes = ["CAF", "Endo.", "Epi.", "Myeloid", "PVL", "T cells"]
    src_cts = ["CAF", "Endothelial", "Epithelial", "Myeloid", "PVL", "T cells"]
    lookup = frame.set_index(["pathway", "celltype"])
    assert lookup.index.is_unique and len(lookup) == 72

    values = np.array([[lookup.loc[(p, ct), "median_paired_log2_ratio"] for ct in src_cts] for p in pathways])
    counts = np.array([[lookup.loc[(p, ct), "patients_in_median_direction"] for ct in src_cts] for p in pathways])
    limit = max(0.1, np.ceil(np.max(np.abs(values)) * 20) / 20)

    # 284 x 126 pt = 3.94 x 1.75 in (proportionate to d-g on Row 2)
    fig = plt.figure(figsize=(3.94, 1.75), dpi=300)
    ax = fig.add_axes([0.375, 0.17, 0.475, 0.77])
    im = ax.imshow(values, cmap="RdBu_r", vmin=-limit, vmax=limit, aspect="auto")

    ax.set_yticks(range(12), names)
    ax.set_xticks(range(6), celltypes)
    ax.tick_params(length=0, labelsize=5.1, pad=2)
    for idx in (0, 1, 5, 6):
        ax.get_yticklabels()[idx].set_fontweight("bold")

    for i in range(12):
        for j in range(6):
            cnt = int(counts[i, j])
            direction = "↑" if values[i, j] > 0 else "↓"
            p_nom = float(lookup.loc[(pathways[i], src_cts[j]), "paired_wilcoxon_two_sided_nominal_p"])
            star = "*" if p_nom < 0.05 else ""
            ax.text(
                j, i, f"{cnt}{direction}{star}",
                ha="center", va="center",
                fontsize=5.0,
                fontweight="bold" if cnt >= 6 else "normal",
                alpha=1.0 if cnt >= 6 else 0.72,
                color="white" if abs(values[i, j]) > 0.6 * limit else "#202020",
            )

    ax.set_xticks(np.arange(-0.5, 6, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, 12, 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.5)
    ax.tick_params(which="minor", bottom=False, left=False)
    for boundary in (1.5, 6.5):
        ax.axhline(boundary, color="#555555", linewidth=0.6, zorder=5)
    for r, c in ((0, 2), (1, 2), (0, 3), (1, 3), (5, 3), (6, 3)):
        ax.add_patch(Rectangle((c - 0.46, r - 0.46), 0.92, 0.92,
                               fill=False, edgecolor="#252525", linewidth=0.85, zorder=6))
    for sp in ax.spines.values():
        sp.set_visible(False)

    cb_ax = fig.add_axes([0.872, 0.22, 0.022, 0.66])
    cb = fig.colorbar(im, cax=cb_ax)
    cb.set_label("Median paired log₂(Surg./Bx)", fontsize=5.0, labelpad=2)
    cb.ax.tick_params(labelsize=4.8, length=2, pad=1.5)

    # Bottom legend strip
    fig.patches.append(Rectangle((0.375, 0.032), 0.025, 0.036, transform=fig.transFigure, facecolor="#B2182B", edgecolor="none"))
    fig.text(0.406, 0.036, "↑ higher at surgery  ·", fontsize=4.9, color="#333333", va="bottom")
    fig.patches.append(Rectangle((0.568, 0.032), 0.025, 0.036, transform=fig.transFigure, facecolor="#2166AC", edgecolor="none"))
    fig.text(0.599, 0.036, "↓ lower  ·  * nominal paired P<0.05", fontsize=4.9, color="#333333", va="bottom")

    fig.savefig(OUT, format="pdf")
    plt.close(fig)
    print(OUT)


if __name__ == "__main__":
    main()
