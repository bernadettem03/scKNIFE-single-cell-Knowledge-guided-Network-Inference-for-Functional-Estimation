#!/usr/bin/env python3
"""Render a clean horizontal bar chart of the top 10 pooled minor-cell PDGF connections for Figure 5 panel p.

Reads 05_figures/Figure_5/cell_communication/data/known_new/PDGF_minor_top10_connections.csv directly.
Run in the scknife_may environment. Writes panels/fig5_p_pdgf_top10.pdf.
"""
from pathlib import Path
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager

HERE = Path(__file__).resolve().parents[1]
CLEAN = HERE.parents[1]
DATA = CLEAN / "05_figures" / "Figure_5/cell_communication" / "data" / "known_new" / "PDGF_minor_top10_connections.csv"
OUT = HERE / "outputs" / "panels_merged" / "fig5_p_pdgf_top10.pdf"

for fp in ("/usr/share/fonts/truetype/crosextra/Carlito-Regular.ttf",
           "/usr/share/fonts/truetype/crosextra/Carlito-Bold.ttf"):
    if Path(fp).exists():
        font_manager.fontManager.addfont(fp)
mpl.rcParams["font.family"] = "Carlito"
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["svg.fonttype"] = "none"

SHORT = {
    "Endothelial RGS5": "Endo RGS5",
    "Endothelial CXCL12": "Endo CXCL12",
    "Endothelial ACKR1": "Endo ACKR1",
    "Endothelial Lymphatic LYVE1": "Endo LYVE1",
    "PVL Immature": "PVL Imm.",
    "PVL Differentiated": "PVL Diff.",
    "CAFs myCAF-like": "myCAF",
}


def main():
    OUT.parent.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(DATA).sort_values("rank", ascending=True).reset_index(drop=True)
    labels = [f"{SHORT.get(r.source, r.source)} → {SHORT.get(r.target, r.target)}" for r in df.itertuples()]
    scores = df["score"].to_numpy()

    # 184 x 192 pt = 2.56 x 2.67 in
    fig = plt.figure(figsize=(2.56, 2.67), dpi=300)
    ax = fig.add_axes([0.46, 0.16, 0.49, 0.72])

    y = range(len(df))
    colors = ["#B83227" if i == 0 else "#D2D7DC" for i in range(len(df))]
    ax.barh(y, scores, height=0.42, color=colors, edgecolor="none")
    ax.invert_yaxis()

    ax.set_yticks(list(y))
    ax.set_yticklabels(labels, fontsize=5.6)
    ax.get_yticklabels()[0].set_fontweight("bold")
    ax.get_yticklabels()[0].set_color("#202020")

    ax.set_xlim(0, 740)
    ax.set_xticks([0, 200, 400, 600])
    ax.tick_params(axis="y", length=0, pad=3)
    ax.tick_params(axis="x", labelsize=5.6, length=2.5, pad=2)
    ax.set_xlabel("Pooled scKNIFE PDGF score", fontsize=6.0, labelpad=3)

    for i, val in enumerate(scores):
        ax.text(
            val + 14, i, f"{val:.1f}",
            va="center", ha="left",
            fontsize=5.2,
            fontweight="bold" if i == 0 else "normal",
            color="#B83227" if i == 0 else "#555555",
        )

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.6)
    ax.spines["bottom"].set_linewidth(0.6)

    fig.text(0.46, 0.945, "Top 10 minor PDGF connections", fontsize=6.4, fontweight="bold", ha="left", va="top")
    fig.text(0.46, 0.900, "PDGFB–PDGFRB 88.9% (q = 0.0046)", fontsize=5.4, color="#555555", ha="left", va="top")

    fig.savefig(OUT, format="pdf")
    plt.close(fig)
    print(OUT)


if __name__ == "__main__":
    main()
