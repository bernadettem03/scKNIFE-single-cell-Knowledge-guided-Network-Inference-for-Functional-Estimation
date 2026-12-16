#!/usr/bin/env python3
"""Figure 4 panel i: P4 node-level changes in matched epithelial cells, biopsy to surgery.

Every number is read from Figure_4/epithelial_programmes/data/derived/:
  Figure_5_P1_P4_all_cell_sensitivity.csv      PG1 program changes (matched and all-cell estimators)
  Figure_5_NG1_NG8_selected_node_changes.csv   node changes (TAP1, CD74, IFI27, APOL6)
Changes are surgery minus biopsy in global z-score units. NG1 is the analysis identifier of PG1.

Writes outputs/panels_merged/fig4_i_p4_schematic.pdf (+ .png). Run in the scknife_may environment.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
DERIVED = HERE / "epithelial_programmes" / "data" / "derived"
OUT = HERE / "outputs" / "panels_merged"
FONT = "/usr/share/fonts/truetype/crosextra/Carlito-Regular.ttf"
font_manager.fontManager.addfont(FONT)
font_manager.fontManager.addfont(FONT.replace("Regular", "Bold"))
plt.rcParams.update({"font.family": "Carlito", "pdf.fonttype": 42})

BLUE, EDGE, TEXT = "#365a7a", "#c9d0d4", "#23313c"
W_PT, H_PT = 262, 250


def signed(value, digits=3):
    return f"{value:+.{digits}f}".replace("-", "−")


def box(ax, x, y, w, h, label, edge=EDGE, fill="#f7f9fa", size=5.3, weight="normal"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.005,rounding_size=0.012",
                                linewidth=.9, edgecolor=edge, facecolor=fill))
    ax.text(x + w / 2, y + h / 2, label, ha="center", va="center", fontsize=size, weight=weight,
            color=edge if weight == "bold" else TEXT, linespacing=1.15)


def arrow(ax, start, end, color):
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>", mutation_scale=6, linewidth=.8, color=color))


def load():
    sens = pd.read_csv(DERIVED / "Figure_5_P1_P4_all_cell_sensitivity.csv")
    sens = sens[sens.patient.eq("P4")].set_index(["feature", "estimator"])
    nodes = pd.read_csv(DERIVED / "Figure_5_NG1_NG8_selected_node_changes.csv")
    nodes = nodes[nodes.patient.eq("P4")].set_index("node_name")
    program = {pg: (sens.loc[(ng, "depth_matched"), "surgery_minus_biopsy_mean_z"],
                    sens.loc[(ng, "all_cells"), "surgery_minus_biopsy_mean_z"]) for pg, ng in (("PG1", "NG1"),)}
    node = {n: (nodes.loc[n, "matched_mean_change"], nodes.loc[n, "all_cell_mean_change"])
            for n in ("TAP1", "CD74", "IFI27", "APOL6")}
    cells = int(sens.loc[("NG1", "depth_matched"), "biopsy_cells"])
    return program, node, cells


def label(name, pair):
    return f"{name}\nΔ {signed(pair[0])}\nall cells {signed(pair[1])}"


def main():
    program, node, cells = load()
    fig, ax = plt.subplots(figsize=(W_PT / 72, H_PT / 72))
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    fig.subplots_adjust(0, 0, 1, 1)

    box(ax, .055, .905, .19, .05, "Biopsy")
    box(ax, .325, .895, .37, .07, "7 recorded cycles: paclitaxel /\ncarboplatin NACT", size=5.0)
    box(ax, .78, .905, .17, .05, "Surgery")
    arrow(ax, (.25, .93), (.32, .93), "#657783"); arrow(ax, (.70, .93), (.775, .93), "#657783")

    ax.add_patch(Rectangle((.055, .285), .89, .575, facecolor="white", edgecolor=BLUE, linewidth=1))
    box(ax, .06, .765, .88, .09,
        f"PG1: interferon / antigen presentation\nΔ {signed(program['PG1'][0], 2)} matched · {signed(program['PG1'][1], 2)} all cells",
        edge=BLUE, fill="#edf4f9", size=5.0, weight="bold")

    for x, y, name in ((.12, .61, "TAP1"), (.12, .445, "CD74"), (.12, .30, "IFI27"), (.45, .30, "APOL6")):
        box(ax, x, y, .24, .115, label(name, node[name]), edge=BLUE, fill="#edf4f9", size=4.8)
    box(ax, .55, .625, .30, .085, "MHC-I peptide\ntransport", size=5.0)
    box(ax, .55, .46, .30, .085, "MHC-II\nmachinery", size=5.0)
    arrow(ax, (.37, .667), (.54, .667), BLUE); arrow(ax, (.37, .502), (.54, .502), BLUE)

    box(ax, .055, .14, .89, .105,
        "Matched epithelial cells, biopsy versus surgery.\n"
        "PG1 and its nodes decrease under both the matched-cell and all-cell estimators.", size=4.9)
    ax.text(.06, .068, f"Node scores: inferred activity, surgery minus biopsy (global z); {cells} matched cells per specimen",
            fontsize=4.5, color="#647481", va="center")
    ax.text(.06, .035, "Solid arrow: known biology", fontsize=4.5, color="#647481", va="center")

    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / "fig4_i_p4_schematic.pdf")
    fig.savefig(OUT / "fig4_i_p4_schematic.png", dpi=300)
    print(OUT / "fig4_i_p4_schematic.pdf")


if __name__ == "__main__":
    main()
