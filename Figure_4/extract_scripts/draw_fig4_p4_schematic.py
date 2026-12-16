#!/usr/bin/env python3
"""Figure 4 panel i: P4 node-level changes in matched epithelial cells, biopsy to surgery.

Every number is read from Figure_4/epithelial_programmes/data/derived/:
  Figure_5_P1_P4_all_cell_sensitivity.csv      PG1 and PG8 program changes (matched and all-cell estimators)
  Figure_5_NG1_NG8_selected_node_changes.csv   node changes (TAP1, CD74, IFI27, APOL6, COL6A1, COL6A2, NFKB2)
Changes are surgery minus biopsy in global z-score units. NG1/NG8 are the analysis identifiers of PG1/PG8.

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

BLUE, BROWN, EDGE, TEXT = "#365a7a", "#976018", "#c9d0d4", "#23313c"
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
                    sens.loc[(ng, "all_cells"), "surgery_minus_biopsy_mean_z"]) for pg, ng in (("PG1", "NG1"), ("PG8", "NG8"))}
    node = {n: (nodes.loc[n, "matched_mean_change"], nodes.loc[n, "all_cell_mean_change"])
            for n in ("TAP1", "CD74", "IFI27", "APOL6", "COL6A1", "COL6A2", "NFKB2")}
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

    ax.add_patch(Rectangle((.055, .285), .425, .575, facecolor="white", edgecolor=BLUE, linewidth=1))
    ax.add_patch(Rectangle((.52, .285), .425, .575, facecolor="white", edgecolor=BROWN, linewidth=1))
    box(ax, .06, .765, .415, .09,
        f"PG1: interferon / antigen presentation\nΔ {signed(program['PG1'][0], 2)} matched · {signed(program['PG1'][1], 2)} all cells",
        edge=BLUE, fill="#edf4f9", size=4.6, weight="bold")
    box(ax, .525, .765, .415, .09,
        f"PG8: matrix-associated features\nΔ {signed(program['PG8'][0], 2)} matched · {signed(program['PG8'][1], 2)} all cells",
        edge=BROWN, fill="#faf4e8", size=4.6, weight="bold")

    for x, y, name in ((.075, .61, "TAP1"), (.075, .445, "CD74"), (.075, .30, "IFI27"), (.275, .30, "APOL6")):
        box(ax, x, y, .16, .115 if name in ("TAP1", "CD74") else .115, label(name, node[name]), edge=BLUE, fill="#edf4f9", size=4.5)
    box(ax, .265, .625, .195, .085, "MHC-I peptide\ntransport", size=4.6)
    box(ax, .265, .46, .195, .085, "MHC-II\nmachinery", size=4.6)
    arrow(ax, (.24, .667), (.26, .667), BLUE); arrow(ax, (.24, .502), (.26, .502), BLUE)

    box(ax, .545, .645, .17, .09, label("COL6A1", node["COL6A1"]), edge=BROWN, fill="#faf4e8", size=4.4)
    box(ax, .74, .645, .17, .09, label("COL6A2", node["COL6A2"]), edge=BROWN, fill="#faf4e8", size=4.4)
    box(ax, .60, .515, .27, .06, "Collagen VI chains", size=4.6)
    arrow(ax, (.63, .64), (.67, .58), BROWN); arrow(ax, (.825, .64), (.79, .58), BROWN)
    box(ax, .60, .335, .27, .115, label("NFKB2", node["NFKB2"]), edge=BROWN, fill="#faf4e8", size=4.5)

    box(ax, .055, .14, .89, .105,
        "Matched epithelial cells, biopsy versus surgery.\n"
        "PG1 and its nodes decrease in both estimators; PG8 and NFKB2 change direction between\n"
        "estimators; COL6A1/2 remain positive with smaller all-cell changes.", size=4.7)
    ax.text(.06, .068, f"Node scores: inferred activity, surgery minus biopsy (global z); {cells} matched cells per specimen",
            fontsize=4.5, color="#647481", va="center")
    ax.text(.06, .035, "Solid arrow: known biology", fontsize=4.5, color="#647481", va="center")

    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / "fig4_i_p4_schematic.pdf")
    fig.savefig(OUT / "fig4_i_p4_schematic.png", dpi=300)
    print(OUT / "fig4_i_p4_schematic.pdf")


if __name__ == "__main__":
    main()
