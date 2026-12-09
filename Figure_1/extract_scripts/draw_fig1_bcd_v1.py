#!/usr/bin/env python3
"""Figure 1 b-d: the version 1 (benchmark) knowledge graph, drawn from data/ (extract_fig1_graph_v1.py).

b  layout of all 22,951 nodes coloured by node type (fixed-seed edge sample drawn underneath)
c  node and edge counts
d  node composition by type
Writes outputs/panels/Figure_1_b_d.pdf/.png (the band placed on the page, 595.3 x 175 pt) and
outputs/panels/Figure_1_{b,c,d}.pdf. Run in the bgnmf environment.
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection

HERE = Path(__file__).resolve().parents[1]
DATA, OUT = HERE / "data", HERE / "outputs" / "panels"
BAND_W, BAND_H = 595.276, 175.0           # pt; the band spans y 334-509 pt on the A4 page
INK, INK2 = "#1a212c", "#334154"
KINDS = [  # kind, label, colour (validated 8-slot categorical palette), marker size, draw order
    ("gene", "Genes", "#257de0", 0.25, 0),
    ("GO_term", "GO terms", "#f47230", 0.45, 1),
    ("cellchat_entity", "CellChat entities", "#00b894", 0.8, 2),
    ("reaction", "Reactions", "#f2a600", 0.8, 3),
    ("task", "Metabolic tasks", "#ee7fac", 1.6, 4),
    ("cell_type", "Cell types", "#008a17", 2.2, 5),
    ("cell_state", "Cell states", "#6a4ce2", 2.2, 6),
    ("geneset", "Hallmark gene sets", "#ec4647", 2.6, 7),
]
NODE_C, EDGE_C = "#5a7fb5", "#d7705d"
plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 6, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5,
                     "ytick.major.size": 2.5, "pdf.fonttype": 42, "axes.edgecolor": INK, "text.color": INK,
                     "xtick.color": INK, "ytick.color": INK})


def load():
    manifest = json.loads((DATA / "input_manifest.json").read_text())
    summary = pd.read_csv(DATA / "fig1_v1_graph_summary.csv").set_index("kind")["count"]
    assert summary["total_nodes"] == manifest["graph"]["nodes"] and summary["total_edges"] == manifest["graph"]["edges"]
    for k, *_ in KINDS:
        assert summary[k] == manifest["graph"]["node_kinds"][k], k
    return summary, pd.read_csv(DATA / "fig1_v1_layout.csv.gz"), pd.read_csv(DATA / "fig1_v1_edges_sample.csv.gz")


def frac(fig, x0, y0, x1, y1):
    """Axes rectangle from band coordinates in pt (y from the top of the band)."""
    return fig.add_axes([x0 / BAND_W, 1 - y1 / BAND_H, (x1 - x0) / BAND_W, (y1 - y0) / BAND_H])


def draw_b(ax, lax, layout, edges):
    xy = layout[["x", "y"]].to_numpy()
    lo, hi = np.percentile(xy, 0.5, axis=0), np.percentile(xy, 99.5, axis=0)
    segs = np.stack([xy[edges.i.to_numpy()], xy[edges.j.to_numpy()]], axis=1)
    ax.add_collection(LineCollection(segs, colors="#9aa3ad", linewidths=0.08, alpha=0.18, rasterized=True, zorder=0))
    for kind, label, colour, size, order in KINDS:
        sub = layout[layout.kind.eq(kind)]
        ax.scatter(sub.x, sub.y, s=size, c=colour, linewidths=0, alpha=0.75 if kind == "gene" else 0.9,
                   rasterized=True, zorder=1 + order)
    pad = (hi - lo) * 0.04
    ax.set_xlim(lo[0] - pad[0], hi[0] + pad[0]); ax.set_ylim(lo[1] - pad[1], hi[1] + pad[1])
    ax.set_aspect("equal", adjustable="box"); ax.axis("off")
    lax.axis("off")
    for i, (kind, label, colour, *_r) in enumerate(KINDS):
        y = 1 - (i + 0.5) / len(KINDS)
        lax.scatter([0.06], [y], s=14, marker="s", c=colour, linewidths=0, transform=lax.transAxes, clip_on=False)
        lax.text(0.2, y, label, va="center", ha="left", fontsize=5.9, color=INK2, transform=lax.transAxes)


def draw_c(ax, summary):
    vals = [summary["total_nodes"], summary["total_edges"]]
    ax.bar([0, 1], vals, width=0.62, color=[NODE_C, EDGE_C], edgecolor="white", linewidth=0.4)
    for x, v in zip([0, 1], vals):
        ax.text(x, v + 4000, f"{v:,}", ha="center", va="bottom", fontsize=5.9)
    ax.set_xticks([0, 1], ["Nodes", "Edges"], fontsize=5.9)
    ax.set_ylim(0, 240000); ax.set_yticks([0, 50000, 100000, 150000, 200000], ["0", "50k", "100k", "150k", "200k"])
    ax.tick_params(axis="y", labelsize=5.9)
    ax.set_ylabel("Count", fontsize=6.35)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def draw_d(ax, summary):
    labels = [lab for _, lab, *_r in KINDS][::-1]
    vals = [summary[k] for k, *_r in KINDS][::-1]
    cols = [c for _, _, c, *_r in KINDS][::-1]
    y = np.arange(len(vals))
    ax.barh(y, vals, height=0.68, color=cols, edgecolor="white", linewidth=0.4)
    for yi, v in zip(y, vals):
        ax.text(v + 200, yi, f"{v:,}", va="center", ha="left", fontsize=5.76, color=INK2)
    ax.set_yticks(y, labels, fontsize=5.96)
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 16000); ax.set_xticks([0, 5000, 10000, 15000], ["0", "5,000", "10,000", "15,000"])
    ax.tick_params(axis="x", labelsize=5.9)
    ax.set_xlabel("Number of nodes", fontsize=6.35)
    ax.set_ylim(-0.6, len(vals) - 0.4)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    summary, layout, edges = load()
    fig = plt.figure(figsize=(BAND_W / 72, BAND_H / 72))
    draw_b(frac(fig, 14, 14, 162, 164), frac(fig, 164, 30, 222, 146), layout, edges)
    draw_c(frac(fig, 258, 22, 334, 148), summary)
    draw_d(frac(fig, 412, 22, 566, 148), summary)
    for name in ("pdf", "png"):
        fig.savefig(OUT / f"Figure_1_b_d.{name}", dpi=600, facecolor="white")
    plt.close(fig)
    for letter, size, fn in (("b", (210, 150), None), ("c", (100, 140), draw_c), ("d", (180, 140), draw_d)):
        f = plt.figure(figsize=(size[0] / 72, size[1] / 72))
        if letter == "b":
            draw_b(f.add_axes([0.0, 0.0, 0.72, 1.0]), f.add_axes([0.74, 0.12, 0.26, 0.76]), layout, edges)
        else:
            fn(f.add_axes([0.32 if letter == "d" else 0.3, 0.2, 0.62 if letter == "d" else 0.65, 0.72]), summary)
        f.savefig(OUT / f"Figure_1_{letter}.pdf", dpi=600, facecolor="white")
        plt.close(f)
    print(OUT / "Figure_1_b_d.pdf")


if __name__ == "__main__":
    main()
