#!/usr/bin/env python3
"""New panels of the merged Figure 4 (review build).

b  Cell types on the H-derived UMAP (69,391 cells): standard final cell type (SingleR full Wu, pruned major label,
   Cancer and Normal Epithelial merged; Supplemental Table 4B) and the scKNIFE cell type of each H-graph cluster
   (obs bgnmf_ct). Labels and colours from additional_analysis/inhouse_celltype/inhouse_celltype.py (InHouse).
f2 Patient mean PG1 (interferon / antigen presentation) activity vs the TNBCtype IM correlation of each patient's
   epithelium (7 patients; Spearman). PG1 means: Figure_4/epithelial_programmes/data/derived/Figure_5_patient_H_program_means_and_z.csv;
   TNBCtype correlations: Figure_4/data/fig4_plot_data.h5 (panel_g).
g,h P4 and P1, biopsy vs surgery, cell-type-matched epithelial cells (434 and 1,681 per specimen): PG1 and the IFN nodes
   IFI27, CD74, APOL6 (reconstructed activity, log1p, standardised across 36,963 epithelial cells), from
   Figure_4/epithelial_programmes/data/derived/Figure_5_P1_P4_matched_node_activity.csv; the matched and all-cell surgery - biopsy means are
   checked against Figure_5_P1_P4_all_cell_sensitivity.csv.
Writes panels/fig4_b_celltype_umaps.pdf, panels/fig4_f2_pg1_im.pdf, panels/fig4_g_p4.pdf and panels/fig4_h_p1.pdf
(+ .png); P4 and P1 are one row each (Figure 4 g and h).
"""
import importlib.util
import json
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

HERE = Path(__file__).resolve().parents[1]
FIGS = HERE.parent
CLEAN = FIGS.parent
PANELS = HERE / "outputs" / "panels_merged"
PANELS.mkdir(exist_ok=True)
FONT = "/usr/share/fonts/truetype/crosextra/Carlito-Regular.ttf"
font_manager.fontManager.addfont(FONT)
font_manager.fontManager.addfont(FONT.replace("Regular", "Bold"))
plt.rcParams.update({"font.family": "Carlito", "font.size": 6, "pdf.fonttype": 42, "axes.grid": False,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2, "ytick.major.size": 2})
PT = 1 / 72
BX, SURG = "#6A9FD4", "#E06666"      # biopsy / surgery as Figure 5 c-h
TEXT = "#191919"


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(PANELS / f"{name}.{ext}", dpi=300, transparent=(ext == "pdf"), facecolor="white")
    plt.close(fig)


def panel_b():
    spec = importlib.util.spec_from_file_location("inhouse_celltype", CLEAN / "additional_analysis/inhouse_celltype/inhouse_celltype.py")
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    ih = mod.InHouse()
    with h5py.File(FIGS / "Figure_4/data/fig4_cd_final.h5", "r") as f:
        assert np.allclose(np.asarray(f["umap"]), ih.xy, atol=1e-4), "UMAP differs from Figure 4c"
    sk_colors, sk_order = mod.InHouse.lineage_colors(ih.obs.scknife.unique())
    W, H = 370, 160
    fig = plt.figure(figsize=(W * PT, H * PT))
    rng = np.random.default_rng(42)
    ix = rng.permutation(len(ih.obs))
    for k, (col, colors, order, title) in enumerate((
            ("S4B", mod.S4B_COLORS, mod.S4B_ORDER, "Standard analysis (SingleR, Wu reference)"),
            ("scknife", sk_colors, sk_order, "scKNIFE cell type (per H-graph cluster)"))):
        x0 = k * W / 2
        ax = fig.add_axes([(x0 + 4) / W, 22 / H, 108 / W, 120 / H])
        labels = ih.obs[col].astype(str).values
        ax.scatter(ih.xy[ix, 0], ih.xy[ix, 1], c=[colors[v] for v in labels[ix]], s=0.05, lw=0, rasterized=True)
        ax.set_xticks([]); ax.set_yticks([]); [s.set_visible(False) for s in ax.spines.values()]
        ax.set_title(title, fontsize=6.5, color=TEXT, pad=2)
        if k == 0:
            ax.text(0.02, 0.0, "UMAP1", transform=ax.transAxes, fontsize=5, ha="left", va="top", color="#555555")
            ax.text(0.0, 0.02, "UMAP2", transform=ax.transAxes, fontsize=5, rotation=90, ha="right", va="bottom", color="#555555")
        present = [o for o in order if o in set(labels)]
        counts = pd.Series(labels).value_counts()
        handles = [Patch(color=colors[o], label=f"{o} ({counts[o]:,})") for o in present]
        lg = fig.add_axes([(x0 + 114) / W, 22 / H, 70 / W, 120 / H]); lg.axis("off")
        lg.legend(handles=handles, loc="center left", frameon=False, fontsize=4.6, handlelength=0.7, handleheight=0.7,
                  handletextpad=0.3, labelspacing=0.25, borderaxespad=0)
    agree = (ih.obs.scknife_lineage == ih.obs.S4B).mean()
    save(fig, "fig4_b_celltype_umaps")
    return {"cells": int(len(ih.obs)), "same_lineage_fraction": float(agree), "scknife_labels": sk_order}


def panel_f2():
    pg = pd.read_csv(FIGS / "Figure_4/epithelial_programmes/data/derived/Figure_5_patient_H_program_means_and_z.csv").set_index("display_id")
    with h5py.File(FIGS / "Figure_4/data/fig4_plot_data.h5", "r") as f:
        M = np.asarray(f["panel_g/subtype_correlation_matrix"])
        subs = [s.decode() if isinstance(s, bytes) else str(s) for s in f["panel_g/subtype_correlation_subtypes"][()]]
    tnbc = pd.DataFrame(M, index=[f"P{i}" for i in range(1, 8)], columns=subs)
    x, y = tnbc.loc[pg.index, "IM"], pg.NG1_mean
    rho = spearmanr(x, y)
    W, H = 165, 150
    fig = plt.figure(figsize=(W * PT, H * PT))
    ax = fig.add_axes([30 / W, 28 / H, 125 / W, 102 / H])
    ax.scatter(x, y, s=16, color="#3B6FB6", edgecolor="white", lw=0.5, zorder=3)
    for p in pg.index:
        ax.annotate(p, (x[p], y[p]), xytext=(3, 2), textcoords="offset points", fontsize=5.5)
    ax.set_xlabel("TNBCtype IM correlation (epithelium)")
    ax.set_ylabel("Patient mean PG1 activity")
    ax.set_title("PG1 (interferon / antigen presentation) vs IM subtype", fontsize=6.2, pad=3)
    ax.text(0.03, 0.97, f"Spearman ρ = {rho.correlation:.2f}, P = {rho.pvalue:.3f}, n = 7", transform=ax.transAxes,
            ha="left", va="top", fontsize=5.5)
    save(fig, "fig4_f2_pg1_im")
    return {"spearman_rho": float(rho.correlation), "spearman_p": float(rho.pvalue)}


def node_scores(nodes):
    """Global z of log1p(max(H @ W_node, 0)) across the 36,963 epithelial cells (Figure 5 extract_scripts/
    figure5_paired_node_activity.py, _global_z), indexed by source_obs_id."""
    meta = pd.read_parquet(FIGS / "Figure_4/epithelial_programmes/data/epithelial_H_cell_metadata.parquet")
    H = meta[[f"H_graph_{i}" for i in range(50)]].to_numpy(np.float64)
    W = pd.read_parquet(FIGS / "Figure_4/epithelial_programmes/data/inhouse_epithelial_W_graph.parquet").loc[nodes].to_numpy(np.float64)
    logged = np.log1p(np.maximum(H @ W.T, 0))
    z = (logged - logged.mean(axis=0)) / np.maximum(logged.std(axis=0), 1e-12)
    return pd.DataFrame(z, index=meta.source_obs_id.astype(str), columns=nodes)


def panel_g():
    cells = pd.read_csv(FIGS / "Figure_4/epithelial_programmes/data/derived/Figure_5_P1_P4_matched_node_activity.csv")
    scores = node_scores(["IFI27", "CD74", "APOL6", "TAP1"]).reindex(cells.source_obs_id.astype(str))
    for node in ("IFI27", "CD74", "APOL6", "TAP1"):
        stored = cells[node].notna().to_numpy()
        assert np.allclose(cells.loc[stored, node].to_numpy(), scores[node].to_numpy()[stored], atol=1e-4), f"{node}: recomputed scores differ"
        cells.loc[~stored, node] = scores[node].to_numpy()[~stored]
    sens = pd.read_csv(FIGS / "Figure_4/epithelial_programmes/data/derived/Figure_5_P1_P4_all_cell_sensitivity.csv")
    feats = [("NG1", "PG1 program"), ("IFI27", "IFI27"), ("CD74", "CD74"), ("APOL6", "APOL6")]
    W, H = 333, 112
    checks = {}
    for patient, note, name in (("P4", "P4 · recorded as metastatic (lung and bone)", "fig4_g_p4"),
                                ("P1", "P1 · recorded as non-metastatic", "fig4_h_p1")):
        fig = plt.figure(figsize=(W * PT, H * PT))
        block = cells[cells.patient.eq(patient)]
        n = int(block.groupby("Site").size().min())
        fig.text(14 / W, (H - 6) / H, f"{note} · matched epithelial cells, n = {n:,} per specimen",
                 fontsize=6, fontweight="bold", va="center")
        for c, (feat, label) in enumerate(feats):
            ax = fig.add_axes([(28 + c * 77) / W, 14 / H, 62 / W, 72 / H])
            vals = [block.loc[block.Site.eq(s), feat].to_numpy() for s in ("Bx", "Surgery")]
            parts = ax.violinplot(vals, positions=[0, 1], widths=0.8, showextrema=False)
            for body, col in zip(parts["bodies"], (BX, SURG)):
                body.set_facecolor(col); body.set_edgecolor("none"); body.set_alpha(0.75)
            ax.boxplot(vals, positions=[0, 1], widths=0.16, showfliers=False, patch_artist=True,
                       boxprops={"facecolor": "white", "linewidth": 0.5}, medianprops={"color": TEXT, "linewidth": 0.7},
                       whiskerprops={"linewidth": 0.5}, capprops={"linewidth": 0})
            delta = vals[1].mean() - vals[0].mean()
            ref = sens[(sens.patient.eq(patient)) & (sens.feature.eq(feat))].set_index("estimator").surgery_minus_biopsy_mean_z
            assert abs(delta - ref["depth_matched"]) < 1e-3, (patient, feat, delta, ref["depth_matched"])
            checks[f"{patient}_{feat}"] = {"matched": float(delta), "all_cells": float(ref["all_cells"])}
            ax.set_xticks([0, 1], ["Biopsy", "Surgery"], fontsize=5.5)
            ax.set_title(label, fontsize=6.2, pad=8, fontstyle="normal" if feat == "NG1" else "italic")
            ax.text(0.5, 1.02, f"Δ {delta:+.2f} (all cells {ref['all_cells']:+.2f})".replace("-", "−"), transform=ax.transAxes,
                    ha="center", va="bottom", fontsize=4.8, color="#333333")
            if c == 0:
                ax.set_ylabel("Activity (z)", fontsize=5.5)
        save(fig, name)
    return checks


if __name__ == "__main__":
    record = {"b": panel_b(), "f2": panel_f2(), "g_h": panel_g()}
    (PANELS / "new_panels_record.json").write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(record, indent=1)[:1500])
