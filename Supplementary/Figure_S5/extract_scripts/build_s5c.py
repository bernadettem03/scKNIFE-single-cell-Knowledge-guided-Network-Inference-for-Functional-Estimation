#!/usr/bin/env python3
"""Build Supplementary Figure 5C (GSE123845 external paired NAC validation) on A4 portrait.

Reads the derived specimen scores and paired Wilcoxon statistics in ../data/gse123845/ and writes
../outputs/Figure_S5C.pdf and ../outputs/Figure_S5C.png.
Run in the scknife_may environment.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Patch
from scipy.stats import wilcoxon, mannwhitneyu

HERE = Path(__file__).resolve().parents[1]
DATA = HERE / "data" / "gse123845"
OUT = HERE / "outputs"

for fp in ("/usr/share/fonts/truetype/crosextra/Carlito-Regular.ttf",
           "/usr/share/fonts/truetype/crosextra/Carlito-Bold.ttf"):
    if Path(fp).exists():
        font_manager.fontManager.addfont(fp)
mpl.rcParams["font.family"] = "Carlito"
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["svg.fonttype"] = "none"


def fmt_p(p):
    if p < 1e-4:
        return f"{p:.1e}"
    if p < 0.001:
        return f"{p:.4f}"
    return f"{p:.3f}"


def upper_whisker(vals):
    q25, q75 = np.percentile(vals, [25, 75])
    hi = q75 + 1.5 * (q75 - q25)
    return float(vals[vals <= hi].max())


def main():
    OUT.mkdir(exist_ok=True)
    scores = pd.read_csv(DATA / "gse123845_patient_scores.csv")
    stats = pd.read_csv(DATA / "gse123845_paired_validation_stats.csv").set_index(["cohort", "comparison", "signature"])

    tn = scores[scores["subtype_consensus"] == "TN"]
    t1_all = scores[scores["time"] == "T1"].set_index("patient")
    t2_all = scores[scores["time"] == "T2"].set_index("patient")
    pts_all = sorted(set(t1_all.index) & set(t2_all.index))

    t1_tn = tn[tn["time"] == "T1"].set_index("patient")
    t2_tn = tn[tn["time"] == "T2"].set_index("patient")
    t3_tn = tn[tn["time"] == "T3"].set_index("patient")
    pts_tn12 = sorted(set(t1_tn.index) & set(t2_tn.index))
    pts_tn123 = sorted(set(t1_tn.index) & set(t2_tn.index) & set(t3_tn.index))

    fig = plt.figure(figsize=(8.27, 11.69), dpi=300)
    fig.text(8 / 595.28, 1 - 12 / 841.89,
             "Supplementary Figure 5C · External paired NAC validation of Figures 4–5 (GSE123845)",
             fontsize=8.0, fontweight="bold", ha="left", va="baseline")

    gs = fig.add_gridspec(2, 2, left=0.10, right=0.96, top=0.92, bottom=0.44, wspace=0.30, hspace=0.44)

    # a: Grouped metabolism (All-NAC n=68)
    ax_a = fig.add_subplot(gs[0, 0])
    met_items = [
        ("FA_activation", "FA\nactivation", float(stats.loc[("All_NAC", "T2_vs_T1", "FA_activation"), "bh_q"])),
        ("Ether_lipid", "Ether\nlipid", float(stats.loc[("All_NAC", "T2_vs_T1", "Ether_lipid"), "bh_q"])),
        ("dATP_synthesis", "dATP\nsynthesis", float(stats.loc[("All_NAC", "T2_vs_T1", "dATP_synthesis"), "bh_q"])),
    ]
    top_a = 0.0
    for i, (col, lbl, qv) in enumerate(met_items):
        v1 = t1_all.loc[pts_all, col].to_numpy()
        v2 = t2_all.loc[pts_all, col].to_numpy()
        bp = ax_a.boxplot([v1, v2], positions=[i - 0.17, i + 0.17], widths=0.26, patch_artist=True, showfliers=False,
                          medianprops={"color": "#111111", "lw": 1.3},
                          boxprops={"edgecolor": "#333333", "lw": 0.75},
                          whiskerprops={"color": "#666666", "lw": 0.75},
                          capprops={"color": "#666666", "lw": 0.75})
        bp["boxes"][0].set_facecolor("#89B4D8"); bp["boxes"][0].set_alpha(0.75)
        bp["boxes"][1].set_facecolor("#E5989B"); bp["boxes"][1].set_alpha(0.75)
        n_up = int((v2 > v1).sum())
        n_dn = int((v2 < v1).sum())
        tag = f"{n_up}/68↑\nq={fmt_p(qv)}" if n_up >= n_dn else f"{n_dn}/68↓\nq={fmt_p(qv)}"
        ymax = max(upper_whisker(v1), upper_whisker(v2)) + 0.08
        top_a = max(top_a, ymax)
        ax_a.text(i, ymax, tag, ha="center", va="bottom", fontsize=6.0, fontweight="bold",
                  color="#B83227" if n_up >= n_dn else "#2E6B9E")
    ax_a.axhline(0, color="#CCCCCC", ls=":", lw=0.7)
    ax_a.set_xticks(range(3)); ax_a.set_xticklabels([x[1] for x in met_items], fontsize=7.0)
    ax_a.set_ylim(-1.52, top_a + 0.42)
    ax_a.set_ylabel("Signature z-score", fontsize=7.2)
    ax_a.set_title("All NAC: Metabolic signatures (n=68)", fontsize=8.0, fontweight="bold", pad=10)
    ax_a.tick_params(axis="y", labelsize=6.6)
    ax_a.legend(handles=[Patch(facecolor="#89B4D8", edgecolor="#333", label="T1 (pre-NAC)"),
                         Patch(facecolor="#E5989B", edgecolor="#333", label="T2 (on-NAC)")],
                loc="lower left", frameon=False, fontsize=6.2, ncol=2)
    ax_a.spines["top"].set_visible(False); ax_a.spines["right"].set_visible(False)

    # b: Grouped PG1 + 4 markers (TNBC n=23)
    ax_b = fig.add_subplot(gs[0, 1])
    pg_items = [("PG1_IFN_APM", "PG1"), ("z_CD74", "CD74"), ("z_IFI27", "IFI27"), ("z_APOL6", "APOL6"), ("z_TAP1", "TAP1")]
    top_b = 0.0
    for i, (col, lbl) in enumerate(pg_items):
        v1 = t1_tn.loc[pts_tn12, col].to_numpy()
        v2 = t2_tn.loc[pts_tn12, col].to_numpy()
        p = wilcoxon(v2 - v1).pvalue
        bp = ax_b.boxplot([v1, v2], positions=[i - 0.17, i + 0.17], widths=0.26, patch_artist=True, showfliers=False,
                          medianprops={"color": "#111111", "lw": 1.3},
                          boxprops={"edgecolor": "#333333", "lw": 0.75},
                          whiskerprops={"color": "#666666", "lw": 0.75},
                          capprops={"color": "#666666", "lw": 0.75})
        bp["boxes"][0].set_facecolor("#89B4D8"); bp["boxes"][0].set_alpha(0.75)
        bp["boxes"][1].set_facecolor("#E5989B"); bp["boxes"][1].set_alpha(0.75)
        n_up = int((v2 > v1).sum())
        ymax = max(upper_whisker(v1), upper_whisker(v2)) + 0.12
        top_b = max(top_b, ymax)
        ax_b.text(i, ymax, f"{n_up}/23↑\nP={fmt_p(p)}", ha="center", va="bottom", fontsize=5.5, fontweight="bold", color="#B83227")
    ax_b.axhline(0, color="#CCCCCC", ls=":", lw=0.7)
    ax_b.set_xticks(range(5)); ax_b.set_xticklabels([x[1] for x in pg_items], fontsize=7.0)
    ax_b.set_ylim(-2.25, top_b + 0.65)
    ax_b.set_ylabel("Signature / gene z-score", fontsize=7.2)
    ax_b.set_title("TNBC: PG1 & markers on-NAC (n=23)", fontsize=8.0, fontweight="bold", pad=10)
    ax_b.tick_params(axis="y", labelsize=6.6)
    ax_b.spines["top"].set_visible(False); ax_b.spines["right"].set_visible(False)

    # c: TNBC delta dATP by pathologic response
    ax_c = fig.add_subplot(gs[1, 0])
    d_datp = (t2_tn.loc[pts_tn12, "dATP_synthesis"].astype(float) - t1_tn.loc[pts_tn12, "dATP_synthesis"].astype(float))
    st = t1_tn.loc[pts_tn12, "pcr_status"].astype(str)
    v_pcr = d_datp[st == "0"].to_numpy()
    v_rd = d_datp[st == "1"].to_numpy()
    _, p_pcr = mannwhitneyu(v_pcr, v_rd, alternative="two-sided")
    ax_c.axhline(0, color="#888888", ls="--", lw=0.8, zorder=1)
    parts = ax_c.violinplot([v_pcr, v_rd], positions=[0, 1], widths=0.50, showmeans=False, showmedians=False, showextrema=False)
    for body, col in zip(parts["bodies"], ("#2E8B57", "#9E7B6B")):
        body.set_facecolor(col); body.set_edgecolor("none"); body.set_alpha(0.28)
    ax_c.boxplot([v_pcr, v_rd], positions=[0, 1], widths=0.18, patch_artist=True, showfliers=False,
                 medianprops={"color": "#111111", "lw": 1.4},
                 boxprops={"facecolor": "white", "edgecolor": "#333333", "lw": 0.8},
                 whiskerprops={"color": "#555555", "lw": 0.8},
                 capprops={"color": "#555555", "lw": 0.8}, zorder=4)
    rng = np.random.default_rng(7)
    for pos, vals, col in [(0, v_pcr, "#2E8B57"), (1, v_rd, "#9E7B6B")]:
        ax_c.scatter(pos + rng.uniform(-0.08, 0.08, size=len(vals)), vals, s=20, color=col,
                     alpha=0.88, edgecolors="white", linewidths=0.45, zorder=5)
    ax_c.set_xticks([0, 1])
    ax_c.set_xticklabels([f"pCR (n={len(v_pcr)})\nmed={np.median(v_pcr):.2f}",
                          f"Residual (n={len(v_rd)})\nmed={np.median(v_rd):.2f}"], fontsize=6.8)
    ax_c.set_ylabel("Δ dATP synthesis (T2 − T1)", fontsize=7.2)
    ax_c.set_title("TNBC: dATP drop is deeper in pCR", fontsize=8.0, fontweight="bold", pad=12)
    ax_c.tick_params(axis="y", labelsize=6.6)
    ax_c.text(0.5, 1.015, f"16/23 down (q=0.003); pCR vs Residual P={fmt_p(p_pcr)}",
              transform=ax_c.transAxes, ha="center", va="bottom", fontsize=6.2, color="#333333")
    ax_c.spines["top"].set_visible(False); ax_c.spines["right"].set_visible(False)

    # d: Matched 3-timepoint TNBC PG1 trajectory (n=8 residual)
    ax_d = fig.add_subplot(gs[1, 1])
    traj_specs = [
        ("PG1_IFN_APM", "PG1 (T2→T3: 7/8↓, P=0.016)", "#B83227", "-"),
        ("z_CD74", "CD74 (7/8↓, P=0.039)", "#D97706", "-"),
        ("z_TAP1", "TAP1 (8/8↓, P=0.008)", "#2E6B9E", "-"),
        ("z_APOL6", "APOL6 (7/8↓, P=0.055)", "#6C5B7B", "--"),
    ]
    xs = np.array([0, 1, 2])
    for col, lbl, c, ls in traj_specs:
        mat_t = np.vstack([
            t1_tn.loc[pts_tn123, col].astype(float).to_numpy(),
            t2_tn.loc[pts_tn123, col].astype(float).to_numpy(),
            t3_tn.loc[pts_tn123, col].astype(float).to_numpy(),
        ])
        med = np.median(mat_t, axis=1)
        q25 = np.percentile(mat_t, 25, axis=1)
        q75 = np.percentile(mat_t, 75, axis=1)
        ax_d.plot(xs, med, marker="o", ms=4.8, lw=1.7, color=c, ls=ls, label=lbl, zorder=4)
        ax_d.fill_between(xs, q25, q75, color=c, alpha=0.10, zorder=2)
    ax_d.axhline(0, color="#888888", ls=":", lw=0.7)
    ax_d.set_xticks(xs)
    ax_d.set_xticklabels(["T1\n(pre-NAC)", "T2\n(on-NAC)", "T3\n(residual)"], fontsize=6.9)
    ax_d.set_ylabel("Cohort median z-score (IQR)", fontsize=7.2)
    ax_d.set_title("Matched 3-timepoint TNBC PG1 trajectory (n=8)", fontsize=8.0, fontweight="bold", pad=12)
    ax_d.tick_params(axis="y", labelsize=6.6)
    ax_d.legend(loc="lower left", frameon=False, fontsize=6.0)
    ax_d.text(0.5, 1.015, "Acute on-NAC induction followed by residual-surgery loss",
              transform=ax_d.transAxes, ha="center", va="bottom", fontsize=6.2, color="#333333")
    ax_d.spines["top"].set_visible(False); ax_d.spines["right"].set_visible(False)

    for ax, letter in zip((ax_a, ax_b, ax_c, ax_d), "abcd"):
        ax.text(-0.16, 1.12, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", ha="left", va="top")

    fig.savefig(OUT / "Figure_S5C.pdf")
    fig.savefig(OUT / "Figure_S5C.png", dpi=200)
    plt.close(fig)
    print("Built", OUT / "Figure_S5C.pdf")


if __name__ == "__main__":
    main()
