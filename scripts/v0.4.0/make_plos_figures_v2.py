#!/usr/bin/env python3
"""Create evidence-bounded PLOS ONE figures for Gate-B run 9d975c7eaccb4994."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
import pandas as pd
import seaborn as sns


ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "results/v0.4.0"
OUT = ROOT / "figures/plos_one_v2"
OUT.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "font.size": 7,
    "axes.titlesize": 8,
    "axes.labelsize": 7,
    "axes.spines.right": False,
    "axes.spines.top": False,
    "axes.linewidth": 0.7,
    "legend.frameon": False,
})

BLUE = "#3B6FB6"
ORANGE = "#D9822B"
TEAL = "#3A8D7D"
RED = "#B94A48"
GREY = "#6F7782"
LIGHT = "#E9EDF2"
PATHWAYS = ["age_rage", "foxo_stress", "insulin_igf", "osteoclast_differentiation", "protein_processing_er", "wnt_beta_catenin"]
PLABEL = {"age_rage": "AGE–RAGE", "foxo_stress": "FOXO/stress", "insulin_igf": "Insulin/IGF", "osteoclast_differentiation": "Osteoclast", "protein_processing_er": "ER processing", "wnt_beta_catenin": "Wnt/β-catenin"}
METHOD = {"mean_z": "Mean-z", "rank_score": "Rank", "ssgsea_nes": "ssGSEA"}


def panel(ax, letter: str) -> None:
    ax.text(-0.12, 1.08, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="top")


def save(fig: plt.Figure, stem: str) -> None:
    fig.savefig(OUT / f"{stem}.svg", bbox_inches="tight")
    fig.savefig(OUT / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{stem}.tiff", dpi=600, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(OUT / f"{stem}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def fig1_architecture() -> None:
    fig = plt.figure(figsize=(7.1, 4.0), constrained_layout=True)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.25, 1])
    ax = fig.add_subplot(gs[0, 0]); ax.axis("off"); panel(ax, "a")
    boxes = [
        (0.03, 0.77, 0.32, 0.15, "Direct DOP bulk\n3 Normal / 3 T2D /\n3 DMOP", BLUE),
        (0.03, 0.54, 0.32, 0.15, "Context cohorts\ndiabetes, bone\nand cell model", GREY),
        (0.03, 0.31, 0.32, 0.15, "Human bone atlas\n4 samples; 30,512 cells", TEAL),
        (0.03, 0.08, 0.32, 0.15, "Serum miRNA cohort\n74 participants; QC only", ORANGE),
        (0.61, 0.66, 0.34, 0.18, "Primary inference\nexact tests + multiplicity", BLUE),
        (0.61, 0.38, 0.34, 0.18, "Transportability and\nreference localization", TEAL),
        (0.61, 0.10, 0.34, 0.18, "Validation unresolved\nstrong target map\nunavailable", RED),
    ]
    for x, y, w, h, text, color in boxes:
        ax.add_patch(plt.Rectangle((x, y), w, h, transform=ax.transAxes, facecolor=color + "18", edgecolor=color, lw=1.2))
        ax.text(x + w/2, y + h/2, text, transform=ax.transAxes, ha="center", va="center", fontsize=6.4)
    for y0, y1 in [(0.845, 0.75), (0.615, 0.47), (0.385, 0.47), (0.155, 0.19)]:
        ax.annotate("", xy=(0.61, y1), xytext=(0.35, y0), xycoords=ax.transAxes, arrowprops=dict(arrowstyle="->", color=GREY, lw=1))
    ax.set_title("Evidence tiers and permitted inferences", loc="left", pad=8)

    ax = fig.add_subplot(gs[0, 1]); panel(ax, "b")
    labels = ["Direct DOP", "Diabetes proxy", "Bone proxy 1", "Bone proxy 2", "Cell model", "Bone atlas", "miRNA QC"]
    ns = [9, 10, 10, 80, 6, 4, 74]
    colors = [BLUE, GREY, GREY, GREY, GREY, TEAL, ORANGE]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, ns, color=colors, alpha=.88)
    for yi, n in zip(y, ns): ax.text(n + 1.3, yi, str(n), va="center", fontsize=7)
    ax.set_yticks(y, labels); ax.set_xlabel("Participants or biological samples")
    ax.set_xlim(0, 90); ax.set_ylim(-1.15, 6.8); ax.set_title("Analysis inventory", loc="left")
    ax.text(0, -0.78, "Atlas bar denotes four biological samples, not cell count.", fontsize=6.3, color=GREY)
    save(fig, "Figure_1_evidence_architecture")


def fig2_direct() -> None:
    stats = pd.read_csv(RUN / "bulk_multimethod_statistics.csv")
    d = stats[(stats.source == "direct_DOP") & (stats.contrast == "DMOP_vs_T2D")].copy()
    d["signed_strength"] = np.sign(d.effect_a_minus_b) * -np.log10(d.p_value.clip(lower=1e-12))
    grid = d.pivot(index="method", columns="pathway", values="signed_strength").reindex(index=list(METHOD), columns=PATHWAYS)
    pgrid = d.pivot(index="method", columns="pathway", values="p_value").reindex(index=list(METHOD), columns=PATHWAYS)

    fig = plt.figure(figsize=(7.1, 5.7), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.1], width_ratios=[1.35, 1])
    ax = fig.add_subplot(gs[0, :]); panel(ax, "a")
    sns.heatmap(grid, cmap="vlag", center=0, vmin=-1.05, vmax=1.05, linewidths=.6, linecolor="white", cbar_kws={"label": "Signed −log10(exact P)"}, ax=ax)
    for i in range(grid.shape[0]):
        for j in range(grid.shape[1]):
            ax.text(j+.5, i+.5, f"P={pgrid.iloc[i,j]:.1f}", ha="center", va="center", fontsize=6)
    ax.set_xticklabels([PLABEL[p] for p in PATHWAYS], rotation=25, ha="right")
    ax.set_yticklabels([METHOD[m] for m in grid.index], rotation=0)
    ax.set_xlabel(""); ax.set_ylabel(""); ax.set_title("Direct DMOP versus T2D: direction and exact-test resolution", loc="left")

    ax = fig.add_subplot(gs[1, 0]); panel(ax, "b")
    s = pd.read_csv(RUN / "direct_DOP_mean_z_pathway_scores.csv", index_col=0)
    values = s.loc["protein_processing_er"]
    groups = [c.split("_", 1)[0] for c in values.index]
    order = ["Normal", "T2D", "DMOP"]
    for xi, group in enumerate(order):
        v = values[np.array(groups) == group].to_numpy(float)
        ax.scatter(np.full(len(v), xi) + np.linspace(-.08, .08, len(v)), v, s=35, color=[GREY, ORANGE, BLUE][xi], edgecolor="white", linewidth=.5, zorder=3)
        ax.hlines(v.mean(), xi-.22, xi+.22, color="black", lw=1.2)
    ax.set_xticks(range(3), ["Normal\n(n=3)", "T2D\n(n=3)", "DMOP\n(n=3)"])
    ax.set_ylabel("ER-processing mean-z score")
    ax.axhline(0, color=LIGHT, lw=.8)
    ax.set_title("Observed direct-cohort scores", loc="left")
    ax.text(.02, .02, "DMOP vs T2D exact P=0.10; global BH q=0.80", transform=ax.transAxes, fontsize=6.3, color=GREY)

    ax = fig.add_subplot(gs[1, 1]); panel(ax, "c")
    rnd = pd.read_csv(RUN / "direct_DOP_matched_random_set_calibration.csv")
    rnd = rnd[rnd.contrast == "DMOP_vs_T2D"].set_index("pathway").loc[PATHWAYS]
    vals = -np.log10(rnd.empirical_two_sided_p)
    yy = np.arange(len(PATHWAYS))[::-1]
    ax.barh(yy, vals, color=[RED if q < .05 else GREY for q in rnd.bh_q_across_six_pathways], alpha=.85)
    ax.axvline(-np.log10(.05), color="black", ls="--", lw=.8)
    ax.set_yticks(yy, [PLABEL[p] for p in PATHWAYS]); ax.set_xlabel("−log10(empirical P)")
    ax.set_title("Matched random-set sensitivity", loc="left")
    ax.text(.02, .98, "10,000 size/expression-matched sets;\nsensitivity analysis, not clinical validation", transform=ax.transAxes, fontsize=6.2, color=GREY, va="top", bbox=dict(facecolor="white", edgecolor="none", alpha=.82, pad=1.5))
    save(fig, "Figure_2_direct_DOP_robustness")


def fig3_transportability() -> None:
    t = pd.read_csv(RUN / "bulk_multimethod_statistics.csv")
    t = t[t.source != "direct_DOP"].copy()
    t["row"] = t.source.map({"GSE156061": "Diabetes proxy", "GSE62402": "Bone proxy (small)", "GSE56815": "Bone proxy (n=80)", "GSE180504": "Cell model"}) + " · " + t.method.map(METHOD)
    t["signed_q"] = np.sign(t.effect_a_minus_b) * -np.log10(t.bh_q_global_18_pathway_method_tests.clip(lower=1e-12))
    rows = [f"{src} · {METHOD[m]}" for src in ["Diabetes proxy", "Bone proxy (small)", "Bone proxy (n=80)", "Cell model"] for m in METHOD]
    grid = t.pivot(index="row", columns="pathway", values="signed_q").reindex(index=rows, columns=PATHWAYS)
    fig = plt.figure(figsize=(6.7, 5.1), constrained_layout=True)
    gs = fig.add_gridspec(1, 2, width_ratios=[25, 1])
    ax = fig.add_subplot(gs[0, 0]); cax = fig.add_subplot(gs[0, 1]); panel(ax, "a")
    norm = TwoSlopeNorm(vmin=-1.3, vcenter=0, vmax=1.3)
    sns.heatmap(grid, cmap="vlag", norm=norm, linewidths=.5, linecolor="white", cbar_ax=cax, cbar_kws={"label": "Signed −log10(global BH q)"}, ax=ax)
    ax.set_aspect("auto")
    ax.set_xticklabels([PLABEL[p] for p in PATHWAYS], rotation=25, ha="right")
    ax.set_yticklabels(grid.index, rotation=0); ax.set_xlabel(""); ax.set_ylabel("")
    ax.set_title("Context-specific pathway directions after global multiplicity correction", loc="left")
    ax.text(0, -0.18, "No cell reaches global BH q<0.05. Colours denote effect direction;\nintensity denotes corrected evidence.", transform=ax.transAxes, fontsize=6.4, color=GREY)
    save(fig, "Figure_3_context_transportability")


def fig4_atlas() -> None:
    fractions = pd.read_csv(RUN / "GSE169396_coarse_cell_type_fractions.csv")
    activity = pd.read_csv(RUN / "GSE169396_pathway_activity_by_coarse_cell_type.csv")
    types = ["osteoclast_monocyte", "osteoblastic_stromal", "chondrocyte", "endothelial", "B_cell", "T_cell", "NK_cell", "unresolved"]
    tlabel = {"osteoclast_monocyte": "Osteoclast/monocyte", "osteoblastic_stromal": "Osteoblastic/stromal", "chondrocyte": "Chondrocyte", "endothelial": "Endothelial", "B_cell": "B cell", "T_cell": "T cell", "NK_cell": "NK cell", "unresolved": "Unresolved"}
    fig = plt.figure(figsize=(7.1, 5.2), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.1, 1], width_ratios=[1.45, .75])
    ax = fig.add_subplot(gs[0, :]); panel(ax, "a")
    piv = fractions.pivot(index="sample", columns="coarse_cell_type", values="fraction_within_sample").reindex(columns=types)
    bottom = np.zeros(len(piv))
    palette = sns.color_palette("Set2", n_colors=len(types))
    for typ, color in zip(types, palette):
        ax.bar(piv.index, piv[typ], bottom=bottom, color=color, label=tlabel[typ], width=.72)
        bottom += piv[typ].to_numpy()
    ax.set_ylim(0, 1); ax.set_ylabel("Fraction of retained cells"); ax.set_title("Sample-level coarse cell-type composition", loc="left")
    ax.legend(ncol=4, bbox_to_anchor=(.5, -0.19), loc="upper center", fontsize=6)

    ax = fig.add_subplot(gs[1, 0]); panel(ax, "b")
    a = activity.pivot(index="pathway", columns="coarse_cell_type", values="mean_activity").reindex(index=PATHWAYS, columns=types)
    az = a.sub(a.mean(axis=1), axis=0).div(a.std(axis=1, ddof=0), axis=0)
    sns.heatmap(az, cmap="vlag", center=0, vmin=-2, vmax=2, linewidths=.5, linecolor="white", cbar_kws={"label": "Row z-score"}, ax=ax)
    ax.set_yticklabels([PLABEL[p] for p in PATHWAYS], rotation=0)
    ax.set_xticklabels([tlabel[t] for t in types], rotation=30, ha="right")
    ax.set_xlabel(""); ax.set_ylabel(""); ax.set_title("Descriptive pathway localization", loc="left")

    ax = fig.add_subplot(gs[1, 1]); ax.axis("off"); panel(ax, "c")
    qc = json.loads((RUN / "GSE169396_scrna_qc.json").read_text())
    lines = ["Reference-atlas QC", f"4/4 samples recovered", f"{qc['raw_cells']:,} raw cells", f"{qc['retained_cells']:,} retained ({qc['retention_fraction']*100:.1f}%)", "", "Boundary", "No DOP labels", "No cell-level inference", "Localization only"]
    ax.add_patch(plt.Rectangle((.05, .05), .9, .9, transform=ax.transAxes, facecolor=LIGHT, edgecolor=GREY, lw=.8))
    ax.text(.13, .87, "\n".join(lines), transform=ax.transAxes, va="top", linespacing=1.45)
    save(fig, "Figure_4_bone_atlas_localization")


def fig_s1_mirna_qc() -> None:
    meta = pd.read_csv(RUN / "GSE70318_sample_metadata.csv")
    pca = pd.read_csv(RUN / "GSE70318_pca_qc.csv")
    qc = json.loads((RUN / "GSE70318_matrix_qc.json").read_text())
    groups = ["nonT2D_no_fracture", "T2D_no_fracture", "nonT2D_fracture", "T2D_fracture"]
    glabel = {"nonT2D_no_fracture": "Control", "T2D_no_fracture": "T2D", "nonT2D_fracture": "Fracture", "T2D_fracture": "T2D + fracture"}
    colors = dict(zip(groups, [GREY, ORANGE, TEAL, BLUE]))
    fig = plt.figure(figsize=(7.1, 3.5), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, width_ratios=[.8, 1.25, 1])
    ax = fig.add_subplot(gs[0, 0]); panel(ax, "a")
    counts = meta.clinical_group.value_counts().reindex(groups)
    ax.bar(range(4), counts, color=[colors[g] for g in groups])
    ax.set_xticks(range(4), [glabel[g] for g in groups], rotation=30, ha="right"); ax.set_ylabel("Participants")
    ax.set_title("Clinical strata", loc="left"); ax.set_ylim(0, 22)
    for i, n in enumerate(counts): ax.text(i, n+.5, str(n), ha="center")

    ax = fig.add_subplot(gs[0, 1]); panel(ax, "b")
    for g in groups:
        q = pca[pca.clinical_group == g]
        ax.scatter(q.PC1, q.PC2, s=23, color=colors[g], label=glabel[g], alpha=.85, edgecolor="white", linewidth=.35)
    ax.set_xlabel(f"PC1 ({qc['pca_variance_explained_pc1']*100:.1f}%)"); ax.set_ylabel(f"PC2 ({qc['pca_variance_explained_pc2']*100:.1f}%)")
    ax.set_title("Unsupervised matrix QC", loc="left"); ax.legend(fontsize=6)

    ax = fig.add_subplot(gs[0, 2]); ax.axis("off"); panel(ax, "c")
    text = (
        "Matrix integrity\n"
        "74 samples · 153 miRNAs\n"
        "0 missing values\n"
        "22 blank trailing rows excluded\n\n"
        "Prespecified boundary\n"
        "Strong-evidence target map\n"
        "unavailable\n"
        "No pathway-outcome test\n"
        "performed\n"
        "Independent validation\n"
        "not established"
    )
    ax.add_patch(plt.Rectangle((.04, .05), .92, .9, transform=ax.transAxes, facecolor="#FFF4E5", edgecolor=ORANGE, lw=.9))
    ax.text(.11, .88, text, transform=ax.transAxes, va="top", fontsize=5.8, linespacing=1.35, clip_on=True)
    save(fig, "Figure_S1_GSE70318_QC")


if __name__ == "__main__":
    fig1_architecture()
    fig2_direct()
    fig3_transportability()
    fig4_atlas()
    fig_s1_mirna_qc()
    print(f"Figures written to {OUT}")
