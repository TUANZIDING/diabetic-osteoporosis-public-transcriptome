#!/usr/bin/env python3
"""Create reproducible quantitative figures for the manuscript draft."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "run_99ed0df5bd7b4845"
OUT = ROOT / "researchwrite" / "scientific-reports-diabetic-osteoporosis" / "exports" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 11,
    "axes.labelsize": 9,
    "figure.dpi": 150,
    "savefig.dpi": 300,
})


def save(fig: plt.Figure, stem: str) -> None:
    fig.tight_layout()
    fig.savefig(OUT / f"{stem}.png", bbox_inches="tight")
    fig.savefig(OUT / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)


def contrast_heatmap() -> None:
    df = pd.read_csv(RESULTS / "robustness_statistics.csv")
    pivot = df.pivot(index="pathway", columns="contrast", values="effect_a_minus_b")
    col_order = ["DMOP_vs_Normal", "T2D_vs_Control", "Low_BMD_vs_High_BMD"]
    row_order = ["insulin_igf", "wnt_beta_catenin", "age_rage", "foxo_stress", "protein_processing_er", "osteoclast_differentiation"]
    pivot = pivot.loc[row_order, col_order]
    labels = {
        "DMOP_vs_Normal": "Direct DOP\nDMOP − Normal",
        "T2D_vs_Control": "Diabetes proxy\nT2D − control",
        "Low_BMD_vs_High_BMD": "Low-BMD proxy\nLow − high BMD",
    }
    row_labels = {
        "insulin_igf": "Insulin signalling",
        "wnt_beta_catenin": "Wnt / β-catenin",
        "age_rage": "AGE–RAGE",
        "foxo_stress": "FOXO stress proxy",
        "protein_processing_er": "ER-stress proxy",
        "osteoclast_differentiation": "Osteoclast differentiation",
    }
    fig, ax = plt.subplots(figsize=(6.3, 4.2))
    lim = float(np.max(np.abs(pivot.to_numpy())))
    im = ax.imshow(pivot.to_numpy(), cmap="RdBu_r", norm=TwoSlopeNorm(vmin=-lim, vcenter=0, vmax=lim), aspect="auto")
    ax.set_xticks(range(len(col_order)), [labels[c] for c in col_order])
    ax.set_yticks(range(len(row_order)), [row_labels[r] for r in row_order])
    ax.tick_params(length=0)
    for i in range(pivot.shape[0]):
        for j in range(pivot.shape[1]):
            value = pivot.iloc[i, j]
            ax.text(j, i, f"{value:+.2f}", ha="center", va="center", color="black", fontsize=8)
    ax.set_title("Pre-specified pathway activity contrasts")
    ax.set_xlabel("Evidence tier and group contrast")
    cbar = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.04)
    cbar.set_label("Mean activity difference")
    save(fig, "Figure_2_pathway_contrast_heatmap")


def study_design() -> None:
    fig, ax = plt.subplots(figsize=(8.0, 4.2))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 6)
    ax.axis("off")

    boxes = [
        (0.35, 3.55, 2.1, 1.35, "Direct DOP discovery", "Public supplement\nNormal / T2D / DMOP\nn=3 / 3 / 3", "#f3c6b4"),
        (3.05, 4.0, 2.1, 1.35, "Diabetes proxy", "GSE156061\nCD14+ monocytes\nControl / T2D: 5 / 5", "#f4df9e"),
        (3.05, 1.95, 2.1, 1.35, "Low-BMD proxy", "GSE62402\nBlood monocytes\nHigh / low BMD: 5 / 5", "#b9d9e8"),
        (6.0, 3.55, 2.1, 1.35, "Reference localization", "GSE169396 S1\nHuman femoral-head cells\n5,131 retained cells", "#c8ddb6"),
    ]
    for x, y, w, h, title, body, color in boxes:
        patch = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.04,rounding_size=0.08", linewidth=1.1, edgecolor="#2f3b43", facecolor=color)
        ax.add_patch(patch)
        ax.text(x + w / 2, y + h - 0.3, title, ha="center", va="center", fontsize=8.6, weight="bold")
        ax.text(x + w / 2, y + 0.52, body, ha="center", va="center", fontsize=8, linespacing=1.35)

    def arrow(x1, y1, x2, y2):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=12, linewidth=1.2, color="#59666d"))

    arrow(2.5, 4.2, 3.0, 4.55)
    arrow(2.5, 4.0, 3.0, 2.65)
    arrow(5.25, 4.55, 5.9, 4.55)
    arrow(5.25, 2.65, 5.9, 4.0)

    ax.text(5.0, 5.55, "Pre-specified endocrine–bone axis gene sets", ha="center", va="center", fontsize=12, weight="bold")
    ax.text(5.0, 0.95, "Pathway scores → exact permutation tests → bootstrap intervals → BH correction → evidence-graded interpretation", ha="center", va="center", fontsize=9)
    ax.text(8.9, 4.25, "Not direct DOP\nvalidation", ha="center", va="center", fontsize=8, color="#7b2d26", weight="bold")
    save(fig, "Figure_1_study_design")


def cell_localization() -> None:
    df = pd.read_csv(RESULTS / "GSE169396_pathway_activity_by_coarse_cell_type.csv")
    pivot = df.pivot(index="coarse_cell_type", columns="pathway", values="mean_activity")
    counts = df.drop_duplicates(["coarse_cell_type"])[["coarse_cell_type", "n_cells"]].set_index("coarse_cell_type")["n_cells"]
    order = counts.sort_values(ascending=False).index.tolist()
    row_order = [x for x in order if x in pivot.index]
    col_order = ["insulin_igf", "wnt_beta_catenin", "age_rage", "foxo_stress", "protein_processing_er", "osteoclast_differentiation"]
    pivot = pivot.loc[row_order, col_order]
    row_labels = [f"{x} (n={int(counts[x])})" for x in row_order]
    col_labels = ["Insulin", "Wnt", "AGE–RAGE", "FOXO", "ER stress", "Osteoclast"]
    fig, ax = plt.subplots(figsize=(7.2, 4.5))
    im = ax.imshow(pivot.to_numpy(), cmap="YlGnBu", aspect="auto")
    ax.set_xticks(range(len(col_order)), col_labels, rotation=35, ha="right")
    ax.set_yticks(range(len(row_order)), row_labels)
    ax.tick_params(length=0)
    for i in range(pivot.shape[0]):
        for j in range(pivot.shape[1]):
            ax.text(j, i, f"{pivot.iloc[i, j]:.2f}", ha="center", va="center", fontsize=7)
    ax.set_title("Reference-atlas localization in verified GSE169396 S1")
    ax.set_xlabel("Mean log1p activity score")
    cbar = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.03)
    cbar.set_label("Mean log1p activity")
    save(fig, "Figure_3_GSE169396_reference_localization")


if __name__ == "__main__":
    study_design()
    contrast_heatmap()
    cell_localization()
