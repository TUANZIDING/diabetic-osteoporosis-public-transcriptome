#!/usr/bin/env python3
"""Exploratory exact-permutation and bootstrap checks for pathway contrasts."""

from __future__ import annotations

import itertools
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "run_99ed0df5bd7b4845"
OUT = RESULTS

CONTRASTS = {
    "direct_DOP": ("DMOP", "Normal", "DMOP_vs_Normal"),
    "GSE156061": ("T2D", "Control", "T2D_vs_Control"),
    "GSE62402": ("D", "G", "Low_BMD_vs_High_BMD"),
}


def exact_permutation_p(a: np.ndarray, b: np.ndarray) -> float:
    pool = np.concatenate([a, b])
    n_a = len(a)
    observed = float(a.mean() - b.mean())
    diffs = []
    for chosen in itertools.combinations(range(len(pool)), n_a):
        mask = np.zeros(len(pool), dtype=bool)
        mask[list(chosen)] = True
        diffs.append(float(pool[mask].mean() - pool[~mask].mean()))
    diffs_arr = np.asarray(diffs)
    return float((np.abs(diffs_arr) >= abs(observed) - 1e-12).mean())


def bootstrap_ci(a: np.ndarray, b: np.ndarray, seed: int = 20260801, n_boot: int = 20000) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    a_idx = rng.integers(0, len(a), size=(n_boot, len(a)))
    b_idx = rng.integers(0, len(b), size=(n_boot, len(b)))
    diffs = a[a_idx].mean(axis=1) - b[b_idx].mean(axis=1)
    return float(np.quantile(diffs, 0.025)), float(np.quantile(diffs, 0.975))


def bh_adjust(values: list[float]) -> list[float]:
    p = np.asarray(values, dtype=float)
    order = np.argsort(p)
    adjusted = np.empty_like(p)
    running = 1.0
    for rank in range(len(p) - 1, -1, -1):
        idx = order[rank]
        running = min(running, p[idx] * len(p) / (rank + 1))
        adjusted[idx] = running
    return adjusted.tolist()


def main() -> None:
    tidy = pd.read_csv(RESULTS / "pathway_activity_scores_tidy.csv")
    rows: list[dict[str, object]] = []
    for source, (group_a, group_b, contrast) in CONTRASTS.items():
        p_values: list[float] = []
        local_rows: list[dict[str, object]] = []
        for pathway in sorted(tidy.loc[tidy.source == source, "pathway"].unique()):
            subset = tidy[(tidy.source == source) & (tidy.pathway == pathway)]
            a = subset.loc[subset["sample"].str.startswith(group_a), "activity_z"].dropna().to_numpy()
            b = subset.loc[subset["sample"].str.startswith(group_b), "activity_z"].dropna().to_numpy()
            effect = float(a.mean() - b.mean())
            ci_low, ci_high = bootstrap_ci(a, b)
            p_exact = exact_permutation_p(a, b)
            local_rows.append({
                "source": source,
                "contrast": contrast,
                "pathway": pathway,
                "n_a": len(a),
                "n_b": len(b),
                "effect_a_minus_b": effect,
                "bootstrap_95ci_low": ci_low,
                "bootstrap_95ci_high": ci_high,
                "exact_permutation_p": p_exact,
                "direction_sign": int(np.sign(effect)),
            })
            p_values.append(p_exact)
        adjusted = bh_adjust(p_values)
        for row, q in zip(local_rows, adjusted):
            row["bh_q_across_six_pre_specified_pathways"] = q
            rows.append(row)

    robustness = pd.DataFrame(rows)
    robustness.to_csv(OUT / "robustness_statistics.csv", index=False)

    effects = robustness.pivot(index="pathway", columns="contrast", values="effect_a_minus_b")
    correlation_rows = []
    for proxy in ["T2D_vs_Control", "Low_BMD_vs_High_BMD"]:
        joined = effects[["DMOP_vs_Normal", proxy]].dropna()
        rho, p = spearmanr(joined["DMOP_vs_Normal"], joined[proxy])
        correlation_rows.append({
            "reference_contrast": "DMOP_vs_Normal",
            "proxy_contrast": proxy,
            "n_pathways": len(joined),
            "spearman_rho": float(rho),
            "spearman_p_exploratory": float(p),
        })
    pd.DataFrame(correlation_rows).to_csv(OUT / "cohort_effect_direction_correlation.csv", index=False)
    print(robustness.to_string(index=False))
    print(pd.DataFrame(correlation_rows).to_string(index=False))


if __name__ == "__main__":
    main()
