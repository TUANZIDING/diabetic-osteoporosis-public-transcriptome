#!/usr/bin/env python3
"""Frozen Gate-B robustness analysis for the PLOS ONE DOP revision.

This script implements the bulk-expression portion of
``prespecified_analysis_plan_plos_one_v2.0.md``.  It does not fit classifiers,
pool non-equivalent cohorts, or treat proxy cohorts as direct DOP validation.
"""

from __future__ import annotations

import csv
import gzip
import io
import itertools
import json
import platform
import sys
from pathlib import Path

import gseapy as gp
import numpy as np
import pandas as pd
import scipy
import statsmodels
import statsmodels.api as sm

from analyze_dop_axis import (
    collapse_by_symbol,
    load_kegg_sets,
    platform_probe_to_symbol,
    read_direct_dop,
    read_gse156061,
    read_gse62402,
    zscore_rows,
)


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "run_9d975c7eaccb4994"
OUT.mkdir(parents=True, exist_ok=True)
SEED = 20260804
METHODS = ("mean_z", "rank_score", "ssgsea_nes")


def bh_adjust(values: list[float]) -> list[float]:
    p = np.asarray(values, dtype=float)
    order = np.argsort(p)
    out = np.empty_like(p)
    running = 1.0
    for rank in range(len(p) - 1, -1, -1):
        idx = order[rank]
        running = min(running, p[idx] * len(p) / (rank + 1))
        out[idx] = running
    return out.tolist()


def exact_permutation_p(a: np.ndarray, b: np.ndarray) -> tuple[float, int]:
    pool = np.concatenate([a, b])
    n_a = len(a)
    observed = float(a.mean() - b.mean())
    diffs = []
    for chosen in itertools.combinations(range(len(pool)), n_a):
        mask = np.zeros(len(pool), dtype=bool)
        mask[list(chosen)] = True
        diffs.append(float(pool[mask].mean() - pool[~mask].mean()))
    diffs_arr = np.asarray(diffs)
    p = float((np.abs(diffs_arr) >= abs(observed) - 1e-12).mean())
    return p, len(diffs)


def standardized_effect(a: np.ndarray, b: np.ndarray) -> float:
    if len(a) < 2 or len(b) < 2:
        return np.nan
    pooled_var = ((len(a) - 1) * np.var(a, ddof=1) + (len(b) - 1) * np.var(b, ddof=1)) / (len(a) + len(b) - 2)
    if pooled_var <= 0:
        return np.nan
    return float((np.mean(a) - np.mean(b)) / np.sqrt(pooled_var))


def score_all_methods(expr: pd.DataFrame, gene_sets: dict[str, set[str]]) -> tuple[dict[str, pd.DataFrame], pd.DataFrame]:
    membership_rows = []
    represented: dict[str, list[str]] = {}
    for pathway, genes in gene_sets.items():
        present = sorted(set(expr.index).intersection(genes))
        represented[pathway] = present
        membership_rows.append({
            "pathway": pathway,
            "gene_set_size": len(genes),
            "genes_present": len(present),
            "genes": ";".join(present),
        })

    z = zscore_rows(expr)
    mean_z = pd.DataFrame({p: z.loc[g].mean(axis=0) for p, g in represented.items() if g}).T

    # Within-sample centred ranks; larger expression yields a larger score.
    ranks = expr.rank(axis=0, method="average", pct=True) - 0.5
    rank_score = pd.DataFrame({p: ranks.loc[g].mean(axis=0) for p, g in represented.items() if g}).T

    ss = gp.ssgsea(
        data=expr,
        gene_sets={p: g for p, g in represented.items() if len(g) >= 5},
        outdir=None,
        sample_norm_method="rank",
        min_size=5,
        max_size=500,
        permutation_num=0,
        no_plot=True,
        threads=1,
        seed=SEED,
        verbose=False,
    ).res2d
    ssgsea = ss.pivot(index="Term", columns="Name", values="NES").astype(float)
    ssgsea = ssgsea.loc[[p for p in represented if p in ssgsea.index], expr.columns]
    return {"mean_z": mean_z, "rank_score": rank_score, "ssgsea_nes": ssgsea}, pd.DataFrame(membership_rows)


def read_gse180504() -> tuple[pd.DataFrame, pd.Series, dict[str, object]]:
    path = ROOT / "data/raw/geo/GSE180504_RawCounts_ProcessedDESeq2.txt.gz"
    raw = pd.read_csv(path, sep="\t", compression="gzip")
    raw = raw[raw["Symbol"].notna() & raw["Symbol"].ne("")].copy()
    cols = [c for c in raw.columns if c.startswith("rlog_")]
    symbols = raw["Symbol"].astype(str).str.split("|").str[0].str.upper()
    expr = collapse_by_symbol(raw[cols], symbols)
    expr.columns = [c.replace("rlog_", "").strip() for c in cols]
    # Keep the obese-serum cultures as a distinct, unused context group; the
    # frozen comparison is specifically T2D-serum versus lean-serum (2 vs 2).
    labels = pd.Series([c.split("_", 1)[0] for c in expr.columns], index=expr.columns)
    return expr, labels, {"source": "GSE180504", "role": "cell_model", "group_sizes": labels.value_counts().to_dict()}


def read_gse56815() -> tuple[pd.DataFrame, pd.Series, pd.DataFrame, dict[str, object]]:
    matrix_path = ROOT / "data/raw/geo/GSE56815_series_matrix.txt.gz"
    platform_path = ROOT / "data/metadata/GPL96.annot.gz"
    with gzip.open(matrix_path, "rt", encoding="utf-8") as handle:
        lines = handle.readlines()
    sample_ids: list[str] = []
    bmd: list[str] = []
    menopause: list[str] = []
    for line in lines:
        if line.startswith("!Sample_geo_accession"):
            sample_ids = next(csv.reader([line.rstrip("\n")], delimiter="\t"))[1:]
        elif line.startswith("!Sample_characteristics_ch1") and "bone mineral density:" in line:
            values = next(csv.reader([line.rstrip("\n")], delimiter="\t"))[1:]
            bmd = [v.split(":", 1)[1].strip().lower().replace(" ", "_") for v in values]
        elif line.startswith("!Sample_characteristics_ch1") and "state:" in line:
            values = next(csv.reader([line.rstrip("\n")], delimiter="\t"))[1:]
            menopause = [v.split(":", 1)[1].strip().lower() for v in values]
    begin = lines.index("!series_matrix_table_begin\n") + 1
    end = lines.index("!series_matrix_table_end\n")
    matrix = pd.read_csv(io.StringIO("".join(lines[begin:end])), sep="\t", quotechar='"').set_index("ID_REF")
    with gzip.open(platform_path, "rt", encoding="utf-8", errors="replace") as handle:
        p_lines = handle.readlines()
    p_begin = p_lines.index("!platform_table_begin\n") + 1
    p_end = next(i for i in range(p_begin, len(p_lines)) if p_lines[i].startswith("!platform_table_end"))
    annot = pd.read_csv(io.StringIO("".join(p_lines[p_begin:p_end])), sep="\t", dtype=str)
    mapping = annot.set_index("ID")["Gene symbol"].fillna("").to_dict()
    symbols = matrix.index.to_series().map(mapping).fillna("").astype(str).str.split("///").str[0].str.upper()
    expr = collapse_by_symbol(matrix, symbols)
    metadata = pd.DataFrame({"sample": sample_ids, "bmd": bmd, "menopause": menopause})
    labels = metadata.set_index("sample")["bmd"].reindex(expr.columns)
    return expr, labels, metadata, {
        "source": "GSE56815",
        "role": "bone_proxy",
        "group_sizes": labels.value_counts().to_dict(),
        "menopause": metadata["menopause"].value_counts().to_dict(),
    }


def compare_unadjusted(source: str, method: str, scores: pd.DataFrame, labels: pd.Series, a_name: str, b_name: str, contrast: str) -> list[dict[str, object]]:
    rows = []
    for pathway in scores.index:
        a_cols = labels[labels.eq(a_name)].index.intersection(scores.columns)
        b_cols = labels[labels.eq(b_name)].index.intersection(scores.columns)
        a = scores.loc[pathway, a_cols].astype(float).to_numpy()
        b = scores.loc[pathway, b_cols].astype(float).to_numpy()
        p, permutations = exact_permutation_p(a, b)
        effect = float(a.mean() - b.mean())
        rows.append({
            "source": source,
            "evidence_tier": {"direct_DOP": "direct_human_bulk_discovery", "GSE156061": "proxy_diabetes", "GSE62402": "proxy_bone", "GSE180504": "cell_model"}[source],
            "contrast": contrast,
            "method": method,
            "pathway": pathway,
            "group_a": a_name,
            "group_b": b_name,
            "n_a": len(a),
            "n_b": len(b),
            "effect_a_minus_b": effect,
            "standardized_effect": standardized_effect(a, b),
            "p_value": p,
            "test": "exact_two_sided_permutation",
            "permutations_enumerated": permutations,
            "direction_sign": int(np.sign(effect)),
        })
    return rows


def compare_gse56815(method: str, scores: pd.DataFrame, metadata: pd.DataFrame) -> list[dict[str, object]]:
    rows = []
    for pathway in scores.index:
        frame = pd.DataFrame({"sample": scores.columns, "score": scores.loc[pathway].astype(float).to_numpy()}).merge(metadata, on="sample", validate="one_to_one")
        frame["low_bmd"] = frame["bmd"].eq("low_bmd").astype(int)
        frame["postmenopausal"] = frame["menopause"].eq("postmenopausal").astype(int)
        X = sm.add_constant(frame[["low_bmd", "postmenopausal"]])
        fit = sm.OLS(frame["score"], X).fit(cov_type="HC3")
        ci = fit.conf_int().loc["low_bmd"]
        effect = float(fit.params["low_bmd"])
        rows.append({
            "source": "GSE56815",
            "evidence_tier": "proxy_bone",
            "contrast": "Low_BMD_vs_High_BMD_adjusted_for_menopause",
            "method": method,
            "pathway": pathway,
            "group_a": "low_bmd",
            "group_b": "high_bmd",
            "n_a": int(frame["low_bmd"].sum()),
            "n_b": int((1 - frame["low_bmd"]).sum()),
            "effect_a_minus_b": effect,
            "standardized_effect": np.nan,
            "ci_low": float(ci.iloc[0]),
            "ci_high": float(ci.iloc[1]),
            "p_value": float(fit.pvalues["low_bmd"]),
            "test": "OLS_HC3_adjusted_for_menopause",
            "permutations_enumerated": np.nan,
            "direction_sign": int(np.sign(effect)),
        })
    return rows


def add_multiplicity(table: pd.DataFrame) -> pd.DataFrame:
    table = table.copy()
    table["bh_q_within_six_pathways"] = np.nan
    table["bh_q_global_18_pathway_method_tests"] = np.nan
    for _, idx in table.groupby(["source", "contrast", "method"]).groups.items():
        table.loc[idx, "bh_q_within_six_pathways"] = bh_adjust(table.loc[idx, "p_value"].tolist())
    for _, idx in table.groupby(["source", "contrast"]).groups.items():
        table.loc[idx, "bh_q_global_18_pathway_method_tests"] = bh_adjust(table.loc[idx, "p_value"].tolist())
    return table


def random_set_calibration(expr: pd.DataFrame, labels: pd.Series, gene_sets: dict[str, set[str]], n_random: int = 10000) -> pd.DataFrame:
    rng = np.random.default_rng(SEED)
    z = zscore_rows(expr).dropna(how="all")
    means = expr.loc[z.index].mean(axis=1)
    # Duplicated quantile edges are handled by rank-derived deciles.
    decile = pd.qcut(means.rank(method="first"), 10, labels=False)
    pools = {d: np.flatnonzero(decile.to_numpy() == d) for d in range(10)}
    contrasts = [("DMOP", "T2D", "DMOP_vs_T2D"), ("DMOP", "Normal", "DMOP_vs_Normal")]
    rows = []
    for a_name, b_name, contrast in contrasts:
        gene_effect = z.loc[:, labels.eq(a_name)].mean(axis=1) - z.loc[:, labels.eq(b_name)].mean(axis=1)
        effect_values = gene_effect.to_numpy()
        for pathway, genes in gene_sets.items():
            present = sorted(set(z.index).intersection(genes))
            observed = float(gene_effect.loc[present].mean())
            counts = decile.loc[present].value_counts().to_dict()
            null = np.empty(n_random, dtype=float)
            for i in range(n_random):
                sampled_parts = []
                for d, n in counts.items():
                    pool = pools[int(d)]
                    sampled_parts.append(rng.choice(pool, size=int(n), replace=False))
                chosen = np.concatenate(sampled_parts)
                null[i] = effect_values[chosen].mean()
            empirical_p = float((1 + np.sum(np.abs(null) >= abs(observed))) / (n_random + 1))
            rows.append({
                "contrast": contrast,
                "pathway": pathway,
                "genes_present": len(present),
                "observed_mean_z_effect": observed,
                "matched_random_sets": n_random,
                "empirical_two_sided_p": empirical_p,
                "null_mean": float(null.mean()),
                "null_sd": float(null.std(ddof=1)),
                "seed": SEED,
            })
    out = pd.DataFrame(rows)
    out["bh_q_across_six_pathways"] = np.nan
    for _, idx in out.groupby("contrast").groups.items():
        out.loc[idx, "bh_q_across_six_pathways"] = bh_adjust(out.loc[idx, "empirical_two_sided_p"].tolist())
    return out


def dataset_qc(expr: pd.DataFrame, labels: pd.Series) -> tuple[pd.DataFrame, pd.DataFrame]:
    corr = expr.corr(method="pearson")
    corr.index.name = "sample"
    x = expr.T.astype(float)
    x = x.loc[:, x.std(axis=0, ddof=0).gt(0)]
    x = x.sub(x.mean(axis=0), axis=1)
    u, s, _ = np.linalg.svd(x.to_numpy(), full_matrices=False)
    pcs = pd.DataFrame({"sample": x.index, "group": labels.reindex(x.index).to_numpy(), "PC1": u[:, 0] * s[0], "PC2": u[:, 1] * s[1]})
    return corr, pcs


def main() -> None:
    gene_sets = load_kegg_sets()
    g568_expr, g568_labels, g568_meta, g568_info = read_gse56815()
    datasets: dict[str, tuple[pd.DataFrame, pd.Series, dict[str, object]]] = {
        "direct_DOP": read_direct_dop(),
        "GSE156061": read_gse156061(),
        "GSE62402": read_gse62402(),
        "GSE180504": read_gse180504(),
        "GSE56815": (g568_expr, g568_labels, g568_info),
    }
    specs = {
        "direct_DOP": [("DMOP", "T2D", "DMOP_vs_T2D"), ("DMOP", "Normal", "DMOP_vs_Normal"), ("T2D", "Normal", "T2D_vs_Normal")],
        "GSE156061": [("T2D", "Control", "T2D_vs_Control")],
        "GSE62402": [("Low_BMD", "High_BMD", "Low_BMD_vs_High_BMD")],
        "GSE180504": [("T2D", "Lean", "T2D_serum_vs_Lean_serum")],
    }
    all_rows: list[dict[str, object]] = []
    memberships = []
    qc: dict[str, object] = {}
    for source, (expr, labels, info) in datasets.items():
        scores_by_method, membership = score_all_methods(expr, gene_sets)
        membership.insert(0, "source", source)
        memberships.append(membership)
        corr, pcs = dataset_qc(expr, labels)
        corr.to_csv(OUT / f"{source}_sample_correlation.csv")
        pcs.to_csv(OUT / f"{source}_pca_coordinates.csv", index=False)
        for method, scores in scores_by_method.items():
            scores.to_csv(OUT / f"{source}_{method}_pathway_scores.csv")
            if source == "GSE56815":
                all_rows.extend(compare_gse56815(method, scores, g568_meta))
            else:
                for a, b, contrast in specs[source]:
                    all_rows.extend(compare_unadjusted(source, method, scores, labels, a, b, contrast))
        qc[source] = {
            **info,
            "genes_after_collapse": int(expr.shape[0]),
            "samples": int(expr.shape[1]),
            "missing_values": int(expr.isna().sum().sum()),
            "sample_exclusions": 0,
            "methods": list(scores_by_method),
        }

    stats = add_multiplicity(pd.DataFrame(all_rows))
    stats.to_csv(OUT / "bulk_multimethod_statistics.csv", index=False)
    pd.concat(memberships, ignore_index=True).to_csv(OUT / "bulk_pathway_membership.csv", index=False)
    direct_expr, direct_labels, _ = datasets["direct_DOP"]
    random_cal = random_set_calibration(direct_expr, direct_labels, gene_sets)
    random_cal.to_csv(OUT / "direct_DOP_matched_random_set_calibration.csv", index=False)
    g568_meta.to_csv(OUT / "GSE56815_sample_metadata.csv", index=False)
    versions = {
        "python": sys.version,
        "platform": platform.platform(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "scipy": scipy.__version__,
        "statsmodels": statsmodels.__version__,
        "gseapy": gp.__version__,
        "seed": SEED,
        "plan_sha256": "8cf1ef2dcb6baa02062b6a1d5c3e6ea30c572467c30be1be0df4e717a6365249",
        "interpretation_boundary": "proxy, cell-model and atlas layers are not direct DOP replication",
    }
    (OUT / "analysis_environment.json").write_text(json.dumps(versions, indent=2) + "\n", encoding="utf-8")
    (OUT / "bulk_data_qc.json").write_text(json.dumps(qc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"output": str(OUT), "statistics_rows": len(stats), "random_calibration_rows": len(random_cal), "datasets": list(datasets)}, indent=2))


if __name__ == "__main__":
    main()
