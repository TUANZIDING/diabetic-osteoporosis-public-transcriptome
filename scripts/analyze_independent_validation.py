#!/usr/bin/env python3
"""Analyse independent public validation layers without relabelling them as direct DOP.

Layers:
  - GSE180504: human BM-MSC osteogenic cultures exposed to lean or T2D serum.
  - GSE56815: 80 female blood-monocyte samples with high or low hip BMD.

Both are orthogonal public validation layers, not direct DOP cohorts.
"""

from __future__ import annotations

import csv
import gzip
import itertools
import io
import json
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import t as student_t


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "run_99ed0df5bd7b4845"
GENESETS = RESULTS / "gene_set_membership.csv"


def load_gene_sets() -> dict[str, set[str]]:
    df = pd.read_csv(GENESETS)
    df = df[df["source"].eq("direct_DOP")]
    return {
        row["pathway"]: set(str(row["genes"]).split(";"))
        for _, row in df.iterrows()
    }


def score_expression(expr: pd.DataFrame, gene_sets: dict[str, set[str]]) -> pd.DataFrame:
    """Collapse genes, z-score within dataset, and calculate mean gene-set scores."""
    expr = expr.apply(pd.to_numeric, errors="coerce")
    expr = expr.groupby(expr.index).median()
    z = expr.sub(expr.mean(axis=1), axis=0).div(expr.std(axis=1, ddof=0).replace(0, np.nan), axis=0)
    rows = []
    for pathway, genes in gene_sets.items():
        present = sorted(genes.intersection(z.index))
        if not present:
            continue
        for sample, value in z.loc[present].mean(axis=0).items():
            rows.append({"pathway": pathway, "sample": sample, "activity_z": float(value), "genes_present": len(present)})
    return pd.DataFrame(rows)


def parse_gse180504(gene_sets: dict[str, set[str]]) -> tuple[pd.DataFrame, dict[str, object]]:
    path = ROOT / "data/raw/geo/GSE180504_RawCounts_ProcessedDESeq2.txt.gz"
    df = pd.read_csv(path, sep="\t", compression="gzip")
    df = df[df["Symbol"].notna() & df["Symbol"].ne("")].copy()
    expr_cols = [c for c in df.columns if c.startswith("rlog_")]
    df["Symbol"] = df["Symbol"].astype(str).str.split("|").str[0].str.upper()
    expr = df.set_index("Symbol")[expr_cols].rename(columns=lambda x: x.replace("rlog_", "").strip())
    tidy = score_expression(expr, gene_sets)
    meta = {"source": "GSE180504", "role": "orthogonal_diabetic_bone_cell_context", "groups": {"Lean": 2, "T2D": 2}, "expression_columns": expr_cols}
    return tidy, meta


def parse_gse56815(gene_sets: dict[str, set[str]]) -> tuple[pd.DataFrame, dict[str, object]]:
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
    table_text = "".join(lines[begin:end])
    matrix = pd.read_csv(io.StringIO(table_text), sep="\t", quotechar='"')
    matrix = matrix.set_index("ID_REF")

    with gzip.open(platform_path, "rt", encoding="utf-8", errors="replace") as handle:
        platform_lines = handle.readlines()
    p_begin = platform_lines.index("!platform_table_begin\n") + 1
    p_end = next(i for i in range(p_begin, len(platform_lines)) if platform_lines[i].startswith("!platform_table_end"))
    annot = pd.read_csv(io.StringIO("".join(platform_lines[p_begin:p_end])), sep="\t", dtype=str)
    symbol_map = annot.set_index("ID")["Gene symbol"].fillna("").to_dict()
    matrix["SYMBOL"] = matrix.index.to_series().map(symbol_map).fillna("").astype(str).str.split("///").str[0].str.upper()
    matrix = matrix[matrix["SYMBOL"].ne("") & matrix["SYMBOL"].ne("---")]
    expr = matrix.drop(columns=["SYMBOL"]).groupby(matrix["SYMBOL"]).median()
    tidy = score_expression(expr, gene_sets)
    metadata = pd.DataFrame({"sample": sample_ids, "bmd": bmd, "menopause": menopause})
    metadata.to_csv(RESULTS / "GSE56815_sample_metadata.csv", index=False)
    meta = {
        "source": "GSE56815",
        "role": "orthogonal_low_BMD_validation",
        "groups": metadata["bmd"].value_counts().to_dict(),
        "menopause": metadata["menopause"].value_counts().to_dict(),
        "platform": "GPL96",
        "annotation": "GPL96.annot.gz; first valid Gene symbol assignment",
    }
    return tidy, meta


def exact_permutation_p(a: np.ndarray, b: np.ndarray) -> float:
    pool = np.concatenate([a, b])
    n_a = len(a)
    observed = float(a.mean() - b.mean())
    diffs = []
    for chosen in itertools.combinations(range(len(pool)), n_a):
        mask = np.zeros(len(pool), dtype=bool)
        mask[list(chosen)] = True
        diffs.append(float(pool[mask].mean() - pool[~mask].mean()))
    return float((np.abs(np.asarray(diffs)) >= abs(observed) - 1e-12).mean())


def bootstrap_ci(a: np.ndarray, b: np.ndarray, seed: int, n_boot: int = 20000) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    ai = rng.integers(0, len(a), size=(n_boot, len(a)))
    bi = rng.integers(0, len(b), size=(n_boot, len(b)))
    diff = a[ai].mean(axis=1) - b[bi].mean(axis=1)
    return float(np.quantile(diff, 0.025)), float(np.quantile(diff, 0.975))


def adjusted_low_bmd_effect(pathway_df: pd.DataFrame, metadata: pd.DataFrame) -> tuple[float, float, float, float]:
    joined = pathway_df.merge(metadata, on="sample", validate="many_to_one")
    joined["low_bmd"] = joined["bmd"].eq("low_bmd").astype(int)
    joined["postmenopausal"] = joined["menopause"].eq("postmenopausal").astype(int)
    X = sm.add_constant(joined[["low_bmd", "postmenopausal"]])
    fit = sm.OLS(joined["activity_z"], X).fit()
    return float(fit.params["low_bmd"]), float(fit.pvalues["low_bmd"]), float(fit.conf_int().loc["low_bmd", 0]), float(fit.conf_int().loc["low_bmd", 1])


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


def main() -> None:
    gene_sets = load_gene_sets()
    g180, meta180 = parse_gse180504(gene_sets)
    g568, meta568 = parse_gse56815(gene_sets)
    g180.to_csv(RESULTS / "GSE180504_pathway_scores.csv", index=False)
    g568.to_csv(RESULTS / "GSE56815_pathway_scores.csv", index=False)

    rows: list[dict[str, object]] = []
    p_values: list[float] = []
    local: list[dict[str, object]] = []
    for pathway in sorted(g180["pathway"].unique()):
        sub = g180[g180["pathway"].eq(pathway)]
        a = sub.loc[sub["sample"].str.startswith("T2D"), "activity_z"].to_numpy()
        b = sub.loc[sub["sample"].str.startswith("Lean"), "activity_z"].to_numpy()
        p = exact_permutation_p(a, b)
        lo, hi = bootstrap_ci(a, b, seed=20260801)
        local.append({"source": "GSE180504", "contrast": "T2D_serum_vs_Lean_serum", "pathway": pathway, "n_a": len(a), "n_b": len(b), "effect_a_minus_b": float(a.mean()-b.mean()), "ci_low": lo, "ci_high": hi, "ci_method": "percentile bootstrap", "p_value": p, "test": "exact two-sided permutation"})
        p_values.append(p)
    for row, q in zip(local, bh_adjust(p_values)):
        row["bh_q_across_six_pathways"] = q
        rows.append(row)

    p_values = []
    local = []
    # Re-read metadata from the stored audit file to keep score/statistics joins explicit.
    metadata = pd.read_csv(RESULTS / "GSE56815_sample_metadata.csv")
    for pathway in sorted(g568["pathway"].unique()):
        sub = g568[g568["pathway"].eq(pathway)]
        effect, p, low, high = adjusted_low_bmd_effect(sub, metadata)
        local.append({"source": "GSE56815", "contrast": "Low_BMD_vs_High_BMD_adjusted_for_menopause", "pathway": pathway, "n_a": int((metadata.bmd == "low_bmd").sum()), "n_b": int((metadata.bmd == "high_bmd").sum()), "effect_a_minus_b": effect, "ci_low": low, "ci_high": high, "ci_method": "model-based 95% confidence interval", "p_value": p, "test": "OLS coefficient with menopausal-status covariate"})
        p_values.append(p)
    for row, q in zip(local, bh_adjust(p_values)):
        row["bh_q_across_six_pathways"] = q
        rows.append(row)

    validation = pd.DataFrame(rows)
    validation.to_csv(RESULTS / "independent_validation_statistics.csv", index=False)
    direct = pd.read_csv(RESULTS / "robustness_statistics.csv")
    direct = direct[direct["contrast"].eq("DMOP_vs_Normal")][["pathway", "effect_a_minus_b"]].rename(columns={"effect_a_minus_b": "direct_DOP_effect"})
    effects = validation.pivot(index="pathway", columns="source", values="effect_a_minus_b").reset_index().merge(direct, on="pathway", how="inner")
    corr_rows = []
    for source in ["GSE180504", "GSE56815"]:
        from scipy.stats import spearmanr
        rho, p = spearmanr(effects["direct_DOP_effect"], effects[source])
        corr_rows.append({"reference_contrast": "DMOP_vs_Normal", "validation_source": source, "n_pathways": len(effects), "spearman_rho": float(rho), "spearman_p_exploratory": float(p)})
    pd.DataFrame(corr_rows).to_csv(RESULTS / "independent_validation_effect_correlations.csv", index=False)
    (RESULTS / "independent_validation_manifest.json").write_text(json.dumps({"datasets": [meta180, meta568], "scope": "orthogonal public validation; neither dataset is direct DOP validation", "analysis": "within-dataset pathway z-score; exact permutation/bootstrap for GSE180504; menopause-adjusted OLS for GSE56815"}, indent=2) + "\n")
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
