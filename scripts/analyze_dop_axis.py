#!/usr/bin/env python3
"""First-pass, pre-specified endocrine-bone axis reanalysis.

This script is deliberately limited to pathway-level descriptive activity and
cross-cohort direction checks. It does not fit a diagnostic model, infer
causality, or select hub genes.
"""

from __future__ import annotations

import json
import re
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
META = ROOT / "data" / "metadata"
OUT = ROOT / "results" / "run_99ed0df5bd7b4845"
OUT.mkdir(parents=True, exist_ok=True)


def load_kegg_sets() -> dict[str, set[str]]:
    sets: dict[str, set[str]] = {}
    for path in sorted((META / "kegg").glob("*.txt")):
        name = path.stem.rsplit("_hsa", 1)[0]
        genes: set[str] = set()
        in_gene_section = False
        for raw_line in path.read_text(errors="replace").splitlines():
            if raw_line.startswith("GENE"):
                in_gene_section = True
            elif in_gene_section and raw_line and not raw_line.startswith(" "):
                break
            if in_gene_section:
                match = re.match(r"^\s*\d+\s+([^;\s]+);", raw_line)
                if match:
                    symbol = match.group(1).upper()
                    if re.fullmatch(r"[A-Z0-9][A-Z0-9-]*", symbol):
                        genes.add(symbol)
        sets[name] = genes
    return sets


def collapse_by_symbol(expr: pd.DataFrame, symbols: pd.Series) -> pd.DataFrame:
    symbols = symbols.astype(str).str.strip().str.upper()
    valid = symbols.notna() & symbols.ne("") & symbols.ne("-") & symbols.ne("NAN")
    out = expr.loc[valid].copy()
    out.index = symbols.loc[valid].to_numpy()
    out = out.apply(pd.to_numeric, errors="coerce")
    out = out.replace([np.inf, -np.inf], np.nan).dropna(how="all")
    return out.groupby(level=0, sort=True).median()


def zscore_rows(expr: pd.DataFrame) -> pd.DataFrame:
    mean = expr.mean(axis=1)
    sd = expr.std(axis=1, ddof=0).replace(0, np.nan)
    return expr.sub(mean, axis=0).div(sd, axis=0)


def pathway_scores(expr: pd.DataFrame, gene_sets: dict[str, set[str]]) -> tuple[pd.DataFrame, pd.DataFrame]:
    z = zscore_rows(expr)
    scores: dict[str, pd.Series] = {}
    membership: list[dict[str, object]] = []
    for name, genes in gene_sets.items():
        present = sorted(set(z.index).intersection(genes))
        membership.append({"pathway": name, "gene_set_size": len(genes), "genes_present": len(present), "genes": ";".join(present)})
        scores[name] = z.loc[present].mean(axis=0) if present else pd.Series(np.nan, index=z.columns)
    return pd.DataFrame(scores).T, pd.DataFrame(membership)


def compare_scores(
    source: str,
    scores: pd.DataFrame,
    labels: pd.Series,
    group_a: str,
    group_b: str,
    comparison: str,
) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for pathway in scores.index:
        a = scores.loc[pathway, labels[labels == group_a].index].dropna()
        b = scores.loc[pathway, labels[labels == group_b].index].dropna()
        effect = float(a.mean() - b.mean()) if len(a) and len(b) else np.nan
        pooled = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / max(len(a) + len(b) - 2, 1)) if len(a) > 1 and len(b) > 1 else np.nan
        rows.append({
            "source": source,
            "comparison": comparison,
            "pathway": pathway,
            "group_a": group_a,
            "group_b": group_b,
            "n_a": int(len(a)),
            "n_b": int(len(b)),
            "mean_a": float(a.mean()) if len(a) else np.nan,
            "mean_b": float(b.mean()) if len(b) else np.nan,
            "effect_a_minus_b": effect,
            "standardized_effect": float(effect / pooled) if pooled and np.isfinite(pooled) else np.nan,
            "direction_sign": int(np.sign(effect)) if np.isfinite(effect) else 0,
        })
    return pd.DataFrame(rows)


def read_direct_dop() -> tuple[pd.DataFrame, pd.Series, dict[str, object]]:
    path = RAW / "direct_dop" / "41598_2025_89235_MOESM2_ESM.csv"
    raw = pd.read_csv(path)
    sample_columns = list(raw.columns[1:-1])
    expr = raw[sample_columns].copy()
    expr.columns = [f"{group}_{i}" for group in ("Normal", "T2D", "DMOP") for i in range(1, 4)]
    labels = pd.Series(["Normal"] * 3 + ["T2D"] * 3 + ["DMOP"] * 3, index=expr.columns)
    expr = collapse_by_symbol(expr, raw["genename"])
    expr = np.log2(expr.clip(lower=0) + 1)
    return expr, labels, {"source": "direct_DOP_supplement", "group_sizes": labels.value_counts().to_dict(), "data_type": "supplementary RNA-seq expression CSV"}


def read_gse156061() -> tuple[pd.DataFrame, pd.Series, dict[str, object]]:
    path = RAW / "geo" / "GSE156061_raw_counts.txt.gz"
    raw = pd.read_csv(path, sep="\t")
    sample_columns = list(raw.columns[1:])
    expr = raw[sample_columns].copy()
    expr.columns = [f"Control_{i}" for i in range(1, 6)] + [f"T2D_{i}" for i in range(1, 6)]
    labels = pd.Series(["Control"] * 5 + ["T2D"] * 5, index=expr.columns)
    expr = collapse_by_symbol(expr, raw["Symbol"])
    expr = np.log2(expr.clip(lower=0) + 1)
    return expr, labels, {"source": "GSE156061", "group_sizes": labels.value_counts().to_dict(), "data_type": "GEO supplementary raw-count file as supplied"}


def platform_probe_to_symbol() -> dict[str, str]:
    path = META / "GPL5175_full.txt"
    lines = path.read_text(errors="replace").splitlines()
    start = next(i for i, line in enumerate(lines) if line == "!platform_table_begin") + 1
    end = next((i for i, line in enumerate(lines[start:], start) if line == "!platform_table_end"), len(lines))
    table = pd.read_csv(StringIO("\n".join(lines[start:end])), sep="\t", dtype=str)
    mapping: dict[str, str] = {}
    for _, row in table.iterrows():
        assignment = str(row.get("gene_assignment", ""))
        symbols = re.findall(r"//\s*([A-Za-z0-9][A-Za-z0-9-]*)\s*//", assignment)
        valid = [s.upper() for s in symbols if re.fullmatch(r"[A-Za-z][A-Za-z0-9-]*", s)]
        if valid:
            mapping[str(row["ID"])] = valid[0]
    return mapping


def read_gse62402() -> tuple[pd.DataFrame, pd.Series, dict[str, object]]:
    path = RAW / "geo" / "GSE62402_log2_RMA_with_foldchange.txt.gz"
    raw = pd.read_csv(path, sep="\t")
    sample_columns = [c for c in raw.columns if c.startswith("ams_")]
    expr = raw[sample_columns].copy()
    expr.columns = [c.replace("ams_", "") for c in sample_columns]
    labels = pd.Series(["Low_BMD" if c.startswith("D") else "High_BMD" for c in expr.columns], index=expr.columns)
    mapping = platform_probe_to_symbol()
    symbols = raw["ID_REF"].astype(str).map(mapping)
    expr = collapse_by_symbol(expr, symbols)
    return expr, labels, {"source": "GSE62402", "group_sizes": labels.value_counts().to_dict(), "data_type": "GEO processed log2 RMA signal", "platform": "GPL5175", "low_bmd_mapping": "ams_D samples mapped to low BMD from official GSM metadata"}


def main() -> None:
    gene_sets = load_kegg_sets()
    datasets = {
        "direct_DOP": read_direct_dop(),
        "GSE156061": read_gse156061(),
        "GSE62402": read_gse62402(),
    }
    all_membership: list[pd.DataFrame] = []
    all_scores: list[pd.DataFrame] = []
    comparisons: list[pd.DataFrame] = []
    qc: dict[str, object] = {"gene_sets": {k: len(v) for k, v in gene_sets.items()}, "datasets": {}}

    for source, (expr, labels, meta) in datasets.items():
        scores, membership = pathway_scores(expr, gene_sets)
        scores.to_csv(OUT / f"{source}_pathway_scores.csv")
        membership.insert(0, "source", source)
        all_membership.append(membership)
        score_out = scores.copy()
        score_out.insert(0, "source", source)
        score_out.insert(1, "sample", score_out.index)
        # The above is intentionally not used as the sample table; save a tidy copy below.
        tidy_scores = scores.T.reset_index(names="sample").melt(id_vars="sample", var_name="pathway", value_name="activity_z")
        tidy_scores.insert(0, "source", source)
        all_scores.append(tidy_scores)
        qc["datasets"][source] = {
            **meta,
            "genes_after_symbol_collapse": int(expr.shape[0]),
            "samples": int(expr.shape[1]),
            "pathway_gene_counts": {row.pathway: int(row.genes_present) for row in membership.itertuples()},
        }
        if source == "direct_DOP":
            comparisons.append(compare_scores(source, scores, labels, "DMOP", "Normal", "DMOP_vs_Normal"))
            comparisons.append(compare_scores(source, scores, labels, "DMOP", "T2D", "DMOP_vs_T2D"))
        elif source == "GSE156061":
            comparisons.append(compare_scores(source, scores, labels, "T2D", "Control", "T2D_vs_Control"))
        elif source == "GSE62402":
            comparisons.append(compare_scores(source, scores, labels, "Low_BMD", "High_BMD", "Low_BMD_vs_High_BMD"))

    membership_all = pd.concat(all_membership, ignore_index=True)
    score_all = pd.concat(all_scores, ignore_index=True)
    comp_all = pd.concat(comparisons, ignore_index=True)
    comp_all["direct_DOP_sign"] = comp_all["pathway"].map(
        comp_all.loc[comp_all["comparison"] == "DMOP_vs_Normal"].set_index("pathway")["direction_sign"]
    )
    comp_all["direction_concordant_with_direct_DOP"] = np.where(
        comp_all["comparison"] == "DMOP_vs_Normal", True,
        (comp_all["direct_DOP_sign"].fillna(0) != 0) & (comp_all["direction_sign"] == comp_all["direct_DOP_sign"]),
    )
    membership_all.to_csv(OUT / "gene_set_membership.csv", index=False)
    score_all.to_csv(OUT / "pathway_activity_scores_tidy.csv", index=False)
    comp_all.to_csv(OUT / "cross_cohort_direction.csv", index=False)
    (OUT / "data_qc.json").write_text(json.dumps(qc, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"output_dir": str(OUT), "datasets": list(datasets), "pathways": list(gene_sets), "comparison_rows": len(comp_all)}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
