#!/usr/bin/env python3
"""Coarse marker-assisted localization of pre-specified pathways in GSE169396.

The output is a reference-atlas localization, not disease validation. Cell
labels are marker-assisted and intentionally reported as coarse categories.
"""

from __future__ import annotations

import gzip
import json
import re
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import io, sparse


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "geo"
META = ROOT / "data" / "metadata"
OUT = ROOT / "results" / "run_99ed0df5bd7b4845"
OUT.mkdir(parents=True, exist_ok=True)

SAMPLES = [("GSM5201883", "S1"), ("GSM5201884", "S2"), ("GSM5201885", "S3"), ("GSM5201886", "S4")]

MARKERS = {
    "osteoblastic_stromal": {"COL1A1", "COL1A2", "DCN", "LUM", "SP7", "RUNX2", "ALPL", "BGLAP", "IBSP"},
    "osteoclast_monocyte": {"LST1", "TYROBP", "CTSS", "FCER1G", "SPI1", "ACP5", "CTSK", "TNFRSF11A"},
    "endothelial": {"EMCN", "PECAM1", "VWF", "KDR", "CLDN5", "ENG"},
    "T_cell": {"CD3D", "CD3E", "TRBC1", "TRBC2", "IL7R", "LTB"},
    "B_cell": {"CD79A", "MS4A1", "CD37", "CD74", "HLA-DRA", "CD79B"},
    "NK_cell": {"NKG7", "GNLY", "GZMB", "KLRD1", "TRBC1"},
    "chondrocyte": {"SOX9", "COL2A1", "ACAN", "COMP", "MATN3"},
}


def load_kegg_sets() -> dict[str, set[str]]:
    sets: dict[str, set[str]] = {}
    for path in sorted((META / "kegg").glob("*.txt")):
        name = path.stem.rsplit("_hsa", 1)[0]
        genes: set[str] = set()
        in_gene_section = False
        for line in path.read_text(errors="replace").splitlines():
            if line.startswith("GENE"):
                in_gene_section = True
            elif in_gene_section and line and not line.startswith(" "):
                break
            if in_gene_section:
                m = re.match(r"^\s*\d+\s+([^;\s]+);", line)
                if m:
                    gene = m.group(1).upper()
                    if re.fullmatch(r"[A-Z0-9][A-Z0-9-]*", gene):
                        genes.add(gene)
        sets[name] = genes
    return sets


def read_sample(gsm: str, sample: str) -> tuple[sparse.csc_matrix, list[str], list[str]]:
    matrix_path = RAW / f"{gsm}_{sample}_matrix.mtx.gz"
    features_path = RAW / f"{gsm}_{sample}_features.tsv.gz"
    barcodes_path = RAW / f"{gsm}_{sample}_barcodes.tsv.gz"
    if not matrix_path.exists():
        raise FileNotFoundError(matrix_path)
    with gzip.open(matrix_path, "rb") as handle:
        matrix = io.mmread(handle).tocsr()
    features = pd.read_csv(features_path, sep="\t", header=None, compression="gzip", dtype=str)
    genes = features.iloc[:, 1].fillna(features.iloc[:, 0]).str.upper().tolist()
    barcodes = pd.read_csv(barcodes_path, sep="\t", header=None, compression="gzip", dtype=str).iloc[:, 0].tolist()
    if matrix.shape != (len(genes), len(barcodes)):
        raise ValueError(f"shape mismatch for {gsm}: {matrix.shape} vs {len(genes)}x{len(barcodes)}")
    return matrix.tocsc(), genes, barcodes


def main() -> None:
    available_samples = []
    missing_samples = []
    for gsm, sample in SAMPLES:
        matrix_path = RAW / f"{gsm}_{sample}_matrix.mtx.gz"
        if matrix_path.exists() and subprocess.run(["gzip", "-t", str(matrix_path)], capture_output=True).returncode == 0:
            available_samples.append((gsm, sample))
        else:
            missing_samples.append((gsm, sample))
    if not available_samples:
        raise RuntimeError("no integrity-verified GSE169396 matrices are available")
    matrices: list[sparse.csc_matrix] = []
    genes_ref: list[str] | None = None
    all_barcodes: list[str] = []
    sample_labels: list[str] = []
    per_sample_qc: dict[str, dict[str, int]] = {}
    for gsm, sample in available_samples:
        matrix, genes, barcodes = read_sample(gsm, sample)
        if genes_ref is None:
            genes_ref = genes
        elif genes != genes_ref:
            raise ValueError(f"feature order differs for {gsm}")
        matrices.append(matrix)
        all_barcodes.extend([f"{sample}:{b}" for b in barcodes])
        sample_labels.extend([sample] * len(barcodes))
        totals = np.asarray(matrix.sum(axis=0)).ravel()
        detected = np.asarray((matrix > 0).sum(axis=0)).ravel()
        per_sample_qc[sample] = {"cells": len(barcodes), "median_counts": int(np.median(totals)), "median_detected_genes": int(np.median(detected))}

    if genes_ref is None:
        raise RuntimeError("no matrices loaded")
    matrix = sparse.hstack(matrices, format="csc")
    genes = np.asarray(genes_ref)
    totals = np.asarray(matrix.sum(axis=0)).ravel()
    detected = np.asarray((matrix > 0).sum(axis=0)).ravel()
    mt_rows = np.flatnonzero(np.char.startswith(genes.astype(str), "MT-"))
    mt_counts = np.asarray(matrix[mt_rows].sum(axis=0)).ravel() if len(mt_rows) else np.zeros(matrix.shape[1])
    mt_fraction = mt_counts / np.maximum(totals, 1)
    keep = (totals >= 500) & (detected >= 200) & (mt_fraction <= 0.2)
    matrix = matrix[:, keep]
    totals = totals[keep]
    kept_barcodes = np.asarray(all_barcodes)[keep]
    kept_samples = np.asarray(sample_labels)[keep]
    norm = matrix.multiply(10000 / np.maximum(totals, 1)).tocsr()
    norm.data = np.log1p(norm.data)
    gene_to_row: dict[str, int] = {}
    for idx, gene in enumerate(genes):
        gene_to_row.setdefault(str(gene), idx)

    def score_set(gene_set: set[str]) -> np.ndarray:
        rows = [gene_to_row[g] for g in gene_set if g in gene_to_row]
        if not rows:
            return np.full(matrix.shape[1], np.nan)
        return np.asarray(norm[rows].mean(axis=0)).ravel()

    marker_scores = {name: score_set(genes_set) for name, genes_set in MARKERS.items()}
    marker_frame = pd.DataFrame(marker_scores, index=kept_barcodes)
    annotation = marker_frame.idxmax(axis=1).where(marker_frame.max(axis=1) >= 0.05, "unresolved")
    annotation.name = "coarse_cell_type"
    cell_meta = pd.DataFrame({"barcode": kept_barcodes, "sample": kept_samples, "coarse_cell_type": annotation.to_numpy(), "library_counts": totals})

    pathway_scores = {name: score_set(genes_set) for name, genes_set in load_kegg_sets().items()}
    score_frame = pd.DataFrame(pathway_scores, index=kept_barcodes)
    score_frame.insert(0, "sample", kept_samples)
    score_frame.insert(1, "coarse_cell_type", annotation.to_numpy())
    tidy = score_frame.reset_index(names="barcode").melt(
        id_vars=["barcode", "sample", "coarse_cell_type"], var_name="pathway", value_name="mean_log1p_activity"
    )
    summary = tidy.groupby(["coarse_cell_type", "pathway"], dropna=False).agg(
        n_cells=("barcode", "size"), mean_activity=("mean_log1p_activity", "mean"), median_activity=("mean_log1p_activity", "median")
    ).reset_index()
    fractions = cell_meta.groupby(["sample", "coarse_cell_type"], dropna=False).size().rename("n_cells").reset_index()
    fractions["fraction_within_sample"] = fractions["n_cells"] / fractions.groupby("sample")["n_cells"].transform("sum")

    cell_meta.to_csv(OUT / "GSE169396_cell_metadata_coarse.csv", index=False)
    tidy.to_csv(OUT / "GSE169396_pathway_activity_by_cell.csv", index=False)
    summary.to_csv(OUT / "GSE169396_pathway_activity_by_coarse_cell_type.csv", index=False)
    fractions.to_csv(OUT / "GSE169396_coarse_cell_type_fractions.csv", index=False)
    qc = {
        "source": "GSE169396",
        "requested_samples": [f"{gsm}:{sample}" for gsm, sample in SAMPLES],
        "loaded_integrity_verified_samples": [f"{gsm}:{sample}" for gsm, sample in available_samples],
        "missing_or_incomplete_samples": [f"{gsm}:{sample}" for gsm, sample in missing_samples],
        "raw_cells": int(len(all_barcodes)),
        "retained_cells": int(matrix.shape[1]),
        "retention_fraction": float(matrix.shape[1] / max(len(all_barcodes), 1)),
        "qc_thresholds": {"library_counts_min": 500, "detected_genes_min": 200, "mitochondrial_fraction_max": 0.2},
        "per_sample": per_sample_qc,
        "annotation": "marker-assisted coarse categories; unresolved cells retained",
        "interpretation_boundary": "reference human bone atlas localization only; not DOP disease validation",
    }
    (OUT / "GSE169396_scrna_qc.json").write_text(json.dumps(qc, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(qc, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
