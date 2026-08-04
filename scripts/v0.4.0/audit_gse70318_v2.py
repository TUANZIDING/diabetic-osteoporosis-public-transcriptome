#!/usr/bin/env python3
"""Gate-B QC audit for the independent GSE70318 serum-miRNA cohort.

This script intentionally stops before pathway-outcome testing when the frozen
strong-evidence miRTarBase mapping source is unavailable.  It verifies the
clinical strata, documented measurement direction, matrix integrity, and
unsupervised sample structure without reusing the source paper's selected
miRNA signature as an independent discovery result.
"""

from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "researchwrite/scientific-reports-diabetic-osteoporosis/sources/public_data/GSE70318"
OUT = ROOT / "results/run_9d975c7eaccb4994"
OUT.mkdir(parents=True, exist_ok=True)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_soft(path: Path) -> tuple[pd.DataFrame, list[str]]:
    records: list[dict[str, str]] = []
    processing: list[str] = []
    current: dict[str, str] | None = None
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if line.startswith("^SAMPLE = "):
                if current:
                    records.append(current)
                current = {"gsm": line.split(" = ", 1)[1]}
            elif current is not None and line.startswith("!Sample_title = "):
                current["sample"] = line.split(" = ", 1)[1]
            elif current is not None and line.startswith("!Sample_source_name_ch1 = "):
                current["source_name"] = line.split(" = ", 1)[1]
            elif current is not None and line.startswith("!Sample_characteristics_ch1 = "):
                value = line.split(" = ", 1)[1]
                if ": " in value:
                    key, val = value.split(": ", 1)
                    current[key.strip().lower().replace("-", "_").replace(" ", "_")] = val.strip()
            elif current is not None and line.startswith("!Sample_data_processing = "):
                value = line.split(" = ", 1)[1]
                if value not in processing:
                    processing.append(value)
    if current:
        records.append(current)
    metadata = pd.DataFrame(records)
    metadata["age"] = pd.to_numeric(metadata["age"], errors="raise")
    metadata["batch_day"] = pd.to_numeric(metadata["batch_day"], errors="raise")
    metadata["t2d"] = metadata["type_2_diabetes"].eq("Yes")
    metadata["prior_fragility_fracture"] = metadata["fracture"].eq("Yes")
    metadata["clinical_group"] = np.select(
        [
            metadata["t2d"] & metadata["prior_fragility_fracture"],
            metadata["t2d"] & ~metadata["prior_fragility_fracture"],
            ~metadata["t2d"] & metadata["prior_fragility_fracture"],
        ],
        ["T2D_fracture", "T2D_no_fracture", "nonT2D_fracture"],
        default="nonT2D_no_fracture",
    )
    return metadata, processing


def main() -> None:
    soft = SOURCE / "GSE70318_family.soft.gz"
    matrix_path = SOURCE / "GSE70318_normalized.txt.gz"
    metadata, processing = parse_soft(soft)
    matrix_raw = pd.read_csv(matrix_path, sep="\t", compression="gzip")
    id_column = matrix_raw.columns[0]
    blank_rows = int(matrix_raw[id_column].isna().sum())
    matrix = matrix_raw.loc[matrix_raw[id_column].notna()].set_index(id_column)

    if metadata["sample"].duplicated().any() or metadata["gsm"].duplicated().any():
        raise ValueError("duplicate sample identifiers in SOFT metadata")
    if matrix.index.duplicated().any() or matrix.columns.duplicated().any():
        raise ValueError("duplicate miRNA or sample identifiers in normalized matrix")
    if set(matrix.columns) != set(metadata["sample"]):
        raise ValueError("SOFT and normalized-matrix sample identifiers do not match")
    matrix = matrix.loc[:, metadata["sample"]]

    # Unsupervised PCA for QC only: center each miRNA across samples, retain
    # finite rows, and decompose samples without using clinical labels.
    x = matrix.astype(float).T
    x = x.loc[:, x.std(axis=0, ddof=0).gt(0)]
    z = (x - x.mean(axis=0)) / x.std(axis=0, ddof=0)
    u, s, _ = np.linalg.svd(z.to_numpy(), full_matrices=False)
    explained = (s**2) / np.sum(s**2)
    pca = metadata[["sample", "gsm", "clinical_group", "age", "batch_day", "ethnicity"]].copy()
    pca["PC1"] = u[:, 0] * s[0]
    pca["PC2"] = u[:, 1] * s[1]
    pca.to_csv(OUT / "GSE70318_pca_qc.csv", index=False)
    metadata.to_csv(OUT / "GSE70318_sample_metadata.csv", index=False)

    group_summary = (
        metadata.groupby("clinical_group", observed=True)
        .agg(n=("sample", "size"), age_mean=("age", "mean"), age_sd=("age", "std"), batch_min=("batch_day", "min"), batch_max=("batch_day", "max"))
        .reset_index()
    )
    group_summary.to_csv(OUT / "GSE70318_group_summary.csv", index=False)

    direction_statement = next((p for p in processing if "higher value indicates" in p), "")
    qc = {
        "source": "GSE70318",
        "assay": "serum miRNA qRT-PCR normalized delta Cq matrix",
        "n_samples": int(matrix.shape[1]),
        "n_mirnas": int(matrix.shape[0]),
        "blank_trailing_rows_excluded": blank_rows,
        "missing_values": int(matrix.isna().sum().sum()),
        "clinical_group_sizes": metadata["clinical_group"].value_counts().sort_index().to_dict(),
        "all_female": bool(metadata["gender"].eq("Female").all()),
        "documented_scale_statement": direction_statement,
        "analysis_scale_action": "no sign inversion; GEO explicitly states that higher normalized values indicate greater miRNA abundance",
        "pca_variance_explained_pc1": float(explained[0]),
        "pca_variance_explained_pc2": float(explained[1]),
        "soft_sha256": sha256(soft),
        "normalized_matrix_sha256": sha256(matrix_path),
    }
    (OUT / "GSE70318_matrix_qc.json").write_text(json.dumps(qc, indent=2) + "\n", encoding="utf-8")

    mapping_status = {
        "status": "BLOCKED_SOURCE_UNAVAILABLE",
        "planned_source": "miRTarBase strong-experimental-evidence human miRNA-target interactions",
        "planned_release": "v10.0 strong-evidence export, as frozen in the Gate-B plan",
        "attempted_official_hosts": ["awi.cuhk.edu.cn", "mirtarbase.cuhk.edu.cn"],
        "failure_summary": "official release/download endpoints timed out repeatedly; one legacy cache path returned HTTP 404",
        "stop_rule_applied": "no threshold relaxation, no substitution with predicted targets, and no pathway-outcome test",
        "independent_validation_claim": "not established",
        "permitted_use": "cohort and matrix QC plus contextual description only",
    }
    (OUT / "GSE70318_pathway_mapping_status.json").write_text(json.dumps(mapping_status, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"qc": qc, "mapping": mapping_status}, indent=2))


if __name__ == "__main__":
    main()
