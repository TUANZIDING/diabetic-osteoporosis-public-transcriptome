#!/usr/bin/env python3
"""Export reproducible, submission-oriented supplementary tables."""

import json
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "run_99ed0df5bd7b4845"
OUT = ROOT / "researchwrite" / "scientific-reports-diabetic-osteoporosis" / "exports" / "supplementary"
OUT.mkdir(parents=True, exist_ok=True)


def export_table_s1() -> None:
    df = pd.read_csv(RESULTS / "robustness_statistics.csv")
    df = df.sort_values(["contrast", "pathway"]).reset_index(drop=True)
    df.to_csv(OUT / "Supplementary_Table_S1_pathway_robustness.csv", index=False)


def export_table_s2() -> None:
    manifest = json.loads((RESULTS / "data_acquisition_manifest.json").read_text())
    rows = []
    for source in manifest["sources"]:
        verified_files = source.get("verified_files", [])
        rows.append({
            "source_id": source.get("source_id"),
            "evidence_tier": source.get("evidence_tier"),
            "status": source.get("status"),
            "status_detail": source.get("status_detail", ""),
            "official_source": source.get("official_source"),
            "file_url": source.get("file_url", ""),
            "sha256": source.get("sha256", ""),
            "verified_file_sha256": "; ".join(
                f"{item.get('local_file', '').split('/')[-1]}={item.get('sha256', '')}"
                for item in verified_files
            ),
            "sample_structure": source.get("sample_structure", ""),
            "limits": source.get("limits", ""),
        })
    pd.DataFrame(rows).to_csv(OUT / "Supplementary_Table_S2_data_acquisition_manifest.csv", index=False)


def export_table_s3() -> None:
    df = pd.read_csv(RESULTS / "gene_set_membership.csv")
    df = df.sort_values(["source", "pathway"]).reset_index(drop=True)
    df.to_csv(OUT / "Supplementary_Table_S3_gene_set_membership.csv", index=False)


def export_table_s4() -> None:
    df = pd.read_csv(RESULTS / "independent_validation_statistics.csv")
    df = df.sort_values(["source", "pathway"]).reset_index(drop=True)
    df.to_csv(OUT / "Supplementary_Table_S4_independent_validation.csv", index=False)


if __name__ == "__main__":
    export_table_s1()
    export_table_s2()
    export_table_s3()
    export_table_s4()
