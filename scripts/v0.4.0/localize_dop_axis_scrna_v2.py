#!/usr/bin/env python3
"""Run the frozen four-sample GSE169396 reference-localization analysis.

The original v1 script is imported without modification so that the historical
release remains frozen.  This wrapper redirects input/output to versioned v2
paths and adds sample-aware summaries.  No cell is treated as an independent
patient replicate and no DOP disease contrast is attempted.
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "scripts" / "localize_dop_axis_scrna.py"
RAW = ROOT / "data" / "raw" / "geo" / "v2" / "GSE169396"
OUT = ROOT / "results" / "run_9d975c7eaccb4994"
OUT.mkdir(parents=True, exist_ok=True)


def main() -> None:
    spec = importlib.util.spec_from_file_location("dop_scrna_v1_frozen", SOURCE)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load {SOURCE}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.RAW = RAW
    module.OUT = OUT
    module.main()

    tidy = pd.read_csv(OUT / "GSE169396_pathway_activity_by_cell.csv")
    sample_aware = (
        tidy.groupby(["sample", "coarse_cell_type", "pathway"], dropna=False)
        .agg(
            n_cells=("barcode", "size"),
            mean_activity=("mean_log1p_activity", "mean"),
            median_activity=("mean_log1p_activity", "median"),
        )
        .reset_index()
    )
    sample_aware.to_csv(OUT / "GSE169396_sample_aware_pathway_localization.csv", index=False)
    summary = {
        "source": "GSE169396",
        "samples": sorted(sample_aware["sample"].unique().tolist()),
        "sample_count": int(sample_aware["sample"].nunique()),
        "inferential_unit": "sample; cell-level values are descriptive subsamples",
        "disease_comparison": "not performed because DOP status is absent",
        "interpretation": "human bone reference localization only",
    }
    (OUT / "GSE169396_v2_analysis_boundary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
