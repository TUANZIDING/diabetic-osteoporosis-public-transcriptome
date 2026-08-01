# Diabetic osteoporosis public-transcriptome reanalysis

Reproducible code and derived non-identifying outputs for:

> Pre-specified endocrine–bone axis activity and cross-cohort reproducibility in diabetic osteoporosis: an evidence-graded public transcriptome reanalysis

Status: Scientific Reports initial-submission analysis package v0.3.0. This repository is a public reproducibility deposit, not a claim of clinical validation or journal acceptance.

## Scope and interpretation

The analysis separates five evidence roles:

1. direct human diabetic osteoporosis (DOP) discovery;
2. diabetes-only proxy evidence;
3. low-BMD proxy evidence;
4. orthogonal diabetes–bone-cell and low-BMD public validation contexts; and
5. single-cell reference localization.

The direct-DOP discovery matrix contains Normal/T2D/DMOP samples of 3/3/3. GSE180504 is a T2D-serum osteogenic-cell context with 2 samples per analysed group. GSE56815 is a menopause-adjusted low-BMD monocyte cohort with 40 samples per group. Neither orthogonal layer is an independent direct-DOP cohort.

The results are hypothesis-generating. No diagnostic signature, causal mechanism, treatment recommendation, or therapeutic target is claimed. No pathway retained a false-discovery-adjusted q value below 0.05 in the reported contrasts.

## Repository contents

- `scripts/`: pathway scoring, robustness statistics, orthogonal validation, single-cell localization, figure, supplementary-table, and reference-verification scripts.
- `results/`: derived pathway scores, statistical summaries, public-data provenance, and integrity manifests. Raw third-party expression files are not redistributed.
- `data/metadata/`: public accession/platform metadata and KEGG pathway records with contact fields removed from the copied metadata.
- `figures/`: PNG and PDF figures generated from stored result tables.
- `supplementary/`: Supplementary Tables S1–S4.
- `manuscript/`: the English manuscript source for the v0.3.0 submission package.
- `reports/`: reference verification and AI internal mock statistics/bone-metabolism review. The mock review is not a real independent expert sign-off.

## Public data provenance

The official accession URLs, evidence tiers, file fingerprints, exclusions, and analysis limits are in `results/data_acquisition_manifest.json`. The main accessions are GSE156061, GSE62402, GSE169396, GSE180504, and GSE56815; the direct-DOP supplement is linked from the source Scientific Reports article. The raw files must be obtained from their official sources and placed at the input paths expected by the scripts if a full rerun is required.

Raw GEO or article-supplement files are intentionally excluded from this repository. Public availability of a source record does not automatically grant redistribution rights, and excluding raw inputs also prevents accidental publication of third-party contact metadata.

## Reproduction outline

Use Python 3.12 or later with NumPy, pandas, SciPy, statsmodels, and Matplotlib. Install the analysis dependencies in a clean environment, obtain only the permitted source files from the official URLs in the manifest, and place them at the paths documented in the scripts. Then run the analysis scripts from the repository root. The derived outputs already committed here are the audited public-data outputs used for the manuscript figures and tables. The manuscript explicitly distinguishes direct-DOP discovery from proxy and orthogonal contexts; no independent direct-DOP cohort validation is claimed.

The code uses fixed seeds where bootstrap resampling is performed. Before treating a rerun as a release-equivalent result, compare the generated files with the stored tables and review the source-file SHA-256 values.

## Citation and DOI

The v0.3.0 release is permanently archived in Zenodo at [10.5281/zenodo.21739870](https://doi.org/10.5281/zenodo.21739870). The concept DOI [10.5281/zenodo.21739170](https://doi.org/10.5281/zenodo.21739170) resolves to the latest version; the GitHub repository remains the live code and issue-tracking location.

## Responsible use

This package analyses public third-party data and contains no newly collected human or animal data. It must not be used for patient diagnosis, treatment selection, or causal inference. The authors remain responsible for final author order, declarations, source-study permissions, and manuscript submission decisions.
