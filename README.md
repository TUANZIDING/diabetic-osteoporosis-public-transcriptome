# Diabetic osteoporosis public-transcriptome reanalysis

Reproducible code, derived non-identifying outputs, and publication-grade figures for an evidence-tiered public-transcriptome reanalysis of diabetic osteoporosis.

## v0.4.0 scope

This release supports the PLOS ONE major-revision manuscript. It separates direct human diabetic osteoporosis (DOP) discovery from diabetes-only, low-bone-mineral-density, cell-model, serum-miRNA, and single-cell reference contexts.

The direct DOP matrix contains Normal, type 2 diabetes (T2D), and DOP samples of 3/3/3. Three prespecified pathway-scoring methods, exact label-permutation tests, two levels of Benjamini–Hochberg correction, and 10,000 expression- and size-matched random gene sets are reported. The direct clinical-label tests are under-resolved: no pathway–method result survives the prespecified multiplicity correction. Random-set sensitivity results are reported separately and do not validate the clinical labels.

The GSE169396 layer is sample-aware descriptive localization only; its four samples do not provide a DOP comparison. GSE70318 passed cohort and matrix quality control, but the prespecified strong-evidence miRNA–target resource could not be retrieved. The pathway/outcome branch therefore stopped without predicted-target substitution, threshold relaxation, classifier testing, or ROC analysis.

No independent direct-DOP cohort validation, diagnostic signature, causal mechanism, treatment recommendation, or therapeutic target is claimed.

## Repository contents

- `scripts/v0.4.0/`: frozen v2 analysis, single-cell localization, GSE70318 audit, and figure-generation scripts.
- `results/v0.4.0/`: machine-readable pathway scores, exact statistics, random-set calibration, QC records, sample-aware localization, and the computational environment.
- `figures/plos_one_v2/`: SVG, PDF, PNG, and 600-dpi TIFF figure outputs.
- `supplementary/plos_one_v2/`: supplementary tables and machine-readable supporting files.
- `reports/v0.4.0/`: statistical/bone-metabolism audit, figure contract, and reference verification.
- Earlier v0.3.0 files are retained for provenance; they are not merged with the v0.4.0 result set.

Raw GEO or article-supplement files are not redistributed. Obtain source data only from the official accession and publication records listed in the manuscript and source reports.

## Reproduction

Use Python 3.11 or later and install the pinned-compatible dependencies in `requirements.txt`. Run the scripts from the repository root after obtaining the permitted public source files. The committed v0.4.0 result tables and figures are the audited outputs used by the revised manuscript. Compare rerun files with the committed tables and review all source-file fingerprints before treating a rerun as release-equivalent.

## Citation and archive

The repository is the live code and issue-tracking location. Cite the corrected v0.4.1 release with [10.5281/zenodo.21798432](https://doi.org/10.5281/zenodo.21798432). The earlier v0.4.0 archive remains available at [10.5281/zenodo.21798135](https://doi.org/10.5281/zenodo.21798135), and the Zenodo concept DOI for all archive versions is [10.5281/zenodo.21739170](https://doi.org/10.5281/zenodo.21739170).

## Responsible use

This package analyses de-identified public third-party data and contains no newly collected human or animal data. It must not be used for patient diagnosis, treatment selection, or causal inference. The authors remain responsible for the scientific manuscript, author declarations, source-study permissions, and journal submission decisions.
