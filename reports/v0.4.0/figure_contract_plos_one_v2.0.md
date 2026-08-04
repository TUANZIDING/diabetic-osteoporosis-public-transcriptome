# Figure contract — PLOS ONE revision v2.0

## Figure 1: evidence architecture

- Core conclusion: the study separates direct diabetic-osteoporosis evidence from diabetes, bone, cell-model, and reference-atlas evidence, and keeps an unavailable orthogonal validation branch visibly unresolved.
- Archetype: schematic-led composite.
- Panel map: (a) evidence-tier workflow; (b) cohort/sample inventory; (c) inferential boundaries.
- Reviewer risk: proxy cohorts must not be presented as independent DOP validation.

## Figure 2: direct DOP evidence and robustness

- Core conclusion: the 3-versus-3 direct DOP contrast shows some method-consistent directions, but exact tests and multiplicity correction do not establish a pathway association.
- Archetype: quantitative grid.
- Panel map: (a) pathway-by-method exact-test grid; (b) ER-processing sample scores across three clinical groups; (c) expression-matched random-set sensitivity.
- Statistics: two-sided exact permutation tests (20 allocations for 3 versus 3); BH correction within six pathways and globally across 18 pathway-method tests; 10,000 matched random gene sets as sensitivity only.
- Reviewer risk: the matched-random-set result cannot override the clinical-label test.

## Figure 3: transportability across non-equivalent contexts

- Core conclusion: nominal or within-method signals do not reproduce robustly across methods and evidence tiers.
- Archetype: quantitative grid.
- Panel map: signed global-q heatmap for each dataset-method combination; evidence-tier labels; explicit q = 0.05 reference.
- Statistics: exact permutation tests for unadjusted cohorts; OLS with HC3 covariance and menopause adjustment for GSE56815; global BH correction across 18 tests per contrast.
- Reviewer risk: source-specific nominal findings must not be pooled or called replication.

## Figure 4: human bone single-cell reference localization

- Core conclusion: the six pathway gene sets are detectable across multiple bone-associated and immune compartments, but the atlas lacks DOP labels and therefore provides localization rather than disease validation.
- Archetype: asymmetric mixed-modality figure.
- Panel map: (a) sample-level cell-type fractions; (b) cell-type pathway-activity heatmap; (c) QC/sample inventory.
- Statistics: descriptive summaries only; samples, not cells, are the biological units.
- Reviewer risk: avoid cell-level pseudoreplication and disease-effect language.

## Supplementary Figure 1: GSE70318 orthogonal-cohort QC

- Core conclusion: GSE70318 contains a complete, balanced four-stratum clinical-phenotype design and an intact serum-miRNA matrix, but pathway mapping was not executed because the prespecified strong-evidence target source was unavailable.
- Archetype: quantitative grid.
- Panel map: (a) four-group sample counts; (b) unsupervised PCA; (c) analysis boundary/status.
- Statistics: descriptive QC only.

## Shared export contract

- Backend: Python only (saved user preference).
- Target: PLOS ONE submission figures.
- Final width: 180 mm for multi-panel figures; white background; minimum effective text size 7 pt.
- Exports: editable SVG and PDF, plus 600-dpi TIFF and 300-dpi PNG preview.
- Source data: every panel is generated from versioned CSV/JSON files under analysis run `run_9d975c7eaccb4994`.
- Integrity: no observations are removed for presentation; empty trailing rows in the GSE70318 source matrix are counted and documented before exclusion.

