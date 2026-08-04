# Gate B analysis results and independent statistics/bone-metabolism audit (v2.0)

Run: `run_9d975c7eaccb4994`  
Frozen plan SHA-256: `8cf1ef2dcb6baa02062b6a1d5c3e6ea30c572467c30be1be0df4e717a6365249`  
Execution seed: `20260804`  
Audit posture: independent statistical and bone-metabolism review; association and reproducibility language only.

## Executive decision

The revised analysis is technically reproducible and suitable for a validity-focused PLOS ONE manuscript if the paper is centred on evidence-tier discordance, finite-sample resolution, and transparent negative findings. It does **not** establish an independently validated diabetic-osteoporosis pathway signature. No direct DOP pathway-method test survived either within-method or global multiplicity correction.

## Direct DOP discovery matrix

The direct matrix contained three Normal, three T2D, and three DMOP samples. The main disease-specific contrast was DMOP versus T2D. With equal 3-versus-3 groups, all 20 allocations were enumerated; the minimum attainable two-sided exact permutation p value was 0.10.

- No pathway reached within-method BH q < 0.05 or global 18-test BH q < 0.05.
- Protein processing in the endoplasmic reticulum was lower in DMOP than T2D under all three scoring methods. For the continuity mean-z score, the effect was -0.2306, exact p = 0.10, within-method q = 0.60, and global q = 0.80.
- FOXO/stress, insulin/IGF, Wnt/beta-catenin, and osteoclast-differentiation directions were concordant across all three methods for DMOP versus T2D, but none had multiplicity-adjusted support.
- DMOP versus Normal showed direction concordance for five of six pathways, but no corrected association. The lowest global q was 0.675.

The correct interpretation is that the direct data are under-resolved for conventional 0.05 inference. A method-consistent direction is a descriptive observation, not evidence of replication or pathway activation.

## Matched random-gene-set sensitivity

For the mean-z method, 10,000 gene sets matched by represented size and expression decile were generated per pathway.

- DMOP versus T2D: the ER-processing set was more extreme than matched random sets (empirical p = 0.00130; BH q = 0.00780).
- DMOP versus Normal: the osteoclast-differentiation set was more extreme than matched random sets (empirical p = 0.00280; BH q = 0.0168).
- Other pathway/contrast combinations did not survive six-pathway correction.

This null model asks whether the observed pathway composition is unusual relative to comparable random genes. It does not test exchangeability of the clinical labels and cannot override the exact 3-versus-3 clinical comparison. These results are therefore reported only as gene-set-specific sensitivity evidence.

## Context and proxy cohorts

No proxy or cell-context result survived the global BH correction across 18 pathway-method tests.

- GSE156061, T2D versus control: osteoclast differentiation had exact p = 0.00794 and within-method q = 0.0476 for rank and ssGSEA scores, but global q = 0.0714; the mean-z direction differed. This is not method-robust statistical support.
- GSE62402, low versus high BMD: all global q values were at least 0.899.
- GSE180504, T2D-serum versus lean-serum cultures: only two samples per analysed group; the minimum exact p was 0.333 and no association was supported.
- GSE56815, low versus high BMD adjusted for menopausal status with OLS-HC3: the lowest global q was 0.0608. Rank AGE-RAGE and ssGSEA ER-processing findings passed only the narrower within-method correction, and mean-z results were null. These are method-dependent trends in a low-BMD monocyte proxy, not DOP replication.

The cross-context discordance is scientifically informative because diabetes, low BMD, serum-conditioned cultures, and DOP are not interchangeable phenotypes and arise from different tissues, platforms, and sampling structures.

## Four-sample human bone reference atlas

All four official GSE169396 matrix triplets were recovered and passed gzip integrity checks. Of 32,723 raw cells, 30,512 (93.2%) passed the frozen thresholds of at least 500 library counts, at least 200 detected genes, and at most 20% mitochondrial reads. The analysis retained coarse marker-assisted categories and produced sample-aware pathway summaries.

This layer localizes pathway-gene expression across human bone-associated and immune compartments. It has no DOP labels and is descriptive only. Cells were not treated as independent patient replicates.

## GSE70318 orthogonal clinical-phenotype cohort

The official public normalized matrix and SOFT metadata were internally consistent.

- 74 female participants: 17 non-T2D/no fracture, 19 T2D/no fracture, 19 non-T2D/fracture, and 19 T2D/fracture.
- 153 non-empty assayed miRNA rows and no missing values; 22 blank trailing file rows were excluded transparently.
- The GEO record explicitly states that higher normalized values indicate greater miRNA abundance; no sign inversion was applied.

The frozen analysis required a strong-experimental-evidence human miRNA-target map from miRTarBase before outcome inspection. Official download endpoints repeatedly timed out, while a legacy cache path returned HTTP 404. The empty transfer artifacts were renamed with `.failed-empty` suffixes. In accordance with the prespecified stop rule, no predicted-target substitution, threshold relaxation, pathway score, outcome model, classifier, or ROC analysis was performed. Therefore, an independent direct-clinical-phenotype pathway association was **not technically constructible in this run**.

## Plan deviations and unresolved items

1. Updated KEGG, Reactome, and Hallmark alternative gene-set definitions were not added to the confirmatory result set. The completed robustness analysis changes scoring method while retaining the frozen KEGG membership. This limitation must be disclosed rather than described as a complete gene-set-definition sensitivity analysis.
2. The GSE70318 pathway-mapping branch stopped before outcome analysis because the prespecified strong-evidence source could not be retrieved. Cohort QC can be reported, but the cohort cannot be presented as validation.
3. No genetics addendum was opened; no GWAS/eQTL analysis was performed.

## Reviewer-facing claim limits

Permitted:

- evidence-tiered public-data reanalysis;
- multi-method directional robustness;
- no multiplicity-adjusted direct DOP pathway association;
- matched-random-set sensitivity;
- context-dependent transportability;
- four-sample human bone reference localization;
- independent clinical-phenotype cohort identified and quality-controlled, with pathway analysis stopped by the frozen source rule.

Not permitted:

- independent DOP validation or replicated DOP signature;
- diagnostic biomarker, classifier, or fracture prediction;
- endocrine hormone measurement or pathway flux;
- causal mechanism, therapeutic target, or treatment recommendation;
- cell-level disease inference from the reference atlas.

## Audit verdict

**Technically acceptable for manuscript generation with major claim reduction.** The evidentiary contribution is methodological transparency and the demonstration that apparently coherent pathway directions are sensitive to contrast, scoring method, and evidence tier. The study remains exploratory and requires an adequately powered, independently ascertained DOP cohort for biological validation.

