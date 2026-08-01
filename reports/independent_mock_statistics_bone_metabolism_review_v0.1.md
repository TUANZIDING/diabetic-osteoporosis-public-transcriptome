# Independent-style internal review — diabetic osteoporosis public-transcriptome manuscript

## Review status and boundary

**Assessment type:** AI internal mock review performed in the roles of an independent biostatistical reviewer, a bone-metabolism/endocrine reviewer, and a general methods/reproducibility reviewer.

**Important boundary:** This is not a real external peer-review report, does not represent a named independent expert, and cannot substitute for an independently appointed statistician or bone-metabolism specialist. No human sign-off, institutional approval, or journal decision is implied.

**Materials reviewed:** manuscript v0.2; direct-DOP and public-proxy result tables; GSE180504 and GSE56815 orthogonal-validation outputs; Supplementary Table S4; reference-verification report; author/declaration information supplied by the authors.

**Overall recommendation:** Major revision before submission. The study is technically plausible as an evidence-graded exploratory public-data reanalysis, but it is not yet submission-ready. The central release blockers are a permanent public code archive with a DOI, transparent software/version metadata, and a stronger boundary around the small direct-DOP discovery cohort and the absence of an external direct-DOP cohort.

## Cross-review scorecard

| Axis | Assessment | Rationale |
|---|---|---|
| Originality | Moderate | The contribution is the pre-specified evidence hierarchy and explicit separation of direct DOP from diabetes-only, low-BMD, and orthogonal layers, rather than a new clinical marker. |
| Scientific importance | Moderate, hypothesis-generating | The topic is clinically relevant, but the direct-DOP sample is small and no pathway survives within-contrast FDR correction. |
| Interdisciplinary interest | Moderate | The manuscript will interest bone-metabolism, diabetes/endocrine, transcriptomics, and reproducibility researchers; clinical diagnostic relevance is not established. |
| Technical soundness | Conditionally acceptable after major revision | The analysis reports exact permutation tests, uncertainty intervals, pathway-level multiplicity control, and explicit proxy limitations. Sensitivity, model-reporting, and reproducibility details remain incomplete. |
| Readability | Generally good | The evidence-tier language is clear. The abstract, title, figures, and conclusion should make the proxy-versus-direct distinction even more prominent. |

## Reviewer R1 — statistical methods and reproducibility

### Strengths

The manuscript defines the independent unit at the sample level, does not pool incompatible cohorts, reports exact permutation results for the small discovery contrasts, applies Benjamini–Hochberg correction within each six-pathway contrast, and avoids diagnostic, causal, and therapeutic claims. The direct-DOP discovery matrix is explicitly reported as Normal/T2D/DMOP = 3/3/3, while GSE180504 and GSE56815 are not presented as direct-DOP replication.

### Major and minor concerns

| ID | Severity | Pointer | Concern | Required resolution |
|---|---|---|---|---|
| STATS-01 | P0 release blocker | Data availability; Code availability | The manuscript currently says that the code repository and DOI must be added before submission. A local project package is not a permanent public archive. | Deposit code, manifest, derived non-identifying result tables, and a version tag in the target public repository; then create a DOI-bearing archive and replace the provisional wording with the verified URL/DOI. Do not publish author DOCX files or raw third-party datasets unless permission and redistribution rights are confirmed. |
| STATS-02 | P1 | Abstract; Results; Discussion | The direct-DOP discovery layer has only 3 samples per group, and no independent direct-DOP cohort is available. Exact p values and intervals have low resolution; a directionally coherent result cannot be treated as replication. | Keep the study explicitly hypothesis-generating. State the direct-DOP sample size in the abstract or a high-visibility limitation sentence, and use “discovery” consistently. Do not use “validated” for the direct-DOP result. |
| STATS-03 | P1 | Methods: pathway activity | Mean within-dataset z-scored gene-set activity is transparent but sensitive to gene-set overlap, gene-set size, platform coverage, and correlated genes. The six KEGG sets are not statistically independent. | Add a sensitivity analysis using a second pathway-scoring or gene-set testing approach where feasible, or state clearly that no alternative score was available and treat the present score as exploratory. Report represented-gene counts per dataset and avoid pathway-level mechanistic language beyond the measured score. |
| STATS-04 | P1 | Results: GSE180504; Supplementary Table S4 | GSE180504 contains n = 2 per group. The small sample size makes bootstrap intervals unstable and means a non-zero interval, if present, should not be read as evidence of a reliable population effect. | Present the effect, exact/model-based p value, interval, and sample size together. Add a sentence that the estimate is a contextual signal only and has no independent inferential weight comparable with the 40-versus-40 GSE56815 layer. |
| STATS-05 | P1 | Methods: GSE56815 | The menopause-adjusted ordinary least-squares analysis is reasonable as a stated model, but the manuscript does not yet document the exact covariate coding, missing-data handling, residual diagnostics, or whether the public metadata support the adjustment in every analysed sample. | Provide the exact model formula, covariate coding, complete-case rule, sample count after filtering, and a brief diagnostic/sensitivity statement. If those checks cannot be reconstructed from public metadata, mark them as unavailable rather than implying they were performed. |
| STATS-06 | P1 | Results: cross-pathway correlations | The direction-vector correlations use only six pathway-level observations. The reported rho and exploratory p values are descriptive and should not be framed as cohort-level replication. | Retain the “exploratory/descriptive” qualifier in the Results, figure legend, and Discussion. Do not add a formal claim of cross-cohort replication based on these correlations. |
| STATS-07 | P2 | Methods: Reproducibility and software | Package names are listed, but exact Python, pandas, NumPy, SciPy, statsmodels, and scanpy/anndata versions, if applicable, are not fixed in the manuscript. | Add a machine-readable environment file or version manifest and cite the commit/release that generated the final tables. If a package was not used, do not list it. |
| STATS-08 | P2 | Methods: missing data and exclusions | The manuscript describes failed or incomplete public-file acquisition, but the final analytic denominator and exclusion decision should be visible per dataset. | Add a compact dataset audit table with downloaded, integrity-passed, phenotype-mappable, and analysed statuses. Keep excluded files as provenance records, not as analysed evidence. |

### Statistical disposition

The statistical framework is acceptable for an exploratory reanalysis after the reporting changes above. It is not adequate for a confirmatory claim, a diagnostic classifier, a causal interpretation, or a treatment recommendation. The absence of FDR-significant pathways should remain a principal result, not a secondary caveat.

## Reviewer R2 — bone metabolism and endocrine biology

### Strengths

The manuscript correctly separates direct diabetic osteoporosis from two incomplete phenotype proxies. It also recognizes that low BMD, diabetes-only transcriptomes, serum-conditioned osteogenic cultures, blood monocytes, and femoral-head single-cell reference data answer different biological questions. The insulin/Wnt, AGE-RAGE, ER-stress, FOXO, and osteoclast gene sets are biologically plausible entry points for an endocrine–bone discussion.

### Major and minor concerns

| ID | Severity | Pointer | Concern | Required resolution |
|---|---|---|---|---|
| BONE-01 | P1 | Title; Abstract; Introduction | “Endocrine–bone axis” may be read as a study of circulating hormones or endocrine measurements, whereas the present data are transcriptomic pathway proxies. | Add “transcriptomic” or “pathway activity” at the first high-visibility use, and state that no serum insulin, IGF-1, AGE, bone-turnover marker, BMD, or fracture endpoint was newly measured. |
| BONE-02 | P1 | Results: ER-stress proxy; Discussion | A positive score for “protein processing in the endoplasmic reticulum” is not equivalent to a demonstrated ER-stress mechanism in osteoblasts, osteoclasts, or bone tissue. | Keep “ER-stress proxy” terminology. Explain that the score is a transcript-level activity summary and may reflect cell composition, proteostasis, or other stress responses. Do not infer direction of osteoblast differentiation from the public contrast alone. |
| BONE-03 | P1 | Evidence tiers; Tables 1–2 | Diabetes-only, low-BMD, monocyte, serum-conditioned culture, and femoral-head reference data differ in phenotype, tissue, cell composition, and platform. Directional agreement across them is biological context, not direct DOP replication. | Use “proxy,” “orthogonal context,” and “reference localization” labels in every table and figure. Reserve “replication” for a future direct-DOP cohort with compatible phenotype ascertainment. |
| BONE-04 | P1 | Introduction; Discussion | Low BMD is not identical to osteoporosis, fragility fracture, or diabetic bone quality. Type 2 diabetes may preserve or increase areal BMD while impairing bone quality; therefore a low-BMD proxy can be discordant for valid biological reasons. | Add a short distinction between BMD, bone quality, fragility fracture, and the combined DOP phenotype. Interpret the GSE62402/GSE56815 directions as bone-related proxy evidence, not as a complete osteoporosis phenotype. |
| BONE-05 | P1 | Results: GSE169396 | The single-cell layer is a reference-atlas localization in one verified sample and is not disease comparison. Coarse marker-assisted labels may be useful for orientation but cannot establish cell-specific DOP regulation. | Keep the “reference localization” restriction in the figure legend and Results. Report the sample identifier, cell counts, marker rules, and the absence of disease labels. Avoid cell-type-specific mechanistic verbs such as “drives,” “causes,” or “controls.” |
| BONE-06 | P2 | Discussion: translation | The manuscript has no experimental perturbation, proteomics, bone histomorphometry, endocrine biomarker, fracture, or prospective clinical endpoint. | Make the translational boundary explicit: the study nominates pathways for follow-up and cannot support a biomarker, drug target, or patient-management recommendation. |

### Bone-metabolism disposition

The biological framing is credible when presented as pathway-level hypothesis generation. The ER-stress signal is a reasonable candidate for follow-up but is not a mechanism demonstrated by this study. The most important biological revision is to distinguish bone-related proxy phenotypes from direct DOP and to avoid equating transcript-level pathway scores with endocrine measurements or bone turnover.

## Reviewer R3 — general methods, reporting, and interdisciplinary readership

### Strengths

The manuscript is unusually explicit about incomplete public-data acquisition, third-party data provenance, and the difference between a reference atlas and disease validation. The current author list, affiliation, corresponding-author information, funding statement, competing-interest statement, acknowledgements, and contribution statement are populated from the supplied documents.

### Major and minor concerns

| ID | Severity | Pointer | Concern | Required resolution |
|---|---|---|---|---|
| REPORT-01 | P1 | Abstract; Figure 1; Figure 2 | A reader outside computational biology may still interpret “independent” as independent direct-DOP validation. | Prefer “orthogonal public validation” for GSE180504/GSE56815 and reserve “independent direct-DOP cohort” for the explicitly missing future evidence. |
| REPORT-02 | P1 | Data availability; Code availability | The manuscript is not submission-ready while it contains a local-path/provisional archive statement. | Replace provisional language only after the public repository and DOI are live and independently reachable. Include a release tag or immutable commit. |
| REPORT-03 | P1 | Results; Discussion | The manuscript should distinguish a null result after multiplicity correction from evidence that the pathway is biologically absent. | Use “no pathway retained FDR support in these datasets” rather than “no pathway was involved.” Preserve uncertainty and dataset-specific limitations. |
| REPORT-04 | P2 | References | The current automated audit has 35/35 records marked Verified. Reference 29 uses the Nucleic Acids Research issue year 2013; the Crossref online-first metadata year 2012 is an accepted publication-history convention, not a bibliographic error. | Retain the cited issue year and do not add a warning. The verification report records the convention as accepted. |
| REPORT-05 | P2 | Ethics statement | Public de-identified data do not automatically remove every source-study governance requirement. | Retain the public-data ethics wording and verify the source articles/GEO records’ own consent and ethics statements before submission. Do not claim a new IRB exemption unless the authors can document it. |

### General-reporting disposition

The paper can be understandable to Scientific Reports readers after terminology is tightened and the archive is completed. The paper should be positioned as a transparent, evidence-graded public-data reanalysis with reproducibility value, not as a validated clinical or mechanistic study.

## Cross-review synthesis

### Consensus findings

1. The evidence-tier separation is the strongest methodological contribution and should remain the organizing principle.
2. The direct-DOP matrix is a small discovery set (3/3/3), and the available orthogonal datasets do not contain the combined DOP phenotype. This is the main scientific limitation.
3. No pathway has FDR-adjusted support below 0.05 in the reported contrasts. The ER-stress direction is a hypothesis for follow-up, not a confirmed mechanism.
4. GSE180504 (2/2) is useful contextual evidence but has very low inferential resolution; GSE56815 (40/40) is larger but remains a low-BMD monocyte proxy with a different phenotype and tissue context.
5. The manuscript should not claim diagnostic performance, causality, therapeutic relevance, or direct-DOP replication.
6. The reference audit is complete at 35/35 Verified after accepting the online-first versus issue-year convention for reference 29. This resolves the audit warning but does not replace a final author-order/source-study check.
7. A permanent public code repository and DOI are required for a reproducibility claim and for the final Data/Code Availability wording. The target GitHub repository has not been identified in the current workspace, so no external upload has been performed.

### Required pre-submission gate

The manuscript should not be submitted until all of the following are evidenced:

- target GitHub repository and intended visibility are confirmed;
- code, manifest, derived non-identifying outputs, and the final release tag are uploaded without author DOCX files or unlicensed raw data;
- a DOI-bearing archive is created and resolves to the same release;
- manuscript Data Availability and Code Availability sections contain the verified repository/DOI;
- software versions, model formula, exclusion denominators, and proxy/direct terminology are finalized;
- a final human author review confirms author order, affiliation, corresponding-author email, funding, competing interests, contributions, ethics wording, and submission permissions.

## Final internal decision

**Decision:** Major revision required; not ready for direct submission.

**Reason:** The analysis is defensible as exploratory public-data work, but direct-DOP external validation is unavailable and the permanent reproducibility archive is not yet published. These are limitations to disclose and manage, not problems to solve by inventing a cohort, p value, expert identity, or DOI.
