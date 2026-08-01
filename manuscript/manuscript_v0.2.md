# Pre-specified endocrine–bone axis activity and cross-cohort reproducibility in diabetic osteoporosis: an evidence-graded public transcriptome reanalysis

**Authors:** Jingshi Pan^1, Lingtao Ding^1, Haixiang Ding^1*

^1 Department of Trauma Surgery, Affiliated Hospital of Jiangnan University, 1000 Hefeng Road, Wuxi, Jiangsu Province 214000, China

*Corresponding author: Haixiang Ding; haixiangding001@gmail.com

**Manuscript status:** internal English draft v0.2. Not yet submission-ready. Author metadata and declarations have been populated from author-provided documents; the permanent code archive and DOI are now available, while direct-DOP external validation and final submission QA remain unresolved.

## Abstract

Public transcriptomes rarely capture diabetes and osteoporosis in the same human cohort. We performed a pre-specified, evidence-graded reanalysis separating direct diabetic osteoporosis (DOP) discovery from diabetes-only and low-bone-mineral-density (BMD) proxy evidence. Six KEGG gene sets were scored in a small direct-DOP matrix, two diabetes-related datasets, two low-BMD datasets, and a human bone single-cell reference sample. Group contrasts used exact permutation tests, uncertainty intervals, and within-pathway multiple-testing correction. The endoplasmic-reticulum-stress proxy was directionally positive in the direct-DOP dataset, the initial diabetes and low-BMD proxy contrasts, and a T2D-serum osteogenic-cell context (GSE180504; n = 2 per group). It was slightly negative in the menopause-adjusted GSE56815 low-BMD contrast (40 versus 40 women). No pathway retained a false-discovery-adjusted q value below 0.05. The datasets used for orthogonal validation did not contain the combined DOP phenotype and therefore cannot substitute for an independent direct-DOP cohort. These results support hypothesis generation and reproducible public-data analysis, not a diagnostic signature, causal mechanism, or therapeutic target.

**Keywords:** diabetic osteoporosis; type 2 diabetes; insulin signalling; AGE-RAGE; Wnt; endoplasmic reticulum stress; bone remodelling; public transcriptome; reproducibility

## Introduction

Diabetes and skeletal fragility are increasingly studied as interconnected metabolic and musculoskeletal phenotypes. Chronic hyperglycaemia can alter immune-cell state, glycation-related signalling, oxidative and proteostatic stress, and the balance between bone formation and resorption [18–23]. These mechanisms provide a biological rationale for examining endocrine–bone signalling rather than treating diabetes and osteoporosis as independent transcriptomic problems. Nevertheless, transcriptome datasets that simultaneously record T2D and osteoporosis phenotypes remain uncommon.

Most public-data studies therefore combine datasets with incomplete phenotype overlap. A recent direct human study of the diabetes–osteoporosis nexus reported Normal, DM, and DMOP samples and deposited a small RNA-sequencing matrix as supplementary material [1]. Other studies have used independent GEO cohorts to analyse diabetes, osteoporosis, or low BMD separately [2–4]. Integrated analyses have suggested candidate genes and pathways in type 2 diabetes-associated osteoporotic fracture [5], while more recent bulk and single-cell studies have combined disease-proxy datasets with computational feature selection and cell-level interpretation [6]. Direct human mechanistic work has also implicated impaired insulin–Wnt signalling in the osteogenic potential of bone-marrow stromal cells from people with T2D [7]. The biology of insulin action, Wnt signalling, AGE-modified collagen, osteoclast differentiation, and RANKL/OPG signalling provides context for the six pre-specified pathway families [24–29]. These studies establish biological plausibility but also highlight a methodological problem: agreement between diabetes and osteoporosis proxy cohorts cannot be assumed to represent direct DOP biology.

The present study addresses this problem by pre-specifying an evidence hierarchy. Direct human DOP data are treated as a discovery tier. Independent T2D and low-BMD datasets are treated as proxy tiers and are never relabelled as direct DOP validation. A human femoral-head single-cell dataset is used only as a reference-atlas localization layer. The primary endpoint is the direction and reproducibility of pre-specified gene-set activity, rather than unrestricted machine-learning feature selection, diagnostic modelling, or hub-gene nomination.

We asked whether insulin/IGF-related signalling, Wnt/β-catenin signalling, AGE-RAGE signalling, stress-response proxies, and bone-remodelling gene sets show coherent activity directions across the direct-DOP discovery dataset and the two proxy cohorts. We hypothesized that some endocrine–bone axis directions would be shared across tiers, but that tissue and phenotype differences would prevent all pathways from showing consistent replication.

## Results

### Evidence tiers and data acquisition

The study design comprised six source layers organized into direct discovery, proxy, orthogonal validation, and reference-localization classes (Fig. 1). The direct-DOP discovery layer was the RNA-sequencing supplement from a published human study [1]. Its nine columns were structured as Normal (n = 3), T2D (n = 3), and DMOP (n = 3). GSE156061 contained five controls and five people with T2D profiled in CD14+ monocytes [2]. GSE62402 contained five high-hip-BMD and five low-hip-BMD subjects profiled in peripheral-blood monocytes [3]. GSE180504 supplied a T2D-serum osteogenic-cell context [14,16], and GSE56815 supplied a larger low-BMD monocyte layer [15,17]. Because none of the latter four cohorts contained the combined DOP phenotype, they were explicitly classified as proxy or orthogonal validation layers rather than direct DOP validation.

The GSE62402 matrix-column mapping was audited against the official GSM sample records using the first probe value. The five `ams_D` columns matched the low-BMD samples and the five `ams_G` columns matched the high-BMD samples. A data-acquisition manifest records the source URLs, local files, integrity status, and SHA-256 fingerprints for all files used or excluded in the first-pass analysis.

### Pre-specified pathway activity directions

Six KEGG-derived gene sets were analysed: insulin signalling, Wnt/β-catenin signalling, AGE-RAGE signalling in diabetic complications, FOXO stress signalling as a stress-response proxy, protein processing in the endoplasmic reticulum as an ER-stress proxy, and osteoclast differentiation [8–13]. Gene-set sizes ranged from 100 to 177 genes before expression-based filtering. Between 46 and 167 genes per set were represented in the three analysed datasets after gene-symbol matching.

The primary contrast was DMOP minus Normal in the direct-DOP dataset. The corresponding proxy contrasts were T2D minus Control in GSE156061 and Low BMD minus High BMD in GSE62402. The ER-stress proxy was positive in all three contrasts. This remains a transcript-level hypothesis; experimental work indicates that controlled ER stress can influence osteoblast differentiation [31], while human type 2 diabetes bone data connect reduced canonical Wnt signalling with AGE burden and reduced bone strength [32]. AGE-RAGE, FOXO stress, and insulin-signalling directions were positive in the direct-DOP and T2D-proxy contrasts but negative in the low-BMD proxy. Wnt/β-catenin was negative in the direct-DOP and low-BMD contrasts but positive in the T2D proxy. Osteoclast-differentiation activity was positive in direct DOP, negative in GSE156061, and close to zero in GSE62402 (Table 1).

### Exact permutation and bootstrap checks

The direct-DOP sample size limited inferential resolution. Exact two-sided permutation p values for the six pre-specified pathways ranged from 0.20 to 1.00 in the DMOP-versus-Normal contrast, and all corresponding six-pathway Benjamini–Hochberg q values were at least 0.72. In GSE156061, the smallest exploratory exact p values were 0.0397 for Wnt/β-catenin and 0.0476 for the ER-stress proxy, but their q values were 0.127. No pathway retained q < 0.05 in that contrast. In GSE62402, all q values were at least 0.50. Bootstrap 95% intervals were broad and crossed zero for most contrasts, including the direct-DOP ER-stress proxy (Table 2).

The direct-DOP effect vector showed a weak negative Spearman correlation with the T2D-proxy effect vector (rho = −0.257, exploratory p = 0.623) and a stronger positive correlation with the low-BMD-proxy effect vector (rho = 0.771, exploratory p = 0.072). Because each correlation used only six pathway-level observations, these values should be interpreted as descriptive patterns rather than replication statistics.

### Orthogonal public validation layers

Two additional public datasets were analysed to test whether the pre-specified pathway directions were detectable in biologically related but non-equivalent settings. GSE180504 measured human bone-marrow stromal cells undergoing osteogenic differentiation in lean or T2D serum. In the T2D-serum-versus-lean-serum contrast (n = 2 versus 2), the ER-stress proxy was positive (mean activity difference, 0.419), while insulin/IGF, Wnt/β-catenin, AGE-RAGE, FOXO, and osteoclast-differentiation proxies were not supported by the exact permutation analysis; all six pathway q values were 0.667. The sample size limits the interpretability of both p values and intervals.

GSE56815 provided a larger low-BMD proxy layer comprising 40 high-hip-BMD and 40 low-hip-BMD women. After adjustment for menopausal status, the six pathway effects were small; the largest positive effect was observed for Wnt/β-catenin (0.048), and the ER-stress proxy was slightly negative (−0.025). All six adjusted q values were 0.985. The direction-vector correlations with the direct-DOP contrast were exploratory (rho = 0.486 for GSE180504 and rho = −0.600 for GSE56815; six pathways each) and were not treated as replication tests. Neither dataset contains the combined DOP phenotype; both are therefore orthogonal validation layers rather than independent direct-DOP cohorts.

### Preliminary localization in a human bone reference atlas

The verified GSE169396 S1 matrix contained 5,538 cells, of which 5,131 passed predefined basic quality-control thresholds (library counts ≥500, detected genes ≥200, and mitochondrial fraction ≤20%). Marker-assisted coarse labels assigned cells to osteoclast/monocyte, B-cell, T-cell, NK-cell, endothelial, osteoblastic/stromal, chondrocyte, or unresolved categories. Osteoclast/monocyte-labelled cells had the highest mean osteoclast-differentiation score among the coarse categories. Osteoblastic/stromal-labelled cells showed higher relative AGE-RAGE and ER-stress proxy scores, while the chondrocyte category contained only eight cells and was not used for biological inference.

The remaining three GSE169396 matrix files were interrupted during download and failed gzip integrity checks. Consequently, the atlas analysis is reported as single-sample reference localization and not as a four-sample cell-type validation.

## Discussion

This evidence-graded public-data analysis identified a candidate pattern rather than a validated molecular signature. The ER-stress proxy was directionally positive in the direct-DOP discovery dataset and both proxy contrasts. That pattern is biologically plausible because chronic metabolic stress can affect proteostasis, inflammatory signalling, and osteogenic cell state. However, the direction alone is insufficient to establish pathway activation, because the analysis used transcript-level gene-set summaries rather than protein measurements, functional flux, or perturbation experiments.

The other pathways illustrated why evidence tiers must remain separate. AGE-RAGE, FOXO stress, and insulin signalling were directionally positive in the direct-DOP and T2D proxy but negative in the low-BMD proxy. This may indicate a diabetes-related signal that is not reproduced in a low-BMD blood-monocyte context, or it may reflect differences in tissue composition, platform, sample selection, medications, complications, or normalization. Wnt/β-catenin showed the opposite pattern between the T2D and low-BMD proxies. These discrepancies argue against collapsing the datasets into one pooled “DOP” cohort.

The preliminary reference-atlas localization provides a biological interpretation layer but does not solve the disease-specificity problem. The higher osteoclast-differentiation score in osteoclast/monocyte-labelled cells is consistent with the intended cell-type interpretation of the gene set. The osteoblastic/stromal AGE-RAGE and ER-proxy pattern suggests a candidate cell context for future validation. Yet only one of four GSE169396 samples was verified, marker-based labels were coarse, and the reference tissue was not selected for DOP status. These results should therefore guide follow-up analysis rather than support clinical claims.

The study has several limitations. First, the direct-DOP discovery sample contains only three samples per group, and the available supplementary matrix has limited patient-level metadata. Second, the proxy cohorts differ in tissue, platform, phenotype definition, and likely cell composition. Third, the first-pass analysis used KEGG gene sets and a simple within-dataset activity score; alternative pathway definitions and normalization choices may change the results. Fourth, GSE180504 had only two samples per analysed group, and GSE56815 was a low-BMD monocyte cohort without diabetes status, so neither can replace a direct DOP cohort. Fifth, incomplete public-file acquisition prevented full GSE169396 integration and excluded additional candidate cohorts. Sixth, no experimental, proteomic, or prospective clinical validation was performed.

The main methodological contribution is therefore not a new clinical marker but a transparent analysis boundary for public-data DOP research. By pre-specifying pathways, reporting exact source tiers, excluding incomplete files, and using formal uncertainty checks without overclaiming, this framework can be extended when independent direct-DOP cohorts become available. The current findings nominate ER-stress-related biology for further investigation but do not justify treatment recommendations or diagnostic use.

## Conclusions

In a public human transcriptome reanalysis, an ER-stress proxy was directionally positive in the direct-DOP discovery dataset, the initial diabetes and low-BMD proxy contrasts, and a small T2D-serum osteogenic-cell context. This direction was not reproduced in a larger menopause-adjusted low-BMD monocyte cohort. Other endocrine–bone axis pathways were proxy-dependent, and no pathway survived multiple-testing correction in any contrast. The results support hypothesis generation and reproducible public-data analysis; an independent direct-DOP human cohort remains necessary for clinical or causal interpretation.

## Methods

### Study design and evidence hierarchy

This was a secondary analysis of public third-party transcriptome data. The evidence hierarchy was defined before the first-pass analysis: direct human DOP discovery, T2D proxy, low-BMD proxy, orthogonal validation, and human bone reference-atlas localization. The proxy cohorts were not pooled with the direct-DOP dataset and were not described as direct validation. The gene-set framing follows the general rationale of knowledge-based pathway analysis [33], while multiplicity was controlled using the false-discovery-rate procedure [34].

### Data sources and file verification

The direct-DOP expression CSV and its analysis-code supplement were downloaded from the official Scientific Reports article page [1]. GEO series metadata were obtained from the official NCBI GEO records [2–4,14–17,28–30]. The processed GSE62402 matrix was mapped to official GSM sample records using the first probe value, and the mapping audit was saved as a separate table. Downloaded files were checked using gzip or archive integrity tests and bound to SHA-256 fingerprints in the data-acquisition manifest. GSE100609 and GSE221521 files that failed integrity checks were retained as `.partial` evidence of failed acquisition but were excluded from analysis.

### Expression preprocessing

For the direct-DOP supplement, rows without a usable gene symbol were excluded, duplicate gene symbols were collapsed by the median, and the supplied values were transformed as log2(x + 1). The direct-DOP sample columns were assigned to Normal, T2D, and DMOP according to the source matrix structure. For GSE156061, the supplied count file was parsed by gene symbol, duplicate symbols were collapsed by the median, and log2(x + 1) values were used. GSE62402 was analysed from its processed log2 RMA matrix. GSE180504 used the supplied rlog expression columns; the analysis compared the two T2D-serum and two lean-serum osteogenic cultures. GSE56815 was analysed from its log2 RMA series matrix; GPL96 probes were mapped to the first valid gene symbol, duplicate symbols were collapsed by the median, and low- versus high-BMD activity was estimated with menopausal status as a covariate. Probe identifiers were mapped using the corresponding official platform annotations, and mapping decisions were retained in the code.

### Pre-specified gene sets and pathway activity

KEGG REST pathway records were downloaded for insulin signalling (hsa04910), Wnt signalling (hsa04310), AGE-RAGE signalling in diabetic complications (hsa04933), osteoclast differentiation (hsa04380), protein processing in the ER (hsa04141), and FOXO signalling (hsa04068) [8–13]. For each dataset, each gene was standardized across samples using a within-dataset z-score. Pathway activity was calculated as the mean z-score of represented genes. No gene was selected because of its association with the observed group contrast.

### Statistical analysis

For each pre-specified pathway and contrast, the mean activity difference, exact two-sided permutation p value, and uncertainty interval were calculated. Exact permutation tests enumerated all assignments of the observed samples to the two groups. Percentile bootstrap intervals used 20,000 resamples with seed 20260801 for GSE180504. GSE56815 effects were estimated as the low-BMD coefficient in an ordinary least-squares model adjusted for menopausal status, with model-based 95% confidence intervals. Benjamini–Hochberg adjustment was performed across the six pre-specified pathways within each contrast. Spearman correlations between pathway-effect vectors were reported as exploratory because each correlation contained six observations. No diagnostic model, ROC analysis, causal inference, or drug-prediction analysis was performed.

### Single-cell reference localization

For GSE169396, Cell Ranger-style matrix, feature, and barcode files were used when the compressed matrix passed gzip integrity checks. In the verified S1 sample, cells were retained if library counts were at least 500, at least 200 genes were detected, and the mitochondrial fraction was no greater than 20%. Counts were library-size normalized and log1p transformed, consistent with the general quality-control and normalization considerations for single-cell RNA-seq analyses [35]. Coarse cell categories were assigned by marker-assisted scores for osteoblastic/stromal, osteoclast/monocyte, endothelial, T-cell, B-cell, NK-cell, and chondrocyte markers. Pathway scores were then summarized within coarse categories. This analysis was restricted to reference localization and was not interpreted as DOP disease validation.

### Reproducibility and software

The analysis was implemented in Python using pandas, NumPy, SciPy, statsmodels, and standard-library archive/integrity tools. The exact scripts, source manifest, intermediate tables, and SHA-256 fingerprints are archived in the public release package.

## Data availability

All analysed datasets are third-party public resources. The direct-DOP expression matrix is available as Supplementary Material 2 of Chen et al. [1]. GSE156061, GSE62402, GSE169396, GSE180504, and GSE56815 are available from NCBI GEO under their respective accession codes [2–4,14–17]. The data-acquisition manifest, accession links, processing scripts, result tables, figures, supplementary tables, and integrity fingerprints are permanently archived in the public GitHub repository [TUANZIDING/diabetic-osteoporosis-public-transcriptome](https://github.com/TUANZIDING/diabetic-osteoporosis-public-transcriptome) at release v0.2.1 and in Zenodo (https://doi.org/10.5281/zenodo.21739172). Raw third-party expression files are not redistributed.

## Code availability

The custom Python scripts used for pathway scoring, orthogonal public validation, robustness checks, figure generation, supplementary-table export, and coarse single-cell localization are available at [TUANZIDING/diabetic-osteoporosis-public-transcriptome](https://github.com/TUANZIDING/diabetic-osteoporosis-public-transcriptome), release v0.2.1, archived in Zenodo at https://doi.org/10.5281/zenodo.21739172. The repository excludes raw third-party expression files and author source documents.

## Ethics statement

This study analysed de-identified, publicly available third-party datasets and did not collect new human or animal data. The relevant source studies reported their own ethics and consent procedures. The final submission should retain the exact source-study wording where required by the journal and avoid implying a new institutional review-board determination.

## Competing interests

The authors declare that they have no competing interests.

## Funding

No external funding was received for this study.

## Author contributions

Jingshi Pan contributed to conceptualization, data curation, formal analysis, and drafting of the manuscript. Lingtao Ding contributed to data curation, formal analysis, visualization, and critical revision of the manuscript. Haixiang Ding contributed to conceptualization, methodology, supervision, and critical revision of the manuscript. All authors read and approved the final manuscript.

## Acknowledgements

Not applicable.

## References

1. Chen, R. et al. PRKD2 as a novel target for targeting the diabetes–osteoporosis nexus. *Scientific Reports* **15**, 4703 (2025). DOI: [10.1038/s41598-025-89235-2](https://doi.org/10.1038/s41598-025-89235-2).
2. National Center for Biotechnology Information. GSE156061: Profiling of CD14+ monocytes from humans with Type diabetes and without diabetes. [GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156061).
3. National Center for Biotechnology Information. GSE62402: Integrative Analysis of Transcriptomic and Epigenomic Data to Reveal Regulation Patterns for Osteoporosis Risk. [GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE62402).
4. National Center for Biotechnology Information. GSE169396: Single-cell RNA sequencing of human femoral head in vivo. [GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE169396).
5. Mo, C. et al. Integrated analysis of crucial genes and miRNAs associated with osteoporotic fracture of type 2 diabetes. *BioMed Research International* **2022**, 3921570 (2022). DOI: [10.1155/2022/3921570](https://doi.org/10.1155/2022/3921570). PMID: [35993048](https://pubmed.ncbi.nlm.nih.gov/35993048/).
6. Lin, J. et al. Unraveling the diabetic link to osteoporosis: novel insights from integrative bulk and single-cell transcriptomics. *Journal of the Renin-Angiotensin-Aldosterone System* **26**, 14703203251405957 (2025). DOI: [10.1177/14703203251405957](https://doi.org/10.1177/14703203251405957).
7. Hansen, C. et al. Impaired insulin signaling limits osteogenic potential of bone marrow stromal cells in type 2 diabetes. *European Journal of Endocrinology* **194**, 527–543 (2026). DOI: [10.1093/ejendo/lvag063](https://doi.org/10.1093/ejendo/lvag063).
8. KEGG. hsa04910 Insulin signaling pathway. [KEGG REST record](https://rest.kegg.jp/get/hsa04910).
9. KEGG. hsa04310 Wnt signaling pathway. [KEGG REST record](https://rest.kegg.jp/get/hsa04310).
10. KEGG. hsa04933 AGE-RAGE signaling pathway in diabetic complications. [KEGG REST record](https://rest.kegg.jp/get/hsa04933).
11. KEGG. hsa04380 Osteoclast differentiation. [KEGG REST record](https://rest.kegg.jp/get/hsa04380).
12. KEGG. hsa04141 Protein processing in endoplasmic reticulum. [KEGG REST record](https://rest.kegg.jp/get/hsa04141).
13. KEGG. hsa04068 FoxO signaling pathway. [KEGG REST record](https://rest.kegg.jp/get/hsa04068).
14. Figeac, F. et al. Impaired bone fracture healing in type 2 diabetes is caused by defective functions of skeletal progenitor cells. *Stem Cells* (2022). PMID: [35257177](https://pubmed.ncbi.nlm.nih.gov/35257177/). DOI: [10.1093/stmcls/sxab011](https://doi.org/10.1093/stmcls/sxab011).
15. Zhou, Y. et al. A novel approach for correction of crosstalk effects in pathway analysis and its application in osteoporosis research. *Scientific Reports* **8**, 668 (2018). PMID: [29330445](https://pubmed.ncbi.nlm.nih.gov/29330445/). DOI: [10.1038/s41598-018-19196-2](https://doi.org/10.1038/s41598-018-19196-2).
16. National Center for Biotechnology Information. GSE180504: Impaired bone fracture healing in type 2 diabetes is caused by defective functions of skeletal progenitor cells. [GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE180504).
17. National Center for Biotechnology Information. GSE56815: Transcriptomic analysis of blood monocytes from women with high or low hip bone mineral density. [GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE56815).
18. Napoli, N. et al. Mechanisms of diabetes mellitus-induced bone fragility. *Nature Reviews Endocrinology* **13**, 208–219 (2017). DOI: [10.1038/nrendo.2016.153](https://doi.org/10.1038/nrendo.2016.153).
19. Vestergaard, P. Discrepancies in bone mineral density and fracture risk in patients with type 1 and type 2 diabetes—a meta-analysis. *Osteoporosis International* **18**, 427–444 (2007). DOI: [10.1007/s00198-006-0253-4](https://doi.org/10.1007/s00198-006-0253-4).
20. Saito, M., Kida, Y., Kato, S. & Marumo, K. Diabetes, collagen, and bone quality. *Current Osteoporosis Reports* **12**, 181–188 (2014). DOI: [10.1007/s11914-014-0202-7](https://doi.org/10.1007/s11914-014-0202-7).
21. Saito, M. & Marumo, K. Collagen cross-links as a determinant of bone quality: a possible explanation for bone fragility in aging, osteoporosis, and diabetes mellitus. *Osteoporosis International* **21**, 195–214 (2010). DOI: [10.1007/s00198-009-1066-z](https://doi.org/10.1007/s00198-009-1066-z).
22. Epstein, S. & LeRoith, D. Diabetes and fragility fractures — A burgeoning epidemic? *Bone* **43**, 3–6 (2008). DOI: [10.1016/j.bone.2008.03.017](https://doi.org/10.1016/j.bone.2008.03.017).
23. Rubin, M. R. & Dhaliwal, R. Role of advanced glycation endproducts in bone fragility in type 1 diabetes. *Bone* **178**, 116928 (2024). DOI: [10.1016/j.bone.2023.116928](https://doi.org/10.1016/j.bone.2023.116928).
24. Fulzele, K. et al. Insulin receptor signaling in osteoblasts regulates postnatal bone acquisition and body composition. *Cell* **142**, 309–319 (2010). DOI: [10.1016/j.cell.2010.06.002](https://doi.org/10.1016/j.cell.2010.06.002).
25. Baron, R. & Kneissel, M. WNT signaling in bone homeostasis and disease: from human mutations to treatments. *Nature Medicine* **19**, 179–192 (2013). DOI: [10.1038/nm.3074](https://doi.org/10.1038/nm.3074).
26. Khosla, S. Minireview: The OPG/RANKL/RANK system. *Endocrinology* **142**, 5050–5055 (2001). DOI: [10.1210/endo.142.12.8536](https://doi.org/10.1210/endo.142.12.8536).
27. Boyle, W. J., Simonet, W. S. & Lacey, D. L. Osteoclast differentiation and activation. *Nature* **423**, 337–342 (2003). DOI: [10.1038/nature01658](https://doi.org/10.1038/nature01658).
28. Edgar, R., Domrachev, M. & Lash, A. E. Gene Expression Omnibus: NCBI gene expression and hybridization array data repository. *Nucleic Acids Research* **30**, 207–210 (2002). DOI: [10.1093/nar/30.1.207](https://doi.org/10.1093/nar/30.1.207).
29. Barrett, T. et al. NCBI GEO: archive for functional genomics data sets—update. *Nucleic Acids Research* **41**, D991–D995 (2013). DOI: [10.1093/nar/gks1193](https://doi.org/10.1093/nar/gks1193).
30. Davis, S. & Meltzer, P. S. GEOquery: a bridge between the Gene Expression Omnibus (GEO) and BioConductor. *Bioinformatics* **23**, 1846–1847 (2007). DOI: [10.1093/bioinformatics/btm254](https://doi.org/10.1093/bioinformatics/btm254).
31. Son, H. E., Kim, E. J. & Jang, W. G. Curcumin induces osteoblast differentiation through mild-endoplasmic reticulum stress-mediated such as BMP2 on osteoblast cells. *Life Sciences* **193**, 34–39 (2018). DOI: [10.1016/j.lfs.2017.12.008](https://doi.org/10.1016/j.lfs.2017.12.008).
32. Leanza, G. et al. Bone canonical Wnt signaling is downregulated in type 2 diabetes and associates with higher advanced glycation end-products (AGEs) content and reduced bone strength. *eLife* **12**, e90437 (2024). DOI: [10.7554/eLife.90437](https://doi.org/10.7554/eLife.90437).
33. Subramanian, A. et al. Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. *Proceedings of the National Academy of Sciences USA* **102**, 15545–15550 (2005). DOI: [10.1073/pnas.0506580102](https://doi.org/10.1073/pnas.0506580102).
34. Benjamini, Y. & Hochberg, Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society Series B* **57**, 289–300 (1995). DOI: [10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x).
35. Luecken, M. D. & Theis, F. J. Current best practices in single-cell RNA-seq analysis: a tutorial. *Molecular Systems Biology* **15**, e8746 (2019). DOI: [10.15252/msb.20188746](https://doi.org/10.15252/msb.20188746).

## Table 1. Evidence-tier design and first-pass direction summary

| Tier | Dataset | Human phenotype | Sample size | Role | ER-stress proxy direction |
|---|---|---|---:|---|---:|
| Direct discovery | PRKD2 supplementary matrix | Normal/T2D/DMOP | 3/3/3 | Direct DOP discovery | + |
| Diabetes proxy | GSE156061 | Control/T2D, CD14+ monocytes | 5/5 | Diabetes-only proxy | + |
| Low-BMD proxy | GSE62402 | High/low hip BMD, blood monocytes | 5/5 | Bone-only proxy | + |
| Orthogonal diabetes-bone-cell context | GSE180504 | T2D-serum vs lean-serum osteogenic cultures | 2/2 | Contextual validation | + |
| Orthogonal low-BMD proxy | GSE56815 | High/low hip BMD, blood monocytes | 40/40 | Larger low-BMD validation layer | − |
| Reference localization | GSE169396 S1 | Human femoral-head cells | 5,538 raw cells; 5,131 retained | Cell-context reference | Not a disease contrast |

## Table 2. Exploratory robustness summary

| Contrast | Pathway with smallest exact p | Exact p | BH q | Interpretation |
|---|---|---:|---:|---|
| DMOP vs Normal | Osteoclast differentiation | 0.200 | 0.720 | No pathway retained multiple-testing support |
| T2D vs Control | Wnt/β-catenin | 0.0397 | 0.127 | Exploratory only; not significant after adjustment |
| Low BMD vs High BMD | AGE-RAGE / Wnt tie for smallest | 0.1667 | 0.500 | No pathway retained multiple-testing support |

## Figure legends and supplementary outputs

**Figure 1. Evidence-graded study design.** Direct DOP discovery is separated from diabetes-only and low-BMD-only proxy tiers, with GSE180504 and GSE56815 shown as orthogonal public validation layers. GSE169396 S1 is shown as a reference-localization layer and is explicitly not direct DOP validation. The six pre-specified gene sets were scored within each dataset, followed by exact permutation tests, uncertainty intervals, multiple-testing correction, and evidence-graded interpretation.

**Figure 2. Pre-specified pathway activity contrasts.** Heatmap of mean activity differences for the direct-DOP, T2D-proxy, and low-BMD-proxy contrasts. Positive values indicate higher activity in the first-named group. The columns are not pooled because the cohorts differ in phenotype, tissue, and platform.

**Figure 3. Preliminary reference-atlas localization in verified GSE169396 S1.** Mean log1p pathway activity by coarse cell category after predefined cell-level quality control. The eight-cell chondrocyte category is displayed for transparency but was not used for core biological inference. This figure is a reference localization and not a DOP disease-validation result.

**Supplementary Table S1:** All pathway effects, bootstrap intervals, exact permutation p values, BH q values, and direction signs.

**Supplementary Table S2:** Public data-acquisition manifest, official source links, status, and SHA-256 fingerprints. Local absolute paths are intentionally omitted from this public-facing table.

**Supplementary Table S3:** KEGG gene-set membership and genes present in each analysed dataset.

**Supplementary Table S4:** Orthogonal public validation statistics for GSE180504 and GSE56815, including sample sizes, effect estimates, uncertainty intervals, exact or model-based p values, and six-pathway BH q values.
