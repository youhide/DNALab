# 020 — Paired liver host-expression observations and recovery metadata audit

**Question:** Do broad host tissue-expression scores change soon after an existing HCV therapy, and does a separate year-one nonviral fibrosis biopsy archive support an unambiguous link to tissue recovery?

![Paired host liver expression](figures/paired-host-scores.svg)

A molecular change, a biopsy measure, and clinical recovery are different estimands. See the [clinical evidence map](../019-regression-evidence-map/). This study uses only archived human host-expression measurements. It does not study viral genomic material, viral mechanisms, treatment optimization, or patient-level predictions.

## Sources and timepoints

- [GSE70779](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70779), [Meissner et al. 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5021171/): human liver Affymetrix Gene 2.0 ST array, paired pretreatment and immediate end-of-treatment (EOT) biopsies. The original clinical description has ten participants; the deposited mRNA matrix contains 18 arrays, **nine reciprocal pairs**, confirmed using the explicit paired-mate metadata fields. The biopsies are immediate EOT, **not the later SVR timepoint or long-term fibrosis-regression measurements**. The clinical series includes mixed treatment courses and underlying stages; we do not classify treatment response, compare regimens or interpret individual outcomes. The absence of a fibrosis endpoint in this matrix prevents direct measurement of structural regression.
- [GSE175448](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175448), human nonviral fatty-liver fibrosis tissue, archived trial-derived gene-level counts from baseline and year one. The source sample-description records permit exact pairing (19 individuals, 38 specimens). This is a different indication and timeframe, not HCV validation. The archived selection and inconsistent metadata discussed below preclude treatment-specific inference.
- Use the archived processed mRNA expression/count matrices only. Map GPL16686 array IDs via [Bioconductor hugene20sttranscriptcluster.db](https://doi.org/10.18129/B9.bioc.hugene20sttranscriptcluster.db) v8.8.0, reading only its SQLite annotation data and retaining non-multiple, unique positive gene-ID assignments. Reuse the GPL570 annotation and Reactome release 99 mapping from 015–016 for consistent Entrez/symbol mapping. Every new input is pinned by SHA-256 in [inputs.json](inputs.json). No original sample rows, clinical identifiers, expression records or raw sequencing reads are published.

## Metadata issue that must not be silently corrected

GSE175448's series description refers to 10 improving and nine non-improving individuals in a treatment context. In the 38 publicly deposited sample records, explicit paired descriptions identify 19 individuals with one baseline and one year-one sample each. The post-treatment fibrosis-improvement field instead labels **seven improved and 12 not improved**. Moreover, the paired descriptions contain nine pairs with a `drugA` code and ten with placebo-coded descriptions. Those are archival labels, not a verified mapping to the randomized treatment allocation or trial protocol; no arm-specific outcomes are calculated.

The discrepancy may reflect a selection, annotation, coding or reporting distinction, which cannot be resolved from this dataset alone. We document both statements in [aggregate metadata QC](results/metadata-audit.json), report the 19 archive pairs as a descriptive group, and retain the seven/12 groups only as deposited-label sensitivity. **Do not calculate treatment efficacy, clinical improvement incidence, or a marker-based response classifier from these records.**

## Measurements

- Prespecify human [Reactome ECM organization R-HSA-1474244](https://reactome.org/content/detail/R-HSA-1474244), plus the hepatocyte-associated and duct-associated illustrative marker panels from 014. No genome-wide target ranking or pathogen-response pathways are tested. Keep uniquely mapped common genes measured with pooled nonzero variance in both datasets and scaling versions.
- Median-collapse the deposited array features by Entrez ID. Use their supplied normalized values as deposited; a per-gene rank sensitivity addresses scale dependence. For the separate estimated-count archive, use log2(CPM+0.5), with median-of-ratios scaling as sensitivity. Standardize genes over samples **separately within each source**, then average gene z-scores in each set.
- Calculate the within-pair difference (later minus baseline). For nine HCV pairs, report mean delta, pointwise 95% t intervals and an exhaustive two-sided 512-combination sign-flip test of mean paired change, BH-adjusted over the three fixed scores. This assumes independent subject pairs and symmetric null paired differences; no untreated counterfactual, no causal effect. Rank sensitivity is a separate three-test family.
- For nonviral year-one data, report only means and fixed-score leave-one-pair-out ranges, including both deposited-label groups. These are not confidence intervals; do not use subgroup differences as proof of a predictor. No clinical inference or p-values are computed for this archive.

Tissue capture, inflammation, stage, composition, sampling intervals and batch can change a bulk expression score. Scores are not measured collagen, fibrosis stage, tissue function or clinical recovery. Different cohorts and scales prohibit direct comparison of effect magnitudes.

## Reproduce

```sh
python studies/020-paired-recovery/analyze.py
(cd studies/020-paired-recovery && python -m unittest -v)
python studies/020-paired-recovery/analyze.py --offline
```

Use pinned root dependencies. Source inputs stay in the local verified cache. See [results](RESULTS.md).
