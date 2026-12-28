# Results — shared direction is not universal

![Cross-cohort aggregate host-expression results](figures/cohort-comparison.svg)

The common-gene mapping preserves 270 of 321 ECM-organization genes and 818 of 1,145 innate-immune genes in Reactome release 99, plus all four duct-associated marker candidates. The large curated sets are not equivalent to the small marker panels in 014–015.

| Fixed contrast | ECM Δ z | Innate immune Δ z | Duct proxy Δ z |
|:--|--:|--:|--:|
| HCV cirrhosis vs normal, GSE14323 | +0.345* | +0.107 | +1.839* |
| Cirrhosis vs normal, GSE6764 (13 vs 10, mixed HCC context) | +0.243 | +0.076 | +0.905 |
| HCC-free cirrhosis vs normal, GSE6764 (3 vs 10) | +0.373 | +0.195 | +1.286 |
| PDAC matched, GSE28735 | +0.359* | +0.267* | +0.798* |
| PDAC archived matched, GSE15471 (QC unresolved) | +0.398 | +0.315 | +0.894 |
| CVH F4 vs F0–2, GSE276114 (CPM) | −0.007 | −0.266* | +0.649 |
| MASLD F4 vs F0–2, GSE276114 (CPM) | +0.358* | +0.042 | +1.251* |

*BH q < 0.05 across 12 primary inference tests. Unstarred rows in the descriptive cohorts have no p-value, not a failed significance test. The case/control scores are standardized within each contrast, not comparable cross-cohort effect sizes.*

In the initial HCV cirrhosis comparison, the broad innate immune set is not significant (q=0.082), even though the small immune-cell-associated panel in 014 was significant. Conversely, the broad innate immune set is positive in the primary paired PDAC cohort (q=0.000105), while the small PDAC immune-marker panel in 015 was not significant. Thus the two definitions answer different expression questions; neither establishes a particular immune-cell fraction.

The ECM association is positive across both initial disease contexts and separate descriptive datasets. Excluding the prior selected markers leaves 264 ECM and 816 immune genes and preserves the primary sign/significance patterns. This reduces dependence on the initial hand-picked markers but does not demonstrate a common disease mechanism.

## Strong counterexample: normalization alters the viral-hepatitis fibrosis-stage contrast

![RNA-seq scaling sensitivity](figures/normalization-sensitivity.svg)

| GSE276114 CVH contrast | CPM delta (BH q) | Median ratio delta (BH q, sensitivity family) |
|:--|:--|:--|
| ECM organization | −0.007 (0.958) | +0.246 (0.0299) |
| Innate immune system | −0.266 (0.0290) | +0.083 (0.144) |
| Duct-associated proxy | +0.649 (0.0951) | +0.864 (0.0299) |

This dataset makes it particularly unsafe to describe the shared ECM association as universal or treat RNA-seq score direction as normalization-invariant. The broader ECM and immune scores change sign under two reasonable scaling choices, without changing the included samples or gene-set membership. The MASLD ECM and duct directions remain positive under both; the innate immune direction stays positive but has no corrected evidence of a group difference.

The scaling families have distinct assumptions about RNA-composition shifts and cannot adjudicate true absolute transcript abundances. The sensitivity q-values are adjusted among six normalization-sensitivity tests, not the same 12-test primary family. The large CVH stage groups include mixed viral etiologies and potentially different acquisition contexts. This is a methodological warning supported by actual reanalysis, not evidence that HCV suppresses or activates a pathway, nor proof that one normalization is superior. The RNA-seq contrast compares earlier fibrosis with F4 rather than normal tissue with cirrhosis.

Prior studies already describe ECM, inflammation and composition changes in fibrosis and PDAC, including the original [Yang study](https://doi.org/10.1016/j.xcrm.2025.101935) and [Badea study](https://pubmed.ncbi.nlm.nih.gov/19260470/). This note does not claim novelty of those biological associations. The useful result is the explicit contrast/coverage/normalization audit and the counterexample. Next steps require independently measured RNA composition or appropriately validated sensitivity controls, virus etiology and tissue procurement labels, absolute-expression reference where available, and specimen-level tissue composition. No therapy, clinical prediction, causal inference or intervention is justified.
