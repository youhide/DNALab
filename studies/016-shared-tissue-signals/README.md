# 016 — Shared tissue-expression patterns and normalization sensitivity

**Question:** Do the broader curated extracellular-matrix and innate immune expression sets support the small marker-panel observations from 014–015, and do those signs survive independent cohort and normalization choices?

![Cross-cohort expression estimates](figures/cohort-comparison.svg)

## Prespecified measurement

Use two human host gene sets from the **Reactome release 99** [NCBI gene-to-pathway mapping](https://reactome.org/download/99/NCBI2Reactome_All_Levels.txt): [Extracellular matrix organization, R-HSA-1474244](https://reactome.org/content/detail/R-HSA-1474244) and [Innate immune system, R-HSA-168249](https://reactome.org/content/detail/R-HSA-168249). Include the original four-gene duct-associated marker proxy from 014–015 as a third comparison. This is not a validated estimate of cell composition, protein activity, or pathway flux.

Keep unique human Entrez-to-symbol mappings common across all three microarray platforms and measured in the RNA-seq input. Exclude constant genes using pooled variance in each fixed sample comparison and require coverage in every dataset. This coverage restriction uses no case/control direction or p-value. Median-collapse array probes per Entrez ID. For RNA-seq, use log2(CPM + 0.5) of deposited estimated counts (fractional counts are retained), with an alternative median-of-ratios scaling factor and the same dimensionless pseudocount as sensitivity. For each fixed comparison, standardize each gene across the included samples, then average gene z-scores equally within each set. This does **not** implement standard enrichment testing or a clinical signature. Different cohorts and technologies prohibit direct comparison of numerical magnitudes.

## Datasets and contrasts

- GSE14323: 41 HCV-associated cirrhosis vs 19 normal liver, same platform, as in 014 (primary inference).
- [GSE6764](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE6764), [Wurmbach et al. 2007](https://pubmed.ncbi.nlm.nih.gov/17393520/): 13 cirrhotic vs 10 normal liver samples; only three cirrhotic source labels explicitly say no HCC. Report the 13-sample comparison and the three-sample subset separately as descriptive only; tumor and dysplastic tissue are excluded. The broader group has mixed HCC context and may not represent independent subjects.
- GSE28735: 45 matched PDAC tumor/non-tumor pairs (primary inference); GSE15471: 36 archived paired samples with technical replicates aggregated, unresolved original QC omission, descriptive only. See 015 for detailed source and caveats.
- [GSE276114](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276114), [Yang et al. 2025](https://doi.org/10.1016/j.xcrm.2025.101935): independently authored liver gene-level estimated-count matrix, 177 deposited samples. Compare F4 vs F0–2 separately in chronic viral hepatitis (CVH, 58 vs 13 samples) and MASLD (42 vs 26 samples). CVH does **not** identify HCV-only participants; the matrix lacks finer virus etiology, individual procurement type, HCC context and other covariates. Do not group different etiologies or estimate disease-specific causal effects. The published source includes explants and biopsies; group-dependent procurement and tissue composition remain plausible confounders. F3 samples and ARLD samples are not included in these two fixed stage contrasts.

Only public processed human host-expression matrices and pathway annotations are used. No patient rows, viral genomic material, clinical outcome scores or individual clinical predictions are published. Sources from 014 and 015 reuse their hash-verified inputs; new downloads have pinned checksums in [inputs.json](inputs.json).

## Statistics and sensitivity

For primary group contrasts, use Welch unequal-variance differences of mean scores and pointwise 95% CIs; matched PDAC uses paired differences. Apply Benjamini–Hochberg to the 12 primary set/cohort tests (three sets across four inference contrasts); this is an exploratory family and gene sets may overlap. Source-level independence assumptions apply to the published samples, not the constituent genes. The independent descriptive cohorts have no p-values. Their ranges show fixed-score leave-one-out estimates, not uncertainty intervals. The 13 and three GSE6764 analyses overlap and are not independent findings.

Repeat the primary comparisons after omitting the earlier marker genes from the two Reactome sets, keeping the duct proxy unchanged; this tests dependence on the starting marker panels. For RNA-seq repeat under median-ratio scaling. Adjust within each sensitivity family, not selectively report one normalization as definitive. Documentation and results identify where the sign or statistical interpretation changes.

## Reproduce

```sh
python studies/016-shared-tissue-signals/analyze.py
(cd studies/016-shared-tissue-signals && python -m unittest -v)
python studies/016-shared-tissue-signals/analyze.py --offline
```

Use root pinned dependencies. The Reactome mapping is a 94 MB cache input; no original input is committed. See [results](RESULTS.md).
