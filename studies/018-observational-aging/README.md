# 018 — Human skeletal-muscle aging: cross-cohort measurement audit

**Question:** Are age-associated expression patterns in three broad curated gene sets consistent across normal adult muscle cohorts, and how sensitive are the estimates to sex adjustment and RNA-seq normalization?

![Aggregate age-associated score estimates](figures/age-associations.svg)

Age is not lifespan, remaining lifespan or healthspan. This study measures cross-sectional associations in archived expression data, not interventions or effects on longevity.

## Sources

- [GSE164471](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164471), [Tumasian et al. 2021](https://doi.org/10.1038/s41467-021-22168-2): skeletal muscle biopsies (vastus lateralis) from 53 healthy adult individuals, ages 22–83. Deposited annotated gene-level counts and public age/sex labels; 33 male, 20 female.
- [GSE38718](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE38718): resting biceps biopsies, young adults ages 19–28 and older adults 65–76. Four older and seven younger participants in each sex group (22 total). RMA-normalized microarray expression. The series metadata provides age categories rather than continuous age.
- [GSE5086](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE5086), transcriptional profile of aging human muscle: 81 surgically acquired muscle samples. Restrict to adults at least 20 years of age and rectus abdominis anatomy (62 included); do not equate the surgical convenience cohort with the healthy biopsy cohort. Source-normalized dChip intensity is transformed by log2(x+1).
- Human Reactome release 99 pathways for [ECM organization](https://reactome.org/content/detail/R-HSA-1474244), [innate immune system](https://reactome.org/content/detail/R-HSA-168249) and [respiratory electron transport](https://reactome.org/content/detail/R-HSA-611105), chosen before expression contrasts. The first two link to the earlier inflammatory/tissue-composition studies; the third is motivated by prior aging-muscle primary studies, not selected from a genome-wide search.

All new sources have immutable SHA-256 checks in [inputs.json](inputs.json); platform and curated pathway mapping reuse 015 and 016 verified downloads. No sample-level rows, individual ages, genotypes, raw sequencing reads or personal records are redistributed. Only group-level sample counts and aggregate model outputs appear here.

## Measurement and inference

1. Restrict to the unique human Entrez/symbol mapping of GPL570 and unique named protein-coding loci in the RNA-seq archive. Require genes measured and nonconstant in all three cohort matrices, determined without case/control direction or p-value filtering. Aggregate array probes by median per gene.
2. Normalize RNA-seq counts by library size to CPM, log2(CPM+0.5), with median-ratio scaling as a sensitivity (same median library scale and pseudocount). Standardize each gene within each cohort, then average across each curated set. These are expression composites, not activity or biological age measures.
3. Regress the panel score on chronological age in decades and deposited binary sex for each continuous-age cohort separately. In GSE38718 use older vs young category with sex as an additive adjustment. The primary result is the age/group coefficient with HC3 sandwich standard errors and pointwise 95% approximate t intervals; all nine primary p-values are BH-adjusted together. Sensitivity compares unadjusted estimates (nine tests) and alternate RNA scaling (three tests), with separate BH families. HC3 addresses unequal residual variance but not confounding, nonlinearity, measurement error or cohort selection.
4. The cross-cohort comparison is directional only. Different anatomy, procurement, platform, age distribution and cohort composition prohibit pooling or directly comparing effect magnitudes. No sex-specific effects are established by the simple adjustment. Age and reported sex used here do not capture physical activity, body composition, medical selection, batch, medications or actual muscle-cell composition. No causal claim or clinical inference follows from either positive or negative association.

## Reproduce

```sh
python studies/018-observational-aging/analyze.py
(cd studies/018-observational-aging && python -m unittest -v)
python studies/018-observational-aging/analyze.py --offline
```

Use the pinned root scientific requirements. See [results](RESULTS.md) and [comparative longevity context](LONGEVITY_CONTEXT.md) for why naturally long-lived animals warrant separate, matched-tissue research.
