# 004 · Trp53 in mouse hematopoietic stem/progenitor cell expression

**Status:** independent public animal dataset, computational reanalysis only

## Question

Does an independent nonhuman animal transcriptome show a p53-associated difference in DNA damage response, and how variable are the observations across deposited replicates?

This study uses data from different investigators and a different organism than studies 001–003. It is not an animal experiment, a disease intervention, or a test in humans.

## Published experiment and data provenance

- Tung et al. (2021), *Cell Death & Disease*, [doi:10.1038/s41419-021-04202-9](https://doi.org/10.1038/s41419-021-04202-9), [full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC8501024/).
- [GEO GSE171691](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE171691), bulk RNA-seq of *Mus musculus* hematopoietic stem and progenitor cells (HSPCs) sampled from bone marrow. The original dataset includes wild type and Trp53-null, each untreated or sampled three hours after published DNA damage exposure.
- 12 deposited libraries: three sample-level RNA-seq replicates in each of four groups. The archived metadata identifies the replicates and cell type; our analysis uses libraries as units and does not infer a specific animal count or assume one library is exactly one animal.
- Author-provided featureCounts gene count summaries in the public GEO supplementary archive (not raw sequence reads). We verify both downloaded objects against SHA-256 in [inputs.json](inputs.json), read expected small gzip members without extracting archive contents, and verify sample-to-file alignment against titles and accessions.

## Method

- Validate all 23,366 genes × 12 libraries and the complete factorial design.
- Normalize by the same median-of-ratios implementation used in study 001, from the 14,578 genes positive across every sample. Filter to 13,753 genes with ≥5 raw counts per million in at least three libraries, matching the inclusion concept in the original publication. Do not reproduce the original paper's TMM/edgeR differential-expression model or quantile normalization.
- Calculate mean log₂(normalized count + 1) in each group. Define WT response = WT irradiated minus WT untreated, and KO response analogously; the descriptive interaction is WT response minus KO response. This is a difference of **means of logs**, not the log of arithmetic mean ratios used for the plant studies.
- For the six previously defined mammalian marker names, estimate an unadjusted exploratory 95% interval for the interaction using independent-group variance contributions (sum of each group variance divided by three) and Welch–Satterthwaite degrees of freedom. The approximation assumes independent libraries and roughly Gaussian transformed measurements; small samples, batch effects and possible shared biological origins limit validity. These are not a significance analysis or simultaneous intervals.
- Use exploratory PCA of centered log-transformed normalized counts for retained genes. Report all six marker results, without selecting only those that agree with earlier work.

## Measured results

![Actual mouse sample marker expression](figures/marker-replicates.svg)

![Within-study interaction contrasts with exploratory intervals](figures/interaction-contrasts.svg)

| Marker | WT response | KO response | WT − KO interaction |
|---|---:|---:|---:|
| Cdkn1a | +6.206 | +1.979 | +4.228 |
| Mdm2 | +2.965 | -0.148 | +3.112 |
| Plk1 | -2.077 | -1.341 | -0.736 |
| Aurkb | -1.211 | -0.141 | -1.070 |
| Rad51 | +0.032 | +0.111 | -0.079 |
| Brca1 | -0.529 | -0.248 | -0.281 |

Mdm2 shows a strong positive WT response, markedly smaller in KO. Cdkn1a has a similar direction but substantial variability, including one untreated WT library with zero reads. Its exploratory interval includes zero. Plk1 and Aurkb response differences are negative in direction but their intervals also include zero. Rad51 and Brca1 show modest interaction magnitudes in this particular cellular context; this is not evidence of absent repair activity.

The aggregate descriptive twofold log-effect threshold includes 3,479 WT genes and 1,196 KO genes. These values are not differential-expression calls, and they must not be equated with the paper's filtered gene lists or significance counts.

![Mouse sample structure](figures/sample-pca.svg)

PC1 and PC2 account for 49.27% and 12.13% of variance in our transform. This is not the original publication's PCA because preprocessing differs. Assigned library count totals ranged from 7.39 to 25.89 million.

Generated tables: [marker contrasts](results/marker-contrasts.csv), [individual marker measurements](results/marker-samples.csv), [sample quality](results/sample-qc.csv), [summary](results/summary.json).

## Reproduce

```sh
python -m pip install -r requirements.txt
python studies/004-mouse-trp53-hspc/analyze.py
(cd studies/004-mouse-trp53-hspc && python -m unittest -v)
```

For a checksum-verified cache replay, append `--offline`. Four tests verify interaction arithmetic and uncertainty symmetry, rejection of missing replicates, checksum failures and full real count/metadata alignment. Tested with Python 3.12.16, pinned NumPy/pandas/Matplotlib/SciPy.

## Limitations

- An independent **published dataset** is not an independent replication of the specific Arabidopsis or human-cell-line studies, because organism, tissues, conditions, sampling time and technology differ.
- Genotype, cell composition, experimental background, two sequencing runs and other covariates may contribute. The metadata described the WT and KO strains separately; the analysis cannot isolate genetic-background or developmental effects.
- The authors' study includes extensive additional evidence beyond RNA abundance; we only reanalyze the public count summaries. We do not evaluate pharmacological targets, animal survival, human treatment, or causality.
- The six genes form a small prior marker set, not an exhaustive pathway analysis. Gene-name capitalization alone is not proof of cross-species orthology; any synthesis requires documented orthology and pathway-context checks.
