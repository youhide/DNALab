# 014 — Host liver expression and HCV-associated fibrosis

**Observational public-data reanalysis.** Do changes seen in bulk cirrhotic liver agree with changes in specific tissue compartments at different fibrosis severity? This is a question about the measured human host transcriptome, not about viral replication, diagnosis or intervention.

![Aggregate liver expression panel contrasts](figures/host-panel-summary.svg)

## Sources

- Mas et al. (2009), [GSE14323](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE14323), [primary article](https://doi.org/10.2119/molmed.2008.00110): cross-sectional liver samples. Primary comparison is 41 HCV-associated cirrhotic vs 19 normal samples on the **same GPL571** platform. Exclude all tumor samples and cirrhotic tissue from individuals with HCC; the second platform GPL96 contains only HCC here and is not needed. Author-supplied RMA-normalized expression. 
- Munshaw et al. (2012), [GSE33650](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE33650), [primary article](https://pubmed.ncbi.nlm.nih.gov/22331678/): independently authored liver parenchyma and portal tract samples from chronic HCV cases with low vs higher Ishak fibrosis scores. GEO explicitly reports exclusion of one high-fibrosis subject, leaving 5 low and 4 high. Each has six hepatic parenchyma (HP) captures and two portal tract (PT) captures: 72 arrays but nine biological units. Custom Brainarray Entrez annotation GPL14877 and RMA expression.
- Download only public processed expression and platform annotation; pin all three files by SHA-256 in [inputs.json](inputs.json). No sample-level expression or clinical rows are published.

## Analysis

The four small annotation-guided marker panels in [panels.json](panels.json) were fixed before computing expression contrasts: extracellular matrix structure, immune-cell-associated, hepatocyte-associated and duct-associated. These are deliberately illustrative sets, **not validated pathway scores, cell-fraction estimators or disease signatures**.

1. For the bulk dataset, use invariant source descriptions and series labels to select only the two planned groups. For each listed gene, require an unambiguous numeric Entrez mapping via GPL571; combine corresponding probes by within-sample median. Repeat using mean probes as a sensitivity analysis.
2. Standardize each measured gene across included expression samples, then average available standardized genes within each panel. For each panel, compare group means with unequal-variance Welch t-test and 95% pointwise CI; adjust the four primary p-values together by Benjamini–Hochberg. Secondary gene-level log2-expression differences and Welch tests are separately BH-adjusted across the 21 mapped genes. Missing genes are not imputed.
3. In GSE33650, map the same genes by Entrez ID. Average captures within subject and anatomical compartment before calculating scores. Standardize within this independent dataset over all 18 subject-compartment summaries; compare low vs high means separately in HP, PT and the within-subject PT-minus-HP contrast. This is descriptive triangulation, not a test of the exact bulk phenotype or a significance analysis with nine subjects.
4. Check that the group labels and source compartment descriptions agree and stage is constant across a subject's captures. One subject label contains differing deposited age values; do not select one or silently correct it. The primary dataset does not provide covariates for age, sex, batch or tissue acquisition site in included matrix characteristics. The donor matching design and small size of GSE33650 do not support a robust adjusted model in this reanalysis.

The comparison is cross-sectional and conditional on available samples; it cannot isolate fibrosis from chronic infection, sample acquisition, composition or other covariates. In particular, normal tissue is not HCV-infected mild fibrosis. The compartment analysis addresses a different comparison, in different participants, with a different platform and capture strategy.

## Reproduce

```sh
python studies/014-hcv-host-fibrosis/analyze.py
(cd studies/014-hcv-host-fibrosis && python -m unittest -v)
python studies/014-hcv-host-fibrosis/analyze.py --offline
```

Use the root pinned requirements. The code retains only aggregate output files. See [results](RESULTS.md) and [CSV tables](results/).
