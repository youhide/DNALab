# 015 — Matched pancreatic tumor/non-tumor host expression

**Question:** Are bulk pancreatic ductal adenocarcinoma (PDAC) tissue-expression differences consistent in two independently authored paired cohorts, when the analysis controls for specimen pairing and distinguishes stromal, immune and epithelial-associated markers?

![Paired panel estimates](figures/paired-panel-summary.svg)

## Source and pairing

- [GSE28735](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE28735), [primary source (PMID 22363658)](https://pubmed.ncbi.nlm.nih.gov/22363658/): 45 matched PDAC tumor and adjacent non-tumor tissue pairs (90 arrays), GPL6244, deposited RMA gene-level expression. This is the primary inference dataset.
- Badea et al. (2008), [GSE15471](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15471), [primary article](https://pubmed.ncbi.nlm.nih.gov/19260470/): 36 matched tumor/non-tumor tissue pairs; 78 arrays include technical duplicates for three pairs, GPL570, deposited RMA expression. The authors report that one pair failed quality control, but the accessible matrix contains all 36 and does not identify the omitted pair in the relevant sample labels. Use the full archived cohort descriptively and report the range across every possible single-pair omission; do not assign inferential significance or claim exact replication of their QC-filtered cohort.
- Verify public processed inputs and platform annotation by SHA-256 in [inputs.json](inputs.json). No survival outcomes, genotype, private metadata, sample rows, raw microarray files or patient-level results are used in the analysis outputs. The only sample-level metadata used are the deposited anonymized pairing and tissue labels; these are not copied to the repository.

## Design

Freeze four small marker panels before viewing contrasts: ECM structure, immune-cell-associated, duct-associated (same candidates as 014), and acinar-associated (illustrative composition marker candidates). Use the intersection of candidates with unique matching numeric Entrez mappings on both platforms: coverage is determined without expression-effect filtering. The [overlap manifest](results/panel-overlap.json) records the 16 measurable genes. These are descriptive scores, not validated cell-type proportions, molecular pathway activities or clinical signatures.

1. Verify the sample title, matching identifier and source tissue labels agree. For GSE28735 there is exactly one tumor and one non-tumor sample per pair. In GSE15471, average technical repeated arrays within tissue/subject first, rather than treating repeated arrays as extra people. Repeat the descriptive checks using single original arrays only.
2. Collapse unambiguous gene probes by median, with mean aggregation as a primary-cohort sensitivity. Standardize each gene separately within each cohort on its matched tissue samples and average standardized values within the panel. Differences are within the same person: tumor minus non-tumor. No between-cohort magnitudes are directly comparable.
3. For the primary 45-pair cohort, calculate mean within-pair difference, 95% pointwise paired t confidence interval and two-sided paired t-test (one-sample t-test on differences). Adjust four primary panel p-values together using Benjamini–Hochberg; adjust the 16 secondary gene-level paired tests separately. The paired tests assume independent people and sufficiently well-behaved mean paired differences; there is no clinical prediction.
4. For the second cohort, show mean paired difference and range over every single-pair omitted, with scores standardized once using all included pairs (these ranges are not confidence intervals). This sensitivity limits dependence on a potential omitted pair at the aggregate-summary level; it does **not** establish which pair failed QC, validate its measurement, or reproduce a re-normalized 35-pair dataset.
5. Report fraction of paired differences positive and leave-one-pair-out range in both cohorts. Never publish individual differences or identifiers.

Matching controls factors fixed within a person but does not remove differences in tissue composition, necrosis, tumor cellularity, tissue sampling, technical batch or local inflammation. Adjacent tissue is not necessarily healthy pancreas and may differ from population-level non-cancer tissue. Composition panels do not resolve cell-type-specific regulation. This reanalysis is observational only.

## Reproduce

```sh
python studies/015-pdac-paired/analyze.py
(cd studies/015-pdac-paired && python -m unittest -v)
python studies/015-pdac-paired/analyze.py --offline
```

Use pinned root requirements. The common method from study 014 is imported directly; files are kept in each study's verified local cache. See [results](RESULTS.md).
