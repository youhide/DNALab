# 005 · Replicated count models

**Question:** Do the exploratory marker patterns survive a negative-binomial interaction model and correction for multiple testing within each replicated experiment?

This analysis uses [GSE171691](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE171691) (mouse HSPC, 12 libraries, 3 per cell; study 004) and [GSE112531](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112531) (Arabidopsis, the 90-minute time-matched subset, 8 libraries, 2 per cell; study 003). The 90-minute slice was chosen after the earlier exploratory studies showed early responses. It is a **follow-up analysis**, not a prospectively registered confirmation. The two species are fit separately. There is no pooled model or statistical comparison between them.

## Method

- Reuse the checksum-verified public counts and sample metadata from 003 and 004. No new samples or experimental intervention.
- Fit the count-level negative-binomial model with [PyDESeq2 0.5.4](https://pydeseq2.readthedocs.io/en/stable/); this is the Python implementation of DESeq2, not a numerical identity claim with R DESeq2. See [Love et al. (2014)](https://doi.org/10.1186/s13059-014-0550-8) and [Muzellec et al. (2023)](https://doi.org/10.1093/bioinformatics/btad547).
- Design: `~ genotype + condition + genotype:condition`, with wild type and control as references. The contrast is (WT treated − WT control) − (mutant treated − mutant control) on the model's log2 scale; derive it from actual design rows rather than assuming coefficient order.
- Primary input filter: mouse ≥5 CPM in ≥3 libraries; plant ≥10 raw reads in ≥2 libraries. Sensitivity uses ≥10 CPM and ≥20 raw reads respectively. Size factors and dispersion estimates are re-fit after each filter. These are modeling choices, not proof of robustness to all assumptions.
- Wald test; Benjamini–Hochberg adjustment within each dataset/filter's tested interaction family, with default independent filtering and Cook's handling. A missing adjusted p-value is not evidence of no effect. Report unshrunk effects and model standard errors; normal 95% intervals are nominal, not multiplicity-adjusted.
- No sample-level covariates are invented. Library replicate is not necessarily equivalent to individual organism. Plant sample size is small and genotype may reflect other background differences. Human data are not included because study 002 lacks independent replicated arrays in each genotype/condition cell.

![Negative-binomial interaction estimates](figures/model-effects.svg)

See [results](results/summary.json) and [marker table](results/marker-model.csv); the primary conclusions and limitations are in [RESULTS.md](RESULTS.md).

## Reproduce

From repository root (Python 3.12):

```sh
pip install -r requirements-model.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python studies/005-replicated-count-model/analyze.py
(cd studies/005-replicated-count-model && python -m unittest -v)
```

The analysis downloads and verifies 003/004 sources if missing; use `--offline` once cached. Runs with the pinned scientific dependencies. No raw data or transcript sequences are distributed. These are transcript abundance models, not assays of DNA repair, organism survival, disease risk or clinical intervention.
