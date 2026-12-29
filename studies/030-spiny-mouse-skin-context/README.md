# 030 — Skin repair in spiny and laboratory mice: within-species recovery context

**Question:** Does aggregate skin expression move toward the original skin reference from day 7 to day 14 in both species, and is this result robust to expression normalization and the baseline samples?

![Measured distances to each species' own reference](figures/skin-recovery.svg)

Brant et al. (2019), [doi:10.1371/journal.pone.0216228](https://doi.org/10.1371/journal.pone.0216228), compared the naturally different skin repair responses of *Acomys cahirinus* and *Mus musculus*. The [GSE113081](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113081) archive supplies a CORE shared-ortholog count matrix of 14,548 features and 23 libraries: four each at days 0, 7, 14 for Acomys; three day-zero and four each at days 7 and 14 for Mus. One Mus control failed source QC; the pooled normalized DSN library is excluded by the archive matrix. Column suffixes do not directly identify the GEO replicate labels, and cannot certify donor pairing.

## Exploratory design

- Primary: use within-species normalized count fractions and Jensen–Shannon distance (base 2) to the arithmetic mean of that species' day-zero libraries. Compare mean day-14 minus day-7 distance; lower means closer to the archived reference composition.
- Sensitivity: Hellinger distance, expression RMS distance after log2(CPM+1), and log2(median-ratio-normalized counts+1). Median-ratio size factors are fitted within species over features positive in every library of that species.
- Show individual library-level distances; baseline distances are leave-one-out. Recompute the day-14 minus day-7 contrast while omitting each baseline library in turn, and report the descriptive ordering across all 16 day-14/day-7 pairs. Those pairs are not independent replicates.
- No per-gene target ranking or clinical claims. Different source assemblies, tissue composition, species physiology and capture biases preclude interpreting absolute between-species distances as a calibrated measure of regenerative capacity. Donor pairing cannot be verified, so no permutation test or p-value is claimed.

This is distinct from [lizard study 029](../029-lizard-recovery-context/): the rodents provide sample-level replicates and a bulk expression matrix, not single-cell timepoint libraries. No culture, genetic manipulation, reprogramming intervention or animal experiment is performed.

## Reproduce

```sh
python -m pip install -r studies/030-spiny-mouse-skin-context/requirements.txt
python studies/030-spiny-mouse-skin-context/analyze.py --cache /path/to/private/cache
python studies/030-spiny-mouse-skin-context/plot.py
(cd studies/030-spiny-mouse-skin-context && python -m unittest -v)
```

The public matrix is hash-pinned and not redistributed. Use --offline with verified cache. Only aggregate derived distances are shared. [Results](RESULTS.md).
