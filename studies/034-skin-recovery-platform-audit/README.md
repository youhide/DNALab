# 034 — Skin-recovery distance across expression platforms

**Question:** Does the molecular approach toward unwounded skin in both *Acomys* and *Mus* in [study 030](../030-spiny-mouse-skin-context/) also appear in the earlier deposited array data? Does the relative ordering of the reductions survive measurement choices, and how much of the mean-square decrease is attributable to a shift of the group centroid rather than lower between-array dispersion?

![Measured cross-platform context audit](figures/skin-platform.svg)

## Source and design

Brant et al. (2015), [PLOS ONE, doi:10.1371/journal.pone.0142931](https://doi.org/10.1371/journal.pone.0142931), [GSE74387](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE74387), GPL16570. The archived series matrix contains 33 RMA-processed arrays and 41,345 unique array feature IDs: five Acomys and six Mus arrays at each of days 0, 7 and 14. The primary source describes dorsal skin repair; no new animal study is performed. The matrix uses a mouse-designed array for both species; the authors explicitly note cross-species hybridization limits. Array features are not necessarily distinct genes or validated orthologs.

The 2019 RNA-seq source used in study 030 ([doi:10.1371/journal.pone.0216228](https://doi.org/10.1371/journal.pone.0216228), GSE113081) describes complementary measurements and already discusses similarity to the earlier arrays. The 2015 array cohort is described as 6–12 months old, while the 2019 paper reports 6 weeks–6 months. Different assays, age groups, feature definitions, processing and possible sample dependence preclude treating this as a controlled platform-only comparison or verified independent biological replication. The archive's replicate labels do not establish animal pairing.

The following contrasts were fixed before computing distances:

- Primary: mean per-array RMS distance in the deposited RMA units (reported as RMA, values 0.492–13.905, consistent with log₂ expression) from the arithmetic mean of that species' own day-zero profile. Compare day 14 minus day 7. The mean relative reduction is 1 − mean14/mean7. Do not normalize the array values as counts.
- Sensitivities: mean absolute distance, 1 − Pearson or Spearman correlation, and RMS standardized by baseline per-feature sample SD with a fixed floor of 0.25 RMA units. Repeat on a common higher-signal set: intersection of the two species' upper halves of mean day-zero feature values (18,142 features), selected without wound outcomes. This is a signal filter, not a validated expressed-gene or ortholog mask.
- For each metric and subset, omit each baseline array in turn, refit the reference and scaling, and recompute both wound means. The higher-signal feature set remains frozen, so this omission check is conditional on that selection. Baseline distances use leave-one-out. Record all pairs with day-14 distance below day-7 distance as descriptive ordering, not independent observations.
- In the unscaled RMS geometry, mean squared distance is exactly squared centroid distance plus mean squared between-array dispersion about the group centroid. Decompose the change separately for each species. This is a mathematical accounting identity, not a measurement of cell-state transitions or proof that variation is biological.

No per-feature hypothesis tests, target rankings, p-values, clinical claims or manipulation are performed. Ten metric/subset combinations per species are sensitivity checks on the same arrays, not independent replications. See [results](RESULTS.md) for the non-uniform ordering and denominator limitations.

## Reproduce

Download the exact public input (about 4.5 MB) into a local cache. Raw and processed input matrices are not redistributed.

```sh
curl -fL https://ftp.ncbi.nlm.nih.gov/geo/series/GSE74nnn/GSE74387/matrix/GSE74387_series_matrix.txt.gz -o /tmp/GSE74387_series_matrix.txt.gz
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 python analyze.py /tmp/GSE74387_series_matrix.txt.gz
python plot.py
DNALAB_SKIN_ARRAY=/tmp/GSE74387_series_matrix.txt.gz OPENBLAS_NUM_THREADS=1 python -m unittest -v
```

Input SHA-256 `fddb2ea279e3850d3a9ce98a1ad42f3bcf6a6f26de00a6478f20709b10e675a9`. Only derived aggregate [JSON](results.json), figure and code are committed. No animal identifiers beyond source metadata are redistributed.
