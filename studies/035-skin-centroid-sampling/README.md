# 035 — Sampling variability in skin recovery distances

**Question (fixed before inspecting results):** Does the decrease in estimated squared distance of the average wound profile to day-zero skin persist when we subtract the finite-sample contribution of within-stage dispersion in both archived expression cohorts?

![Measured sampling sensitivity across archival cohorts](figures/sampling-audit.svg)

This follows studies [030](../030-spiny-mouse-skin-context/) and [034](../034-skin-recovery-platform-audit/). The latter separates mean squared specimen distance into centroid distance and dispersion. Even the sample centroid distance itself depends on how many libraries were averaged and how dispersed they are. We use the observed group-level dispersion to audit that dependency.

## Design

Primary contrasts: day 14 minus day 7, against the same species' day-zero reference, all archived features. The source cohorts are GSE113081 (23 RNA-seq libraries, 14,548 shared-ortholog rows; log2 CPM+1) and GSE74387 (33 arrays, 41,345 RMA probe features). Sensitivity: within-species median-ratio log RNA-seq and the intersection of the upper half of baseline mean expression in each species (selected separately within each platform, fixed before evaluating wound outcomes). Do not compare absolute magnitudes between platforms. The array cohort may have repeated animals; donor identities and pairing are not established in either deposited matrix.

Let X be a wound-stage matrix, B the baseline matrix, and p the number of features. Define C = ||mean(X)-mean(B)||²/p, V(X) = mean within-stage squared deviation per feature, M = C + V(X). A finite-sample adjusted contrast uses U = C - V(X)/(nX-1) - V(B)/(nB-1). Under independent iid group sampling and fixed feature transformation, this is the two-sample unbiased squared mean-distance estimator (Chen and Qin, 2010); the estimator can be negative. Data-dependent transformations, feature selection, possible repeated sampling and unknown donor links mean that the algebraic adjustment is only a sensitivity analysis here, not a guaranteed unbiased biological estimate. The baseline term cancels in the full day14-minus-day7 contrast. We do not interpret U as a metric, clip negatives, or derive p-values from library permutations.

For each configuration also omit exactly one library from each of the three stage groups simultaneously, evaluating every such triple with the original feature selection and transformation held fixed. Counts of negative, zero or positive combinations are descriptive robustness checks, not independent experiments, confidence intervals or significance tests. Recompute the correction using the reduced sample sizes. Outcome: compare signs of M, C and U changes and omission ranges; quantify the dispersion correction in the two cohorts without target ranking.

Sources: [2015 array study](https://doi.org/10.1371/journal.pone.0142931), [2019 RNA-seq study](https://doi.org/10.1371/journal.pone.0216228), [Chen & Qin 2010](https://doi.org/10.1214/09-AOS716). The source articles establish differing repair outcomes anatomically, not by the proposed estimator. A [2020 comparative proteomic study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6957500/) reports day-14 Mus protein profiles returning near day zero while Acomys profiles are more separated; molecular proximity already has known limitations. This study is a group-level methodological audit, not a novel mechanism or independent biological replication. No patient data, interventions, tissue manipulation or treatment inference.

## Reproduce

```sh
python -m pip install -r studies/035-skin-centroid-sampling/requirements.txt
python studies/035-skin-centroid-sampling/analyze.py --cache /path/to/cache
(cd studies/035-skin-centroid-sampling && python -m unittest -v)
python studies/035-skin-centroid-sampling/plot.py
```

The loader uses the hash-pinned functions in the preceding studies; public matrices are downloaded on demand, cached locally, and not redistributed. [Results](RESULTS.md).
