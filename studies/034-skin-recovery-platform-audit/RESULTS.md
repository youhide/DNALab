# Results — array-platform sensitivity

## Main finding

In GSE74387, both species move toward their own unwounded reference between days 7 and 14 in all 20 species × metric × subset evaluations. All 110 baseline-omission contrasts remain negative (5 Acomys and 6 Mus omissions × 5 metrics × 2 feature sets). This agrees with the direction observed using RNA-seq in study 030. However, the stronger fractional decrease in Acomys observed across all four of study 030's measures is not stable under the new comparisons.

| Array features | Measure | Acomys reduction | Mus reduction |
|---|---|---:|---:|
| All 41,345 | RMS (primary) | 6.79% | 7.34% |
| All | Mean absolute | 6.82% | 8.57% |
| All | Pearson distance | 17.21% | 13.43% |
| All | Spearman distance | 16.68% | 12.60% |
| All | Baseline-scaled RMS | 8.60% | 11.38% |
| Common baseline-high 18,142 | RMS | 10.87% | 6.85% |
| Baseline-high | Mean absolute | 11.38% | 10.14% |
| Baseline-high | Pearson distance | 21.84% | 10.95% |
| Baseline-high | Spearman distance | 19.42% | 11.24% |
| Baseline-high | Baseline-scaled RMS | 12.71% | 10.12% |

The all-feature RMS falls from 0.4663 to 0.4347 in Acomys and 0.7219 to 0.6689 in Mus. Every baseline omission preserves the negative RMS change: Acomys −0.03582 to −0.02701, Mus −0.05767 to −0.04307. However, only 17/25 Acomys and 29/36 Mus wound-array pair comparisons show day 14 below day 7 under primary RMS, not uniform per-array separation. The full [results.json](results.json) contains baseline leave-one-out distances, ranges, pair counts and omission ranges.

With all features, Mus has the larger fractional reduction under three measures, Acomys under two. With the baseline-high set, Acomys has the larger reduction under all five. The prior RNA-seq log-CPM RMS reductions were 39.27% versus 13.83% (Acomys versus Mus; values derived from the rounded study 030 means), but the RNA-seq measures are not numerically calibrated to RMA, and cohorts differ. This is an external archival sensitivity check, not an isolated estimate of platform effects.

## Decomposition: location vs dispersion

Mean squared distance (not mean RMS) can fall if the group centroid approaches the reference, if within-stage samples become less dispersed, or both. In every observed species/subset both contributions decrease.

| Features | Species | Mean-square decrease | Centroid contribution | Dispersion contribution |
|---|---|---:|---:|---:|
| All | Acomys | 0.02979 | 57.1% | 42.9% |
| All | Mus | 0.07441 | 54.3% | 45.7% |
| Baseline-high | Acomys | 0.04183 | 59.6% | 40.4% |
| Baseline-high | Mus | 0.08329 | 31.4% | 68.6% |

In the baseline-high Mus profile, more than two thirds of the mean-square decrease is explained by lower between-array dispersion, rather than movement of the average wound profile toward day zero. This accounting is distinct from the RMS comparison above because taking the square root before averaging is nonlinear. Lower dispersion may reflect technical variation, cell composition, or biological heterogeneity; the data do not distinguish them. No individual trajectories or anatomical restoration follow from the decomposition.

## Interpretation and literature

The 2015 source already identifies marked temporal and species differences in repair expression and discusses cross-species hybridization. The 2019 source already observes Acomys day-14 proximity to day zero in its multidimensional scaling plot, while Mus day 14 resembles day 7. Our aggregate distance audit does not contradict the published anatomy or establish a new mechanism. It asks a different quantitative question: does the scalar decrease itself distinguish regenerative and scar-forming repair? Both species show it on both archived datasets, and the comparative ranking is metric/feature dependent. This strengthens the methodological limitation in study 030. No claim of priority, intervention targets, biological replication, or clinical efficacy is made.

The analysis uses the full deposited RMA feature universe rather than the authors' annotated-only gene differential analysis. The common baseline-high filter reduces dependence on weak signal without solving species-dependent hybridization, RMA cohort normalization, differing ages and sampling, or feature annotation. Donor pairing and independent specimen identity across deposits are unverified. Only three timepoints are represented. No extrapolation to other organs or humans is warranted.
