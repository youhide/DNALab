# Results · complete versus cropped graph context

![Crop shift](figures/crop-shift.svg)

All 400 synthetic window evaluations produce a more positive induced-degree correlation than the original-degree correlation on the same ROI edges. Sign reversal is **not** universal: neither point generator reverses sign in any of 40 large-square crops, although the positive shift persists. For smaller crops, sign reversal appears in 38/40 uniform and 40/40 jittered seeds. This supports a crop-induced shift in two mathematical reference families without any need for a biological explanation.

The paired mean shifts support the planned window-size and shape comparisons:

| Point family | Paired contrast | Mean difference in induced-minus-original r | Bonferroni bootstrap interval | Seeds positive |
|:--|:--|--:|:--|--:|
| Uniform | Small − large square | +0.1368 | [0.1145, 0.1593] | 39/40 |
| Uniform | Rectangle − equal-area square | +0.0136 | [0.0036, 0.0229] | 28/40 |
| Jittered | Small − large square | +0.1827 | [0.1612, 0.2064] | 40/40 |
| Jittered | Rectangle − equal-area square | +0.0280 | [0.0188, 0.0375] | 35/40 |

These are intervals over resampled independent artificial seed-level differences, approximately adjusted for four fixed contrasts; not biological confidence intervals. The rectangle effect is less consistent at the individual seed level than the size effect. We do not generalize to every planar graph.

## Estimator check

![Estimator audit](figures/estimator-audit.svg)

The halo-corrected estimator has zero measured error relative to the original-degree ROI reference in all 400 examples. This is exact because the full adjacency is known and the ROI edge count is unchanged.

The guard-ring endpoint degrees are also exact on the guard-selected edges, but this changes which edges are sampled. In these models, the mean absolute error versus the *whole ROI* reference is:

| Geometry | Small square | Medium square | Large square |
|:--|--:|--:|--:|
| Uniform · cropped | 0.2526 | 0.1883 | 0.1158 |
| Uniform · guard | 0.0500 | 0.0168 | 0.0056 |
| Jittered · cropped | 0.4114 | 0.3540 | 0.2287 |
| Jittered · guard | 0.0390 | 0.0137 | 0.0039 |

Guard-ring correction has lower mean error in these cases, but smaller sample sizes: e.g. uniform small square retains only about 58 guard edges versus 134 ROI edges on average (44%). Guard is not an exact estimator of the ROI-wide statistic. It can introduce region-selection bias.

The [correction recipe](CORRECTION.md) makes the measurement target explicit and recommends the exact halo method when complete adjacency is available. Any further empirical study must freeze those definitions and assess the extent to which its data actually establish complete neighbours. This is a mathematical validation of the proposed methodological explanation, not a biological finding.
