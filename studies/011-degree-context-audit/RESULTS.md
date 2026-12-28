# Results · same edges, opposite apparent correlations

![Observed degree-context reversal](figures/degree-context.svg)

| Evaluation set | Images/leaf snapshots | Mean original-degree correlation | Mean induced-degree correlation | Negative-to-positive reversals |
|:--|--:|--:|--:|--:|
| Illustrative larval dWL1 | 1 | −0.2107 | +0.0544 | 1/1 |
| Other larval images | 14 | −0.1981 | +0.0456 | 13/14 |
| Prepupal images | 16 | −0.2042 | +0.0998 | 16/16 |
| Arabidopsis leaf snapshots | 7 | −0.2028 | +0.0891 | 6/7 |

All 38 primary graphs have negative original-degree correlation, and all 38 increase when endpoint degrees are recomputed inside the retained component. The direction reverses in 36/38. The two counterexamples matter: dWL9 remains negative (−0.2092 → −0.0287), and 3002_PA-T09 remains slightly negative (−0.2197 → −0.0070). Neither contradicts the direction of the shift; they contradict a claim of universal sign reversal.

Across **238 analysis settings**, the induced-minus-original correlation is positive in all 238; 229 settings reverse from negative to positive. The original-degree correlation is negative throughout. These are repeated sensitivity analyses of the same underlying source graphs; they are not independent confirmations or a count of organisms. No biological p-values, confidence intervals treating cells or images as independent animals, or multiple-testing significance claims are reported. Image counts cannot establish a unique-specimen count. The targeted same-edge contrast was motivated by existing observations, so the cross-data check is exploratory.

## Numerical explanation

![Exact covariance decomposition](figures/covariance-decomposition.svg)

Equal-graph means of covariance terms on primary graph edges:

| Group | Original covariance | Dropped-degree covariance | Minus summed cross terms | Induced covariance |
|:--|--:|--:|--:|--:|
| Larval wing | −0.1622 | +0.1810 | +0.0368 | +0.0556 |
| Prepupal wing | −0.1405 | +0.2236 | +0.0363 | +0.1193 |
| Arabidopsis | −0.4131 | +0.3801 | +0.2540 | +0.2209 |

Covariance of dropped-neighbour counts is positive in all 238 settings; the sum of the cross-covariance terms is negative in 228/238. The largest absolute identity residual is 2.22e−16. This is an exact arithmetic explanation of the covariance difference on fixed retained edge sets rather than proof of a tissue mechanism. It specifically shows how degree context can alter the numerical interpretation.

## What is the finding worth sharing?

The practical, scoped hypothesis is that cropped epithelial network analyses using induced-degree assortativity may sometimes appear to contradict negative neighbour-degree patterns because boundary removal changes the degrees fed into the statistic. The current data support that possibility under our graph and boundary definitions. They do not demonstrate that all published analyses are affected.

When comparing local epithelial graph metrics, document whether degree is reconstructed from the selected region or preserved from a sufficiently complete original network. Report a same-edge sensitivity analysis, rather than selecting the definition that yields a desired biological interpretation.

**Next validation:** Use a new set of explicitly licensed images with verified specimen identities and complete segmentation geometry; fix the two degree definitions, primary statistic and boundary-depth grid before inspection. Test the proposed crop artifact on independently generated planar reference graphs where the true degrees are known, and compare results under physical-size-calibrated cropping. Only then consider a formal specimen-level uncertainty analysis.
