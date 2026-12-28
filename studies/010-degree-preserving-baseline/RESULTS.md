# Results · closure beyond degree-only constraints

![Observed vs computed baselines](figures/observed-vs-null.svg)

The 38 primary observed graph components (15 larval wing images, 16 prepupal wing images, seven Arabidopsis leaf snapshots) all have substantially larger triangle closure than each of their 32 matched degree-preserving randomizations. There are 1,216 primary reference draws, and 192 additional draws for border-depth and chain-length sensitivity, giving 1,408 total. Each draw was checked against its own original node-level degree sequence.

| Group | Primary graphs | Mean observed transitivity | Mean of graph-specific randomized means | Maximum individual randomized value |
|:--|--:|--:|--:|--:|
| Drosophila larval | 15 | 0.3920 | 0.0075 | 0.0181 |
| Drosophila prepupal | 16 | 0.3965 | 0.0112 | 0.0315 |
| Arabidopsis | 7 | 0.3969 | 0.0177 | 0.0588 |

Observed ranges are 0.3880–0.3965, 0.3900–0.4042 and 0.3869–0.4152 respectively, overlapping markedly. The graph-matched comparison does not establish that these tissues have statistically equivalent architecture; the means are unweighted descriptive summaries across images or leaf snapshots.

Degree assortativity also changes under the nonspatial reference: observed group means +0.0462, +0.0998, +0.0891 versus −0.0003, −0.0021, −0.0045 respectively. Individual observed graphs vary, including negative correlations. Boundary selection can itself induce apparent degree correlations. This result does not support ranking tissues.

## Sampling and computational checks

| Plant leaf snapshot | Retained cells | Nodes in largest component | Retained components |
|:--|--:|--:|--:|
| 2823_PA–T11 | 554 | 145 | 97 |
| 3002_PA–T09 | 490 | 488 | 2 |
| 3002_PD–T15 | 346 | 89 | 25 |
| 3078_PA–T21 | 421 | 367 | 4 |
| 3078_PC–T18 | 508 | 232 | 16 |
| 3148_PA–T22 | 908 | 901 | 4 |
| 3148_PD–T18 | 489 | 479 | 4 |

The largest-component restriction profoundly changes several plant snapshots; it prevents conflating unrelated components but also limits which tissue regions are represented. The animal graphs are extracted with a different label-geometry method. We avoid interpreting the resulting descriptive similarities as species-level evidence.

Across the 1,408 randomizations, 3 produce two components rather than one; all preserve the exact degree sequence and remain valid simple undirected graphs. Acceptance ranges from approximately 86.23–98.84%; the remaining fraction of original edges is 0.29–11.11%. These checks show substantial edge turnover, not proof of a uniform ensemble.

![Sensitivity analysis](figures/rewiring-sensitivity.svg)

Doubling the proposal count and using one additional excluded boundary layer for three illustrative graphs does not close the enormous gap between observed and randomized transitivity.

## Interpretation

This comparison gives a concrete data-driven example of the distinction introduced in 007: knowing the local node degrees does not determine how triangles and other graph motifs are arranged. It is unsurprising that contact graphs of spatially packed objects contain far more triangles than unrestricted random edge pairings. Geometry-preserving and boundary-preserving references, together with true specimen-level replication, would be required to ask more specific questions about tissue organization.

No conclusion about disease, DNA repair, therapeutic benefit, biological isolation or tissue transport follows from these graphs.

### Follow-up correction to interpretation

Study [011](../011-degree-context-audit/) holds the same retained edges fixed and shows that the positive induced-degree assortativity in this study can reverse when endpoint degree is defined using the original complete-neighbourhood graph. The 010 induced-graph calculations remain numerically correct for their stated graph definition. Do not interpret their sign as an estimate of the original biological neighbourhood correlation. This is a definition-dependent distinction rather than a correction to the observed triangle-closure values.
