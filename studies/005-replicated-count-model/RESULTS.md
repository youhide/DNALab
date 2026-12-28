# Results · model-based interaction

| Dataset | Filter | Fit genes | Valid adjusted p | BH q < 0.05 |
|:--|:--|--:|--:|--:|
| Mouse | Primary | 13,753 | 11,081 | 73 |
| Mouse | Strict | 11,057 | 11,051 | 100 |
| Plant · 90m | Primary | 19,821 | 19,436 | 768 |
| Plant · 90m | Strict | 18,578 | 18,578 | 776 |

The different number of adjusted tests partly reflects filtering. The mouse Cook's handling leaves 8 primary and 6 strict p-values missing; the number of genes below the cutoff is not a measure of biological response strength. The plant dataset has no missing raw p-values.

![Negative binomial model](figures/model-effects.svg)

Mouse Mdm2 interaction is +3.139 log2 with SE 0.325 and q=2.26e−18; under stricter filtering +3.177 and q=2.52e−20. Cdkn1a is +3.579 but q=0.415, despite nominal p=0.0158; the other four assessed mouse markers have q>0.8 under the primary fit. A non-significant result is not an equivalence claim.

Plant RAD51 (+5.925), BRCA1 (+6.027), and CYCB1;1 (+3.387) interactions retain BH q<0.05 under both filters. SMR5 lacks assigned counts and is not estimable. The nominal intervals are narrow for these markers under the fitted model, but two libraries per cell limit assessment of model assumptions and hidden variability. This does not show that corresponding human or mouse pathways respond identically.

Different thresholds produce 73 vs 100 mouse and 768 vs 776 plant adjusted hits; the six mouse marker signs, and the three measurable plant marker signs, remain unchanged. This does not guarantee the exact lists of discoveries are stable. No formal pathway enrichment or between-organism significance comparison was conducted.

## Remaining questions

Replicate the contrasts using independent data with more biological replicates, tissue and timing aligned as closely as practicable. Assess sensitivity to covariates where metadata supports them and alternative mature count models. Establish matched biological endpoints before interpreting RNA abundance as actual repair capacity. Do not extrapolate these expression data to treatment or human health outcomes.
