# Results — paired tissue expression across two cohorts

![Primary paired estimates and external descriptive sensitivity](figures/paired-panel-summary.svg)

| Host expression panel | Common genes | GSE28735, 45 pairs (mean z difference) | Pointwise 95% CI | BH q (four panels) | GSE15471, 36 archived pairs (mean z difference) | Leave-one-pair-out range (external) |
|:--|--:|--:|:--|--:|--:|:--|
| ECM structure | 5 | +0.852 | [0.499, 1.205] | 2.04e−5 | +1.401 | [1.365, 1.469] |
| Immune-cell-associated | 4 | +0.163 | [−0.215, 0.541] | 0.388 | +0.513 | [0.451, 0.575] |
| Duct-associated | 4 | +0.798 | [0.536, 1.060] | 8.41e−7 | +0.894 | [0.831, 0.942] |
| Acinar-associated | 3 | −0.790 | [−1.099, −0.481] | 1.15e−5 | −0.241 | [−0.315, −0.183] |

The direction is tumor minus same-person non-tumor. The two cohort scores are separately standardized and their magnitudes should not be interpreted as comparable effect sizes or fractions of cells. The primary association pattern is increased ECM and duct-associated scores, decreased acinar-associated score, and an immune-associated contrast that does **not** meet the corrected significance threshold. All four mean directions agree in the independently authored secondary dataset; none reverses under any single-pair omission at its fixed standardization, or when original arrays alone are used.

Agreement is at the group-aggregate descriptive level. In the primary dataset, only 71.1% of pairs show a positive ECM difference and 48.9% show positive immune-associated differences. These results underscore heterogeneity; no individual inference is supported. The secondary results have no p-values because the source's original QC-excluded pair could not be identified from the deposited sample labels, and we do not assign an arbitrary exclusion.

Prior publications already emphasize the large stromal contribution in PDAC bulk samples. Badea et al. combined whole-tissue with microdissected tissue data precisely because bulk profiles mix epithelial and surrounding tissue. This study does not establish a new mechanism or identify any treatment. The useful consistency check is that a modest fixed panel reproduces broad directional patterns across independently authored paired cohorts while retaining uncertainty and negative findings.

Compared with the [liver fibrosis study](../014-hcv-host-fibrosis/), the bulk ECM and duct-associated panels have positive descriptive group differences in both disease contexts; immune-panel significance differs. These are different organs, controls, platforms, marker overlap and clinical sampling contexts. **No pooled statistical comparison, shared causal pathway, or therapeutic inference follows.** A scientifically meaningful next question is whether these scores retain their direction after measured tissue-composition and specimen-quality adjustment in independent data.

See the [aggregate gene-level contrasts](results/primary-genes.csv) and [technical-replicate sensitivity](results/external-no-repeat.csv).
