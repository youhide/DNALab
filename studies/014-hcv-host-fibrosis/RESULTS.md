# Results — a bulk/compartment discrepancy

![Aggregate tissue-expression differences](figures/host-panel-summary.svg)

| Bulk host-expression panel | Measured genes | Mean score difference (cirrhotic − normal) | Pointwise 95% CI | BH q (four tests) |
|:--|--:|--:|:--|--:|
| ECM structure | 6 | +1.436 | [1.205, 1.667] | 8.13e−13 |
| Immune-cell-associated | 5 | +1.363 | [1.152, 1.573] | 6.17e−18 |
| Hepatocyte-associated | 6 | −0.215 | [−0.559, 0.129] | 0.213 |
| Duct-associated | 4 | +1.839 | [1.677, 2.002] | 6.16e−30 |

Scores are means of gene-standardized expression, not fold changes, percent cell abundance or clinical risk. Mean-probe aggregation preserves all four directions and the same significance pattern. The missing panel member is CD68, lacking an unambiguous gene-ID/probe mapping under the stated restriction; no replacement was chosen post hoc.

The hepatocyte-panel contrast does not pass the multiple-testing threshold; a broad decrease of that panel is not established by this dataset. Individual ECM genes differ considerably (see [gene estimates](results/bulk-genes.csv)), so the panel should not be substituted for individual gene regulation.

## Independent compartment data: different contrast, different pattern

| Panel | High − low, hepatic parenchyma | High − low, portal tract | Change in PT − HP contrast |
|:--|--:|--:|--:|
| ECM structure | −0.138 | −0.035 | +0.103 |
| Immune-cell-associated | +0.053 | −0.156 | −0.209 |
| Hepatocyte-associated | −0.086 | −0.486 | −0.400 |
| Duct-associated | +0.392 | +0.156 | −0.235 |

The GSE33650 result is a useful caution: the bulk ECM increase does **not** translate into a corresponding positive within-compartment mean in these nine higher/lower fibrosis subjects. The immune-panel portal-minus-parenchyma separation is descriptively smaller in the higher-fibrosis group, consistent in direction with the original paper's broader immune expression finding. This does not replicate its full analysis or demonstrate absence of ECM remodeling. Differences in context, infection status of bulk controls, sampling, anatomical composition, platform and sample size can explain discordance. No p-values or claims of organ-specific mechanisms are made for the independent compartment panel.

The concrete methodological question is whether matched fibrosis severity groups, measured on comparable platforms with independently measured tissue composition and sufficient subjects, retain the bulk ECM association after adjustment for compartment representation. We have not established that conclusion or a novel mechanism; existing cirrhosis literature already describes extracellular-matrix accumulation and inflammatory changes. No result here supports diagnosis, patient prognosis or treatment decisions.
