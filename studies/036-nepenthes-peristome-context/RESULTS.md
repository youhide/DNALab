# Results

## The planar dimensions reproduce the article's ANOVA

The worksheet contains 599 data rows, including 451 length values, 451 width values and 148 thickness values. The source's three reported ANOVA F statistics are 306.9 (length), 350.9 (width), and 51.89 (thickness).

| Dimension / interpretation | Observations | Groups | Residual df | F |
|---|---:|---:|---:|---:|
| Length, literal | 451 | 7 | 444 | 306.861378 |
| Width, literal | 451 | 7 | 444 | 350.929745 |
| Thickness, literal | 148 | 6 | 142 | 44.479666 |
| Thickness, relabel 21 rows only | 148 | 7 | 141 | 36.880406 |
| Thickness, omit 12 rows only | 136 | 6 | 130 | 62.517499 |
| Thickness, both changes | 136 | 7 | 129 | 51.886926 |

Literal length and width match the reported F statistics at one decimal place. Literal thickness does not reproduce either reported residual df (129) or F value. The combined hypothetical interpretation reproduces both at the reported precision. It also reproduces all six adjacent-stage Tukey comparisons in Table 2: 0.997, 0.169, 0.364, 0.384, 0.988, and <0.001.

This is strong evidence of a discrepancy between a literal worksheet interpretation and the article's numerical results, not proof that the reconstructed labeling/exclusions were the authors' exact choices. It is not an accusation of misconduct. Neither single change alone reproduces both statistics.

## The discrepancy changes the apparent direction in a developmental phase

The recorded thickness values at Excel rows 279–290 have mean 3.01025 µm. Their inclusion alongside the other values in that stage yields a literal sharks' teeth mean of **9.39177 µm**, down from 13.06733 µm in the preceding stage. Retaining only rows 265–278 yields **14.86164 µm**, up from the same baseline. The published means for these stages are 13.07 and 14.86 µm.

Likewise, the literal labels place 38 thickness measurements in radial alignment and none in proto-peristome. Assigning rows 70–90 to the earlier stage leaves 17 radial alignment measurements with a mean 11.04812 µm and row SE 0.20506 µm, matching 11.05 ± 0.21 µm in the article. The reconstructed proto-peristome values range from 9.577 to 12.833 µm, consistent with the published approximate 9.5–13 µm range. The reconstruction also reproduces the reported late elongation and mature thickness estimates and row SEs to two decimals.

| Stage | Literal n | Literal mean (µm) | Combined n | Combined mean (µm) |
|---|---:|---:|---:|---:|
| Proto-peristome | 0 | — | 21 | 11.529 |
| Radial alignment | 38 | 11.314 | 17 | 11.048 |
| Papillate | 24 | 13.067 | 24 | 13.067 |
| Sharks' teeth | 26 | 9.392 | 14 | 14.862 |
| Early elongation | 27 | 16.591 | 27 | 16.591 |
| Late elongation | 16 | 15.974 | 16 | 15.974 |
| Mature | 17 | 23.869 | 17 | 23.869 |

The direction is conditional on source interpretation. The published article presents a relatively stable thickness prior to maturity; the literal archive can instead suggest a decrease. The combined reconstruction is post hoc and should not be used as a replacement for clarified source annotations.

## Independent check within the same worksheet: planar direction

No alternative labeling/exclusion was applied to length or width. Among 451 rows with both dimensions, the recorded length exceeds width in 37/51 proto-peristome, 49/50 radial, 4/50 papillate, 1/50 sharks' teeth, 77/100 early elongation, 75/100 late elongation and 39/50 mature rows. This supports the qualitative direction changes described in the original paper on the entered rows, while showing that a group mean cannot represent every observation. No specimen-level dependence or pairing across stages is known. The workbook does not support reconstructing actual cellular volume, cell divisions or lineage.

## Evidence tier and next step

This is a reproducibility and measurement-context finding using one public source. The reconstructed alternative matches 2 ANOVA summaries for length and width, the reported thickness ANOVA, adjacent Tukey values and published rounded thickness means; the original stage-level biological observation remains distinct from our arithmetic audit. Obtain a clarified annotation/analysis table or an independent appropriately identified morphology dataset before treating either interpretation as an independently validated developmental trajectory. A separate primary source is necessary for biological replication. No new causal, diagnostic or intervention claim follows.

A targeted literature search on 2027-01-01 using the DOI article identifier and the terms “thickness”, “correction”, “erratum” and “supplementary raw material” returned the original article and related records, but did not locate a publicly indexed correction specifically addressing these worksheet blocks. This search is not exhaustive and establishes no novelty or priority claim.
