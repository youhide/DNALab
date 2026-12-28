# Results · adjacency diversity within one plant tissue

![Empirical neighbour counts](figures/leaf-distributions.svg)

All fourteen deposited adjacency graphs passed reciprocity, degree-count and node-ID validation. The last seven images contribute 3,716 complete-neighbourhood cell observations at depth 1; the stricter depth 2 retains 1,814. We report individual leaves, not pooled observations as independent organisms.

| Last source image | Cells depth 1 | Six neighbours (%) | Cells depth 2 | Six neighbours (%) |
|:--|--:|--:|--:|--:|
| 2823_PA · T11 | 554 | 13.00 | 51 | 19.61 |
| 3002_PA · T09 | 490 | 29.80 | 308 | 29.22 |
| 3002_PD · T15 | 346 | 30.06 | 81 | 34.57 |
| 3078_PA · T21 | 421 | 30.17 | 253 | 28.46 |
| 3078_PC · T18 | 508 | 31.10 | 277 | 34.66 |
| 3148_PA · T22 | 908 | 33.15 | 563 | 31.26 |
| 3148_PD · T18 | 489 | 34.97 | 281 | 36.30 |

All seven last snapshots show a lower six-neighbour fraction (13.00–34.97%) than the six-sided range (42.91–47.96%) across the five earlier benchmark samples in study 007. The stricter edge cut gives 19.61–36.30%, still below that range. The first snapshots contain only 332 retained observations across the seven folders at depth 1, including one with no interior cells and some with fewer than ten. We therefore avoid interpreting trends over time.

The direction is consistent with the source publication's finding that Arabidopsis pavement cells have a different, more dispersed neighbour distribution than previously characterized epithelial samples. The result is a reanalysis of the original source, not an independent biological replication. A particular genotype, tissue, microscopy procedure and selection rule are not representative of the plant kingdom.

## Independent image-to-graph quality check

| Source label mask | Non-background IDs | Direct pixel-face edges | Deposited edges | Shared | Pixel-face only | Deposited only |
|:--|--:|--:|--:|--:|--:|--:|
| 2823_PA · T00 | 472 | 1,175 | 1,177 | 1,175 | 0 | 2 |
| 2823_PA · T11 | 1,845 | 4,578 | 4,586 | 4,577 | 1 | 9 |

All label IDs match the corresponding deposited graph exactly. Direct adjacency is highly concordant, but not identical, to the source algorithm. The geometric QC supports correct label interpretation for those two masks only. This is not an estimate of biological segmentation accuracy.

![Centroid maps](figures/centroid-map.svg)

## Scope and remaining uncertainty

The lower fraction does not show that one organism's cells have better physical isolation, repair or resistance to disease. The study compares static, local neighbourhood descriptors, not material properties, cell motility, mechanical junction strength, transport or disease spread. Additional appropriately licensed independent tissue images and aligned acquisition conditions would be required to test cross-organism differences more rigorously.
