# Results — molecular similarity in lizard tail regrowth

## Same-date original tissue versus regenerated tissue

Jensen–Shannon distance (base 2, lower indicates greater similarity):

| Aggregation | Day 14 | Day 21 | Day 28 |
|:--|--:|--:|--:|
| Summed counts | 0.4397 | 0.3068 | 0.2077 |
| Equal barcode weight | 0.3360 | 0.2583 | 0.2603 |
| Filtered, summed | 0.4581 | 0.3172 | 0.2026 |
| Filtered, equal barcode | 0.3695 | 0.2673 | 0.2652 |

Day 28 is closer than day 14 under all four configurations and both distance metrics. The trajectories are not unanimously monotone at intermediate timepoints: equal-barcode JS increases slightly from day 21 to 28 without filtering, and both equal-weight Hellinger distances increase slightly. Original tissue at each post-injury date is a spatial reference from the same stage, not restoration to day-zero physiology.

## Reference to original baseline (separately sampled day 0)

| Aggregation | Day 14 regrown | Day 21 regrown | Day 28 regrown |
|:--|--:|--:|--:|
| Summed counts | 0.5064 | 0.2225 | 0.4249 |
| Equal barcode weight | 0.4452 | 0.2717 | 0.2502 |
| Filtered, summed | 0.6130 | 0.2329 | 0.4223 |
| Filtered, equal barcode | 0.5695 | 0.2872 | 0.2500 |

**The direction of change from day 21 to day 28 against day 0 reverses with the weighting scheme.** Both summed-count profiles move further away, while both equal-barcode profiles move closer. Hellinger shows the same qualitative contrast. Thus the apparent recovery trajectory is sensitive to the measurement question: fractional transcript contribution versus the average captured barcode. Neither estimator can be declared the true physiological reference without matched independent animals, cell-type annotations, dissociation controls and actual tissue composition.

Same-date original portions also differ from day 0 (summed JS 0.2048, 0.4269 and 0.4021 at days 14, 21 and 28); it is not valid to equate them with uninjured tissue.

## QC and limitations

Ten matrices share all 21,555 feature IDs in the same order, containing 36,510 nonzero barcodes (30,862 retained under the illustrative stricter filter). Strict filtering retains only 503 of 3,418 day-14 regenerated barcodes (14.7%), demonstrating strong sample-specific sensitivity; the other configurations are exposed rather than silently assuming a single filter. The matrix metadata reports Cell Ranger 6.1.2 while the publication and GEO describe 3.1.2; the mismatch is recorded, not interpreted as a biological effect. Counts and sample metadata are available in the aggregate JSON.

These are pooled or otherwise donor-unresolved library measurements, not replicated animal cohorts, so no p-values or trajectory confidence intervals are reported. No cell-type mixture correction or test of the original paper's mechanistic claims is attempted. A returned external shape is not equivalent to perfect anatomical regeneration; the comparative histology explicitly finds a cartilage tube and other tissue differences. The results do not establish therapy, cause, or a new biological pathway.
