# Results

## Data

Original deposit: [GSE143888](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE143888); original study [Johnson et al., Cellular heterogeneity and lineage restriction during mouse digit tip regeneration at single cell resolution (2020)](https://pmc.ncbi.nlm.nih.gov/articles/PMC7186907/). GEO describes adult wild-type FVB/NJ digit tips. The original article describes 10x v2 chemistry at day 12 and v3 in the other libraries. The published analysis used over 38,000 cells; our totals below are archived, positive-count barcodes before reproducing any author's exclusion/annotation workflow, not independent animals.

The added [GSM8266873](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8266873) is a 28-day digit tip, wild-type FVB/NJ, male, 6 weeks old in its GEO metadata. The [follow-up report](https://pmc.ncbi.nlm.nih.gov/articles/PMC11195169/) identifies day 28 as a completed regeneration stage and reuses all five original libraries. Only its new day-28 data enter our analysis. The later accession/collection can introduce batch differences. There is no donor-resolved repeated-measures trajectory.

| Day | Accession | Archived barcodes | Strict retained | UMIs |
|---:|---|---:|---:|---:|
| 0 (unamputated) | GSM4276219 | 13,750 | 13,372 | 65,390,945 |
| 11 | GSM4276220 | 7,830 | 7,771 | 60,094,935 |
| 12 | GSM4276221 | 3,433 | 3,406 | 23,849,663 |
| 14 | GSM4276222 | 6,065 | 6,015 | 68,767,149 |
| 17 | GSM4276223 | 9,112 | 9,002 | 84,608,906 |
| 28 | GSM8266873 | 9,850 | 9,720 | 78,649,098 |

All six matrices share 31,053 exact feature identifiers (no symbol-based matching); 50,040 total archived barcodes. All counts are nonnegative integer values with unique barcode identifiers within each library. SHA-256 hashes and accessions are in the source manifest.

## Analysis

Two aggregate profiles are compared: normalized summed counts (higher-depth barcodes contribute more), and normalized mean fractional expression across barcodes (equal weight per positive-depth barcode). Each is repeated after requiring at least 500 archived UMIs and at least 200 detected features per barcode. These transparent sensitivity thresholds do not establish cell quality. All comparisons use the same exact intersection of feature identifiers. We calculate square-root Jensen–Shannon divergence with base-2 logarithms and Hellinger distance, each bounded by zero and one. No gene selection, ranked targets, inference across independent animals or p-values.

### Distance to unamputated library (Jensen–Shannon)

| Day | Summed | Equal barcode | Strict summed | Strict equal barcode |
|---:|---:|---:|---:|---:|
| 11 | .16330 | .14633 | .16184 | .14140 |
| 12 | .25555 | .25478 | .25279 | .24717 |
| 14 | .17025 | .15654 | .16787 | .15002 |
| 17 | .10686 | .10003 | .10468 | .09555 |
| 28 | .14076 | .13278 | .13791 | .12629 |

![Aggregate pairwise reference distances](figures/reference-distance.svg)

Day 17 is closest to the unamputated library among the five post-amputation observations for each of the four profile definitions and both distance metrics. Day 28 is still closer than days 11, 12 and 14, but **farther** from the unamputated library than day 17 under every calculation. Thus the six archived whole-library profiles do not describe a monotonic return to the baseline profile. Day 12 is farthest, but uniquely uses v2 chemistry; its difference cannot be attributed to biology alone. The day-17 to day-28 increase may reflect changing tissue/cell composition, dissociation, technical batch differences, biological variation or other unmeasured factors. Within-library reweighting cannot distinguish these explanations.

### Evidence level and limits

**Exploratory archival descriptive observation**, not a claim of biological novelty. The early recovery pattern is compatible with changing cell populations; the data do not establish a mechanism or measure the same cells or animals over time. The original investigators' observations already emphasize cellular heterogeneity. A later anatomical endpoint and aggregate molecular similarity are distinct measurements. Sampling one library per stage cannot resolve normal variation or validate a generalized trajectory. No intervention, genetic modification, treatment or clinical conclusions are made. Eight internally concordant calculations are sensitivity checks, not eight biological replications. Do not compare absolute profile distances with other species because feature universes, cell populations, capture protocols and reference contexts differ.
