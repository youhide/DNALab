# 003 · Time-matched controls for the plant DNA damage response

**Status:** descriptive reanalysis of a separate sample set from the same published study

## Question

Does the early marker response in [study 001](../001-arabidopsis-sog1/) remain visible when each irradiated sample group is compared with nonirradiated samples at the same collection time, rather than only its own initial t₀?

## Design

- Bourbousse, Vegesna & Law (2018), [doi:10.1073/pnas.1810582115](https://doi.org/10.1073/pnas.1810582115).
- Source [GEO GSE112531](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112531), the paper's DREM-model RNA-seq dataset. Processed count source [NASA OSDR OSD-510](https://osdr.nasa.gov/bio/repo/data/studies/OSD-510). All used input hashes and the NASA-published count matrix MD5 are verified.
- 48 separate RNA-seq libraries: two genotypes, six collection times, two conditions and two samples per condition per group. The precise mock collection times were verified using the GEO sample titles and characteristics rather than the collapsed condition labels in the NASA sample table.
- Use identical median-of-ratios normalization and expression inclusion criterion from study 001 (see the imported tested helper). At each time calculate the two-sample mean normalized irradiated count vs the two-sample mean mock count, log₂ ratio with pseudocount 1. Sensitivity repeats pseudocounts 0.5 and 2.
- This is a descriptive comparison with 20,756 retained genes; no significance test or differential-expression claim.

## Results

![Matched marker trajectories](figures/matched-marker-response.svg)

The qualitative early induction of RAD51, BRCA1 and CYCB1;1 in wild-type relative to sog1-1 is present in this design as well. At 90 minutes:

| Marker | WT log₂ irradiated/mock | sog1-1 log₂ irradiated/mock |
|---|---:|---:|
| RAD51 | +5.849 | −0.041 |
| BRCA1 | +6.168 | +0.159 |
| CYCB1;1 | +3.203 | −0.180 |
| SMR5 | not estimable | not estimable |

SMR5 again has no assigned counts in the processed matrix. We do not infer biological inactivity from this limitation.

![Matched global response](figures/matched-global-response.svg)

| Time | Study 001, t₀ reference WT / sog1-1 | Study 003, time-matched mock WT / sog1-1 |
|---|---:|---:|
| 90 min | 3,113 / 1,414 | 2,069 / 651 |
| 6 h | 2,899 / 3,790 | 2,174 / 592 |

Each value is the count of genes with an absolute log₂ effect ≥ 1 at pseudocount 1, not the number of significant genes. At six hours, the ordering differs between the two designs; that ordering within each dataset is robust to the tested pseudocounts. At 24 hours the matched-control mutant also exceeds WT (1,533 versus 1,051 genes), so attenuation is not universal. A single time-zero reference can conflate time and exposure effects, which is a plausible contributor, but the studies analyze different samples, so this contrast alone cannot prove why their global patterns differ.

## Reproduce

```sh
python -m pip install -r requirements.txt
python studies/003-arabidopsis-matched-mock/analyze.py
(cd studies/003-arabidopsis-matched-mock && python -m unittest -v)
```

Use `--offline` after a checksum-verified initial download, or specify a cache and output location. Three tests verify matched contrast arithmetic, rejection of bad cached source data and the complete real sample design. Small generated data: [marker effects](results/marker-effects.csv), [global threshold sensitivity](results/global-response.csv), [sample quality](results/sample-qc.csv), [summary](results/summary.json).

## Limitations

This is a related sample set from the same original publication, not independent laboratory replication. The differing genotype backgrounds and reporter remain confounders. Two samples per condition provide limited variance information. The data track relative RNA expression, not DNA lesion repair, survival, or clinical outcomes. The two analytical designs are not a controlled experiment about baselines because they were generated from separate sample sets. These results reproduce a narrow directional pattern and show the importance of controls without claiming a biological discovery.
