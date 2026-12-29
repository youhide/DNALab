# 031 — Mouse digit-tip recovery context

**Question:** Does the aggregated RNA expression profile of a naturally regrowing mouse digit tip steadily approach that of an unamputated tip?

This descriptive archival reanalysis uses wild-type mouse digit-tip libraries from [GSE143888](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE143888) and only its newly deposited day-28 library in [GSE267446](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE267446). The five previously published samples reused by the latter project are counted once. It is a separate study from lizard-tail and spiny-mouse skin recovery. Distances are within this dataset, not cross-species rankings.

See [results](RESULTS.md), [source manifest](sources.json), and [aggregate figure](figures/reference-distance.svg).

## Reproduction

Python 3.11+; dependencies pinned in requirements.txt. Run from this study directory:

```sh
python -m pip install -r requirements.txt
python -m unittest -v
python analyze.py --cache /path/to/cache
python plot.py
```

Use `--offline` when the cache already contains the four files listed in sources.json. Source archives are fetched directly from NCBI; SHA-256 is checked before analysis. Raw inputs are not redistributed. The script emits only whole-library distances and quality-control counts, never ranked genes or individual barcode profiles.

## Interpretation boundaries

This is an observational analysis of natural digit-tip regrowth, not a reprogramming or intervention design. No cell transitions, mechanism, equivalence of regenerated tissue, treatment or individual recovery rates follow from the result. There is one archived library per time point; barcodes are not biological replicates. The later archive includes the original data and one additional sample, not an independent replication cohort.
