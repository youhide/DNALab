# 029 — Lizard tail regrowth: molecular similarity depends on the reference

**Question:** Does the transcript composition of regenerating lizard tail become more similar to the original tissue, and is that conclusion robust to the definition of the reference and cell weighting?

![Measured aggregate expression distances](figures/recovery-context.svg)

**Data:** Vonk et al. (2023), [Nature Communications 14:4489, doi:10.1038/s41467-023-40206-z](https://doi.org/10.1038/s41467-023-40206-z), [GEO GSE234876](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE234876). Ten matrices of deposited Cell Ranger feature/barcode counts, 21,555 shared ordered features, original tissue at day 0 and separately deposited original and regenerated portions at 14, 21 and 28 days. Three tails per time point are described by the paper, but the archive has one library for each time/portion combination and no individual donor assignment for each captured barcode. No specimen-level significance test is possible.

## Exploratory comparison

- Primary: sum the archived counts across nonzero-depth barcodes within each library and convert to fractions; compare regenerated with the same-date original portion at days 14, 21 and 28. Report Jensen–Shannon distance (base 2; 0 identical compositions, 1 disjoint) and Hellinger distance. Also compare each portion with the separately sampled day-zero original baseline.
- Sensitivity: average the per-barcode fractional profiles instead of summing counts, so every captured barcode receives equal weight. Repeat both schemes with an illustrative depth/detection filter of at least 500 UMIs and 200 detected features. The filter is not a reproduction of the authors' Seurat filtering and does not establish valid cell types.
- Count matrix shape, coordinate/count validity, unique feature/barcode IDs, ordering and archive hash are checked. No single-cell clusters, gene-specific rankings, molecular interventions, animal experiments, or clinical claims are made.
- Differences can reflect cell-type mixture, capture bias, library quality and specimen differences as well as transcriptional changes; this is neither an expression test nor a demonstration of returning to a normal anatomical state. Original portions at later dates are not uninjured controls.

## Cross-species context

[Sarracenia study 028](../028-sarracenia-morphogenesis-context/) concerns shape during plant development and the ambiguity of equal endpoints. Lizard tail regrowth instead concerns reorganization after tissue loss. A visually similar endpoint need not be anatomically equivalent: direct anatomy studies of anole tails show regenerated cartilage rather than segmented vertebrae, different muscle arrangements and altered neural structures ([Ritzman et al. 2012](https://doi.org/10.1002/ar.22524); [Fisher et al. 2012](https://doi.org/10.1002/ar.22537)). The present comparison is at the level of measurement concepts, not homologous plant/animal pathways.

## Reproduce

```sh
python -m pip install -r studies/029-lizard-recovery-context/requirements.txt
python studies/029-lizard-recovery-context/analyze.py --cache /path/to/private/cache
python studies/029-lizard-recovery-context/plot.py
(cd studies/029-lizard-recovery-context && python -m unittest -v)
```

The original 83.4 MiB processed archive is hash-pinned and not redistributed. Use --offline with the verified cache; only aggregate library-level results are committed. See [results](RESULTS.md).
