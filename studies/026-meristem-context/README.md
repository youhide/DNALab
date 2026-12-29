# 026 — Independent plant meristem contact context

**Question:** Does the fixed-edge spatial-crop audit generalize to an independent published collection of individually identified plant meristems?

![Measured specimen-level comparison](figures/meristem-context.svg)

## Design fixed before numerical analysis

Use the eight wild-type shoot apical meristems in Matz et al. (2022), [Development, doi:10.1242/dev.201024](https://doi.org/10.1242/dev.201024). The [author repository](https://github.com/matz2532/SAM_division_prediction/tree/4ba20d03c698a150dd001aad9b7c61ece06f0388) identifies each replicate by plant ID. The paper reports eight plants imaged at 24-hour intervals across five days. The observations here are deposited morphology and adjacency tables, not new experiments or raw microscopy.

- Primary: one T0 per plant, central 50% of the observed x-coordinate extent; freeze edge sample before comparing full archived versus crop-induced endpoint degrees.
- Sensitivity: every one of 40 frames, central 25%, 50%, 75% along x and y (240 comparisons); repeated settings and timepoints within a plant are not independent specimens.
- Use reciprocal positive contact support, not reconstructed proximity edges. Validate unique geometry IDs, finite coordinates/areas, no self edges, duplicates, missing endpoints or nonreciprocal support; include any geometry-only isolates. No perturbation comparisons.
- One-hop halo must exactly recover each retained endpoint degree and correlation wherever defined. Guard edges are a smaller edge set, not a repair of the same estimand. Reference equals the archived context, not necessarily the true entire tissue.
- Descriptive evidence only. No biological mechanism, disease claim or literature-priority claim. The original paper already computes central-cell network properties using full tissue context; our audit does not imply its conclusions are wrong.

## Reproduce

```sh
python -m pip install -r studies/026-meristem-context/requirements.txt
python studies/026-meristem-context/analyze.py --cache /path/to/private/cache
python studies/026-meristem-context/plot.py
(cd studies/026-meristem-context && python -m unittest -v)
```

The manifest pins the author's repository commit and 80 file SHA-256 checksums. Use `--offline` with the private cache; only derived aggregate results are committed. Geometry footer text is excluded, not treated as cell data. Source article and archived data attribution are retained; original tables are not redistributed.

[Results](RESULTS.md) · [All settings](results/audit.csv)
