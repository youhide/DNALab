# 025 — Depth-limited contacts and fixed-edge degree context

**Question:** Can overlooking contacts at deeper planes change the endpoint degree association measured on the same apical contacts, even when the two cell identities are both visible at the surface?

![Depth-related fixed-edge correlation and missing-contact classes](figures/depth-context.svg)

## Design

Reuse the exact [Paci et al. (2026)](https://doi.org/10.1073/pnas.2522727123) source files and hashes from [024](../024-wing-disc-context/). Their paper already establishes the increase in cumulative neighbours through the depth of the epithelium. Here the distinct question is a fixed-apical-edge correlation estimator, not a claim of newly discovered depth intercalation or a model of signaling.

- Primary: three canonical specimens; union all reciprocal positive contacts from apical layer 0 through nearest nominal 20 µm layer (20.0, 20.1, 20.0 μm), a depth used in 024. Freeze apical edge set E0 before calculating any correlations. Measure degree on the surface only and on the cumulative graph, applying both degrees to exactly E0.
- Sensitivity: all six deposited discs, including three separate Mbs-RNAi comparison IDs, each cumulative layer and fixed 0, 5, 10, 20 μm, full-depth checkpoints. Specimen, not layer or cell, is the evidence unit. Do not infer a perturbation effect or assume six different donor animals.
- Validate every source layer as in 024: finite nonnegative weights, reciprocal positive support, zero diagonal, ordered labels, valid endpoints. Crucially preserve source label indices through absent rows so contact unions do not accidentally join different cell identities.
- Count new cumulative contacts with both / exactly one / neither endpoint present at the apical plane. An incident-edge restoration includes every new contact incident to either endpoint of E0, including new links between already visible cells; exact degree recovery is a mathematical check. An exploratory outside-only counterfactual after the first calculation adds just new contacts crossing from an apical cell to a nonapical cell. It illustrates why a purely spatial halo cannot rescue depth-incomplete measurements if both labels were already seen.
- The full cumulative contact graph is a union across cross-sections of the same snapshot, not a dynamic network or a direct measurement of signaling. All layerwise results are descriptive; the depths are repeated observations of the same six disc IDs. No clinical inference.

## Reproduce

```sh
python -m pip install -r studies/025-depth-context/requirements.txt
python studies/025-depth-context/analyze.py --cache /path/to/private/cache
python studies/025-depth-context/plot.py
(cd studies/025-depth-context && python -m unittest -v)
```

The 28 MiB raw inputs can be reused from 024 (verify hashes) and must remain outside Git. Use `--offline` to consume an existing cache. The analysis intentionally imports the previously tested decoder and correlation implementation from 023/024. [Checkpoint results](results/checkpoints.csv) and [all 466 layer results](results/series.csv) are aggregate derived outputs.
