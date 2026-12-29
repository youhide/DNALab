# 024 — Wing-disc contact context across identified specimens

**Question:** Can the same-edge degree-context effect seen in 011–013 and 023 be reproduced on deposited contacts from separately identified Drosophila wing discs?

![Measured fixed apical correlations and per-disc sensitivity](figures/context-audit.svg)

## Source and frozen design

Paci et al. (2026), [3D epithelial cell topology tunes signaling range to promote precise patterning](https://doi.org/10.1073/pnas.2522727123), PNAS. The authors report N = 3 wing discs for their canonical depth-contact analysis (Fig. 2D). Their [repository](https://github.com/fberkemeier/MultiLayer-NotchDelta/tree/3b57131a149ff4723dbdf43e401c0ee2cbb141af/data) includes depth-resolved matrices and cell geometry, three canonical regions and three Mbs-RNAi comparison regions. This study does not run a signaling model, interpret molecular regulation, or estimate a perturbation effect. The six distinct disc IDs are the source units; individual donor/larva IDs are not supplied, and independence across six animals is therefore not asserted.

- Exact file hashes are in [inputs.json](inputs.json). The input archive is approximately 30 MB; use only the original numeric adjacency/geometry and the metadata for spacing. Do not use source signaling labels or biology-model outputs. No original data files redistributed.
- Primary: apical layer 0 of all three canonical discs; central 50% of observed x coordinate extent, following study 023. Reference degrees and induced degrees are compared on identical retained edge lists using the [023 estimator](../023-annotated-embryo-context/analyze.py).
- Sensitivity rules set before evaluating correlations: all six discs; nominal 0, 5, 10 and 20 μm depth based on deposited spacing; nearest existing layer with ties to lower index; x and y axes; central 25, 50 and 75% of each present-cell coordinate extent. Each disc has 24 settings, not 24 specimens. All widths are relative to each observed extent, not equal-area windows.
- Matrix shape, label order, positive contact support reciprocity, zero diagonal, finite nonnegative values and present endpoints checked. The weights themselves can be asymmetric; positive reciprocal support is used, not weight magnitude. A cell is present if its area is positive and centroid finite. Zero-area rows are absent; contact with an absent endpoint is rejected. Source tables include all layer labels, including absent cells. Canonical sheet names are frame_N and comparison sheet names numeric; verify their full sequence.
- The published graph is the reference, not complete tissue ground truth. The one-hop halo restores that reference exactly by retaining all source contacts of retained cells. A guard may leave too few informative edges; undefined correlations are kept as NaN, not substituted with zero. The deposited discs themselves are finite segmented regions.

## Reproduce

```sh
python -m pip install -r studies/024-wing-disc-context/requirements.txt
python studies/024-wing-disc-context/analyze.py --cache /path/to/private/cache
python studies/024-wing-disc-context/plot.py
(cd studies/024-wing-disc-context && python -m unittest -v)
```

The analysis imports the fixed audit from study 023. Use `--offline` with previously validated files. See [results](RESULTS.md) and [all 144 settings](results/audit.csv).
