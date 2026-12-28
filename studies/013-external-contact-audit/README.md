# 013 — External empirical contact-network audit

**Question:** Does the same-edge degree-context correction from [011](../011-degree-context-audit/) and [012](../012-planar-crop-control/) transfer to an independently published mammalian segmentation dataset?

![Measured degree correlations](figures/external-audit.svg)

The answer is yes for the two recorded mouse-paw regions examined here: restricting neighbour counts reverses the sign, while retaining the original degree of each endpoint reproduces the reference exactly. This is an external-source computational check, not a new biological finding or replication across animals.

## Source and frozen design

- Yamamoto et al., 2022, [Probing the rules of cell coordination in live tissues by interpretable machine learning based on graph neural networks](https://doi.org/10.1371/journal.pcbi.1010477), PLOS Computational Biology. The article is CC BY and its data availability statement links the authors' [repository](https://github.com/NoneqPhysLivingMatterLab/cell_interaction_gnn).
- Two basal epidermal hind-paw segmentation movies, W-R1 and W-R2, explicitly described as regions of the **same mouse**. Pinned repository commit `019b9ca0d6a0754a1bc5171cf5473e9bb2ade55e`; two 15 × 460 × 460 uint16 label arrays, exact URLs and SHA-256 in [inputs.json](inputs.json). The source repository contains Apache-2.0 license text; this does not establish a separate license for every input image. No original masks or image pixels are redistributed here. Plots use derived numerical coordinates and inferred graph edges.
- Fixed first recorded frame per region is primary; frames 7 and 14 are repeated-snapshot sensitivity only. Primary digital contact threshold is 2 shared face pixels (motivated by the paper's >1 pixel contact criterion but not an equivalent segmentation algorithm); thresholds 1 and 3 are sensitivity. No claim of calibrated physical distances.
- Source masks contain zero-labelled gaps. Count direct positive-face pairs before inferring adjacency with the nearest-label face-count proxy used in 009. Preserve the archived label IDs; exclude labels touching the image border before/after gap filling, labels smaller than 10 pixels, fragmented labels, and their one-hop neighbours from the source-interior sample.
- For each threshold, use the largest connected component of either the source interior or its fixed central half (centroids in [115,345) on both axes). Apply the identical same-edge original/induced degree comparison as 011 and halo/guard estimator definitions as 012. The original graph is an algorithmically inferred reference, not biological ground truth. Its edges crossing outside the archived field of view are unknowable.
- Report correlations, signed differences, covariance components, guard edge counts and absolute errors. There is no specimen-level hypothesis test: two regions and repeated images from one mouse provide no independent mouse replication.

![Derived maps of the fixed central crop](figures/external-crop-maps.svg)

## Reproduce

From the repository root, use the pinned requirements and run:

```sh
python studies/013-external-contact-audit/analyze.py
(cd studies/013-external-contact-audit && python -m unittest -v)
python studies/013-external-contact-audit/analyze.py --offline
```

The first invocation retrieves and verifies the two public source files. The offline invocation requires the verified local cache. No live connection to biological equipment is involved.

See [results and caveats](RESULTS.md) and machine-readable [audit](results/audit.csv) / [label quality control](results/label-qc.csv).
