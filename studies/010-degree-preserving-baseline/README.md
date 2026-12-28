# 010 · What neighbour-count histograms cannot explain

**Question:** Do the observed epithelial contact graphs contain local triangle closure beyond what their node-degree sequence alone constrains?

![Observed graph comparison](figures/observed-vs-null.svg)

This study compares real contact graphs from the previously validated [Arabidopsis adjacency records](../008-pavement-cell-adjacency/) (seven last available leaf snapshots) and the independently reconstructed [Drosophila binary-mask graphs](../009-animal-epithelial-adjacency/) (15 larval, 16 prepupal images) with an explicitly **nonspatial computational reference**. The purpose is to establish a graph-theoretic baseline, not model live tissues, transport, disease or biological interventions.

## Sources and graph selection

The two preceding studies pin all source URLs, commits, checksums and author attribution. Their original repository files are cached locally, not redistributed. No new imaging or biological material is used. All 38 primary source graphs use depth-1 boundary exclusion, with the 3-pixel inferred contact criterion for Drosophila and the original deposited adjacency for Arabidopsis. Unlike local-degree histograms in 008 and 009, the current analysis uses the **induced graph of retained labels** to ensure the node set stays fixed. It then selects the largest connected component (ties resolved by smallest node ID). Sizes and the number of removed components are reported; this selection can be substantial, especially in incomplete plant segmentations. Sensitivity also uses depth-2 exclusion for three illustrative graphs defined by source identifiers.

Images are not known to correspond one-to-one with independent animals; multiple images may share a specimen. Plant folders identify seven leaves, not a confirmed count of separate plants. The computational draws are not specimens. No cell-level statistical tests or treatment/stage/species comparisons are performed.

## Method

- Compute observed triangle closure (global transitivity = three times the triangle count divided by the number of unordered two-edge wedges), and assortativity (Pearson correlation of degrees of endpoints across undirected edges).
- Draw 32 independently seeded finite degree-preserving randomizations of each selected component. An undirected double-edge swap chooses two distinct uniformly sampled edges, chooses one of two reconnection pairings with equal probability, and rejects shared endpoints, duplicate edges or self-loops. Every accepted swap preserves the exact degree of every original node. The randomization is an unweighted graph reference, not an optimization process.
- Primary chain length is eight proposed swaps per original edge; the three illustrative graphs also use sixteen proposals per edge. We log acceptances, original-edge overlap, and resulting component count. Each draw starts from the observed graph. Disconnected outcomes are retained and labeled; connectivity is not constrained by the reference.
- Compare every observed graph with its own randomized summary; inspect transitivity and degree correlations within those bounds. No assumption of an exactly uniform graph sampler or formal p-value is made. Seed control and the length sensitivity do not prove convergence to a uniform ensemble.

![Finite randomization sensitivity](figures/rewiring-sensitivity.svg)

Unrestricted rewiring destroys geometric locality, planarity, area relationships, tissue boundaries and any physical assumptions about interfaces. A tissue graph is expected to have more closed wedges than this nonspatial reference. The comparison establishes that the degree sequence alone does not force the observed closure, but **cannot identify its developmental cause or establish biological superiority**. A geometry-preserving null model would be a distinct and stronger question. Related prior research includes [EpiGraph](https://doi.org/10.1093/bioinformatics/btz683), which examines tissue graphlets against geometrically structured reference tessellations.

## Reproduce

After running 008 and 009 with their checksum-verified inputs cached and installing `requirements.txt`:

```sh
OPENBLAS_NUM_THREADS=1 python studies/010-degree-preserving-baseline/analyze.py --offline
(cd studies/010-degree-preserving-baseline && python -m unittest -v)
```

Omit `--offline` to fetch the prior verified data. Results and all 1,408 finite reference-draw summaries are in [results/](results/); biological source labels are not committed. See [RESULTS.md](RESULTS.md). These randomized graphs do not represent living-cell rearrangement or any form of biological intervention.
