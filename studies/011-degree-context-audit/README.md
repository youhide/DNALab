# 011 · A boundary-dependent reversal in tissue network assortativity

**Exploratory methodological observation:** Does a change in the definition of endpoint degree reverse the apparent correlation of neighbouring cells, even when the set of edges being measured is identical?

![Degree-context audit](figures/degree-context.svg)

The induced-interior contact graphs in study [010](../010-degree-preserving-baseline/) often have positive degree assortativity. Meanwhile, prior epithelial research found a tendency for cells with many neighbours to have neighbours with fewer neighbours. This tension motivated checking whether a difference in graph definition, rather than biology, could explain an apparent contradiction.

This study is an original computational reanalysis of static public measurements. It is not an independently collected experiment, a preregistered test, or an assertion of a previously unknown biological mechanism.

## Same-edge control

For each graph, use the same undirected edges joining retained cells for both calculations:

1. **Original-graph degree:** endpoint degree measured in the original segmented contact graph (before restricting to the retained subgraph). These retained endpoint cells have already passed the border-exclusion criteria in 008/009.
2. **Induced-graph degree:** recompute endpoint degree counting only neighbours in the chosen retained subgraph. The comparison edge set is unchanged. Measure degree assortativity with symmetrized Pearson endpoint correlation in both cases.

The primary definition is exactly the largest retained connected component of each source graph from 010, using depth-1 boundary exclusion (and animal 3-pixel inferred contact threshold). We first illustrate the effect using dWL1. Other larval images test consistency of the same calculation; prepupal images are a different archived animal image group; the Arabidopsis leaf snapshots originate from an independent publication and graph-generation method. These are **cross-data checks**, not a blinded confirmatory split: aggregate induced results from these sources were already inspected in 010.

Sensitivity measures all retained components at both boundary depths and all three animal contact thresholds (1/3/5 pixels), alongside the primary largest-component condition. The 238 resulting rows are repeated analyses of 38 primary source graphs, **not 238 independent specimens or observations**.

### Exact covariance decomposition

Let \(D\) denote original degree, \(L\) denote how many neighbouring labels are omitted by a retained-node definition, and \(D-L\) denote induced degree. When taking expectations over the same symmetrized retained edges:

\[
\operatorname{Cov}(D_u-L_u,D_v-L_v) =
\operatorname{Cov}(D_u,D_v) +
\operatorname{Cov}(L_u,L_v) -
\operatorname{Cov}(D_u,L_v) -
\operatorname{Cov}(L_u,D_v).
\]

This identity separates the original endpoint covariance from the effect of removing neighbouring labels. The code checks its numerical residual for every row. Pearson correlation additionally divides by the endpoint degree variance; the covariance identity does not assume that variance is unchanged.

![Covariance decomposition](figures/covariance-decomposition.svg)

## Prior evidence and novelty check

- The primary Arabidopsis study by [Carter et al. (2017)](https://doi.org/10.1242/dev.157073), Figure 7 and its Aboav–Weaire discussion, already described a tendency for cells with more neighbours to have neighbours with fewer neighbours. Its mean-neighbour-degree analysis is related to but not identical with our symmetrized edge Pearson measure.
- [Sánchez-Gutiérrez et al. (2016)](https://doi.org/10.15252/embj.201592374) and [EpiGraph](https://doi.org/10.1093/bioinformatics/btz683) previously investigated organization beyond simple polygon distributions.
- Generic network sampling and degree-correlation biases are established, e.g. [What you see is not what you get: how sampling affects macroscopic features of biological networks](https://pmc.ncbi.nlm.nih.gov/articles/PMC3262296/) and [Sampling networks by nodal attributes](https://doi.org/10.1103/PhysRevE.99.052304). The present finite crop and same-edge definition audit is consistent with these broader issues.
- A focused literature search covered Aboav–Weaire tissue boundary correction, induced-subgraph assortativity, sign reversal and sampling effects. We did not establish priority for an exact tissue-specific report of this comparison. No claim of world-first discovery or new biological law is made.

## Reproduce

Use original checked input caches from 008 and 009 (or rerun without `--offline` to fetch them), then run:

```sh
OPENBLAS_NUM_THREADS=1 python studies/011-degree-context-audit/analyze.py --offline
(cd studies/011-degree-context-audit && python -m unittest -v)
```

All [numeric results](results/) derive from the pinned, attributed sources in the previous studies. No original source data or microscopy files are redistributed. No clinical or genetic intervention interpretation is supported.
