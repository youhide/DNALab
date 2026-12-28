# 007 · Tissue topology beyond DNA transcription

**Question:** How similar are local cell arrangements across different plant and animal tissues, and what can a local histogram tell us about the connectivity of the whole tissue?

![Empirical polygon distribution](figures/empirical-topology.svg)

We reanalyze five previously published samples (5,217 measured cells altogether): fruit fly larval wing disc, frog tadpole tail epidermis, Hydra outer epidermis, Anagallis shoot meristem and cucumber epidermis. These are selected comparative observations, not representative samples of entire kingdoms.

## Provenance and attribution

- Patel AB, Gibson WT, Gibson MC, Nagpal R (2009), [Modeling and Inferring Cleavage Patterns in Proliferating Epithelia](https://doi.org/10.1371/journal.pcbi.1000412), **[Table S1](https://doi.org/10.1371/journal.pcbi.1000412.s003)**, published under Creative Commons Attribution. The small legacy DOC is fetched and pinned by SHA-256; only numeric table facts are extracted. Original data attribution is to the measuring researchers.
- The three animal samples come from Gibson et al. (2006), [Nature](https://doi.org/10.1038/nature05014), raw counts in Methods, accessible via the [authors' institutional copy](https://genepath.med.harvard.edu/~perrimon/papers/Gibson.nature.pdf). The table's Xenopus 3–9 side categories contain 1,049 of 1,051 cells; the remaining two are documented as ten-sided in the primary report. The analysis restores this category explicitly and checks exact animal counts against the primary report.
- Anagallis data were credited to Jacques Dumais in Patel et al., from [Kwiatkowska and Dumais (2003)](https://doi.org/10.1093/jxb/erg166); cucumber data from original Lewis studies, cited in Patel et al. We reconstruct integer counts uniquely consistent with sample size and reported rounding, and distinguish them from directly verified animal counts.
- Xin et al. (2018), [PLOS ONE](https://doi.org/10.1371/journal.pone.0205834), also used these data as comparative benchmarks. No reused simulation output is counted as a measurement.
- A separate dataset challenges generalizing the pattern: Carter et al. (2017), [Pavement cells and the topology puzzle](https://doi.org/10.1242/dev.157073), documented much broader neighbour counts in Arabidopsis pavement-cell tissue. That paper is published CC BY 3.0. These five samples therefore do not establish a universal epithelial distribution.

## Analysis

A polygon's number of sides is a proxy for cell-neighbour number under a simple planar junction model (e.g. no four-way junctions); real microscopy has exceptions. We report the mean, population standard deviation and six-sided fraction per sample, and pairwise total variation of the observed discrete distributions (half the L1 distance). No common physical length scale is asserted: these are dimensionless side counts, not areas, cell-wall thickness or permeability.

Cells within a specimen may be correlated, and the published aggregates do not identify all replicate specimens or provide their within-specimen distributions. Therefore we calculate descriptive distances without p-values, resampled cell-level confidence intervals or any claim of statistical equivalence. Samples differ by tissue, developmental state, and historical microscopy procedures; the curated set was selected by earlier authors for a shared topology pattern.

![Abstract graph illustration](figures/abstract-connectivity.svg)

**Separate educational simulation.** Two finite connected undirected graphs have sixteen nodes of degree three each. The example uses a lazy random walk on abstract nodes to illustrate that identical histograms do not specify which nodes connect across an arbitrary group boundary. The state variable is a probability, not a biological material or organism. It is not a model of a cell, actual tissue dynamics, tumor spread, disease intervention, or a fit to these data.

## Reproduce

From repository root, after installing `requirements.txt`:

```sh
python studies/007-tissue-topology/analyze.py
python studies/007-tissue-topology/simulate.py
(cd studies/007-tissue-topology && python -m unittest -v)
```

Use `--offline` to rerun after caching the verified input. The legacy DOC stays local and is never executed or distributed. Only numerical aggregates and newly generated charts are committed.

Read [RESULTS.md](RESULTS.md) for numerical results and remaining questions.
