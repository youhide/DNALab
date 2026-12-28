# 008 · Real Arabidopsis leaf neighbourhoods

**Question:** Does the similar polygon histogram observed in the five selected tissues of [study 007](../007-tissue-topology/) also characterize actual Arabidopsis pavement-cell networks?

![Observed tissue centroid maps](figures/centroid-map.svg)

These are newly rendered data-point maps from measured cell centroids, not microscope photographs or a simulated tissue. Grey points identify excluded/incomplete neighbourhoods; coloured points have recorded non-background neighbours. Axes are source image pixels, not calibrated physical distance. Image extents differ, so these panels do not measure physical growth.

## Provenance

Carter R, Sánchez-Corrales YE, Hartley M, Grieneisen VA, Marée AFM (2017), [Pavement cells and the topology puzzle](https://doi.org/10.1242/dev.157073), *Development*, [open access CC BY 3.0](https://orca.cardiff.ac.uk/id/eprint/120518/). The paper's data availability section explicitly links the [author-maintained PCTopology repository](https://bitbucket.org/mareelab/PCTopology). Source revision: `a89f25067458c8616b83897cec34b60a56be240a`. The paper reports segmentations curated by the original investigators, seven speechless (`spch`) leaves and repeated imaging. Study 008 analyzes only those archived leaf networks. This is a computational reanalysis; we do not create or modify organisms.

The [input manifest](inputs.json) pins the first and last available adjacency records in each of seven named source folders (14 records) and two small segmentation PNGs for independent label-geometry QC. Each file has an immutable revision URL and SHA-256. These endpoints are source acquisition indices, not time-matched measures across specimens; we make no assumption of identical elapsed time. Centroid fields are absent in some source records, so the numerical centroid map uses the one leaf whose two endpoint records both include them.

The article is CC BY 3.0; the separately linked source repository does not display a standalone data license in its root. We therefore retain original segmentation files, adjacency JSON and upstream code only in the local data cache and do not redistribute them. Published outputs are independently calculated factual aggregates and original charts. Source attribution remains with the original investigators. This does not grant a license to those original files.

## Method

1. Read source adjacency dictionaries, verify label IDs, absence of self-links/duplicate neighbours, exact degree count (excluding the background ID zero), and reciprocal edges. Non-standard numeric sentinel values in unused source fields are not interpreted.
2. Exclude any node adjacent to background and background itself (depth 1), as in the original authors' analysis. Sensitivity removes an additional layer of neighbours of excluded edge nodes (depth 2). For retained nodes, degree still counts all non-background original neighbours, not only the induced interior graph. The stricter rule may heavily reduce usable data.
3. Calculate histograms, six-neighbour fraction, mean and population SD within each leaf snapshot. Report missing estimates when the denominator is zero; early snapshots with very small denominators are not reliable population summaries.
4. Independently decode RGB label IDs and count all distinct positive label pairs sharing a horizontal or vertical pixel face in the earliest and latest `2823_PA` segmentation PNGs. Compare with the deposited graph as a geometric QC check; the authors use a boundary/proximity procedure, not our strict pixel-face rule. Disagreements are reported, not overwritten. These images are not new ground-truth segmentations.
5. Plot the seven last snapshot histograms and compare descriptively with the polygon-side range in study 007. Because a polygon side is only approximately equivalent to a unique neighbour in real tissue, and original source procedures differ, this is not a statistical head-to-head comparison.

![Observed degree distributions per leaf](figures/leaf-distributions.svg)

## Reproduce

From repository root, with `requirements.txt` installed (Pillow is a Matplotlib dependency):

```sh
python studies/008-pavement-cell-adjacency/analyze.py
(cd studies/008-pavement-cell-adjacency && python -m unittest -v)
```

Use `--offline` after populating the checked cache. See [RESULTS.md](RESULTS.md) and [numeric tables](results/). No new biological manipulations, tissue transport experiments, clinical or medical conclusions are involved.
