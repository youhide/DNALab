# 028 — Sarracenia: morphology and causal ambiguity

**Question:** Do regional differences in cell division planes uniquely identify the mechanism producing a complex leaf shape?

![Published comparison and abstract order-of-events counterexample](figures/morphogenesis-context.svg)

## Empirical source

Fukushima et al. (2015), [Nature Communications 6:6450, doi:10.1038/ncomms7450](https://doi.org/10.1038/ncomms7450), examined *Sarracenia purpurea* hollow and ridge regions. Figure 3j reports 254 metaphase-cell observations from 2,022 transverse sections of 67 leaf primordia. It compares regional division angles by layer using Mann–Whitney tests. We transcribe the displayed sample counts and rounded p-values in `published_figure3j.csv` and compare six layer-level p-values under BH and Bonferroni adjustments. Middle L3 has no reported ridge comparison; it is excluded from adjustment but retained in the count audit.

The specimen-to-cell allocation, individual angle observations, and donor identities are unavailable in this audit. Attempts to obtain the supplementary PDF through the publication repository failed; we do not reconstruct raw angles from the violins. Correcting the published p-values does not correct for repeated measurements of a primordium, or establish independent biological replication.

Whitewoods et al. (2020), [Science 367:91–96, doi:10.1126/science.aay5433](https://doi.org/10.1126/science.aay5433), describe a separate polarity-field growth model that also accounts for the observed Sarracenia division orientations. They emphasize directional growth and model division orientations as an emergent property rather than a prescribed cause. These are alternative modelling explanations, not evidence that one paper has been disproved by the other.

## Abstract simulation (not plant data)

Construct square/rectangular tilings with exact coordinate arithmetic. Two histories realize the same prescribed axis sequence:
1. Division first: bisect every cell along the chosen axis, then globally double tissue extent along that axis.
2. Growth first: double extent along that axis, then each cell divides perpendicular to its longest axis (the shorter dividing line).

For initial aspect ratios 3/4, 1 and 5/4, doubling either axis makes that axis strictly longer. Evaluate all 256 eight-step x/y sequences for each starting aspect ratio (768 synthetic cases). At every cycle boundary compare all cell rectangles exactly. The final geometry, cell count and contact network are identical if rectangles coincide. At the middle of each cycle, record cell number and mean cell area, which differ. The construction illustrates why a snapshot and observed division direction cannot by themselves resolve temporal causal order. It is not a full vertex model, a fitted Sarracenia tissue or a new biological mechanism.

## Reproduce

```sh
python -m pip install -r studies/028-sarracenia-morphogenesis-context/requirements.txt
python studies/028-sarracenia-morphogenesis-context/analyze.py
python studies/028-sarracenia-morphogenesis-context/plot.py
(cd studies/028-sarracenia-morphogenesis-context && python -m unittest -v)
```

Only transcribed aggregate numerical facts and original abstract simulation outputs are shared; no source images or contact graphs are redistributed. See [results](RESULTS.md).
