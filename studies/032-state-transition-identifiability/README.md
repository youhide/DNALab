# 032 — Cell-state reprogramming: identifiability in an abstract model

**Question:** Can repeated state-count snapshots determine whether individual entities changed state?

![Abstract state-count observations and alternative transition tables](figures/state-identifiability.svg)

This is a **separate theoretical study**, not an experiment on cells or a model of a specific genetic intervention.

Weinreb et al. (2018), [doi:10.1073/pnas.1714723115](https://doi.org/10.1073/pnas.1714723115), formalize the limitations of inferring dynamics from single-cell snapshots. Weinreb et al. (2020), [doi:10.1126/science.aaw3381](https://doi.org/10.1126/science.aaw3381), provide published evidence that directly measured lineage histories carry information absent from expression alone. Our illustration provides a small, exact integer counterexample to snapshot-based identification; it does not claim this limitation as new.

## Model

- Three abstract labels A, B, C, 20 conserved synthetic entities; snapshots are (12,6,2), (8,8,4), and (6,8,6). These counts are chosen for illustration, not fitted to any organism.
- A transition table is a nonnegative 3-by-3 integer matrix with the initial counts as row sums and later counts as column sums. We enumerate feasible tables for each interval and count possible table sequences. No birth, death, spatial migration or molecular regulation is represented.
- Total off-diagonal entries describe **net between-snapshot label changes**, not hidden events within an interval, phenotype conversion, or intervention efficacy.
- Independently verify the exact theoretical extrema by enumerating all 12,870 integer tables with eight entities. Demonstrate ambiguity and counterexamples with unique or fixed change counts.

Studies 028–031 measured distinct systems; neither their shapes nor their aggregate transcript distances are state-count or lineage data. Importing those distances into this abstract model as transition probabilities would be invalid.

## Reproduce

```sh
python -m pip install -r studies/032-state-transition-identifiability/requirements.txt
python studies/032-state-transition-identifiability/analyze.py
python studies/032-state-transition-identifiability/plot.py
(cd studies/032-state-transition-identifiability && python -m unittest -v)
```

[Results](RESULTS.md) · No input biological data or intervention instructions.
