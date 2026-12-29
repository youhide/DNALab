# Results — depth-limited contacts

## Primary fixed apical edge comparison

| Canonical disc | Surface edges | Cumulative edges to 20 μm | Added contacts between already apical labels | Surface r | Cumulative degree r on same surface edges | Δr |
|---|---:|---:|---:|---:|---:|---:|
| wd_1 | 331 | 544 | 148 | +0.1346 | +0.2640 | +0.1294 |
| wd_2 | 210 | 439 | 92 | +0.1041 | +0.2854 | +0.1814 |
| wd_3 | 241 | 462 | 123 | +0.0790 | +0.1970 | +0.1180 |

All three canonical discs shift upward in cumulative-minus-apical degree correlation. No primary sign reversal occurs. Of 663 added cumulative contacts, 363 join two cell labels that were both present in the surface image; 204 cross to nonapical labels and 96 join two nonapical labels. Those contacts were not jointly visible in the surface contact network even though both corresponding cells could already be seen.

The union's correlation across **all its own edges** is a different estimator and must not be substituted for the fixed-edge result. Mean cumulative degrees for apical cells increase from 5.00–5.25 to 8.07–8.49 at the primary depth, consistent with the source paper's previously reported depth-dependent neighbourhood expansion.

## Sensitivity

All 466 source layers passed the exact reciprocal-support and label QC. Fixed-edge comparison across cumulative layers yields 299 upward changes, 161 downward, and six zero (the six apical baselines). The span is −0.1591 to +0.2596. Eleven strict flips occur, all in one of the three Mbs-RNAi discs, but none remain when both absolute correlations must reach 0.05; this is a descriptive threshold, not a significance test. There are no canonical sign flips. The comparison group is not interpreted as a perturbation effect.

The incident-depth reconstruction restores every reference endpoint degree and reproduces all 466 fixed-edge correlations exactly. This is mathematical recovery given the full archived layer graph, not an imputation method for missing microscopy.

## Exploratory correction comparison

Adding only missing contacts that touch a nonapical label, as if the limitation were exclusively an exterior spatial boundary, fails to restore endpoint degrees in 459 of 466 settings. This includes all three primary comparisons:

| Disc | Outside-label-only r | Full incident-depth r | Fixed endpoints with incorrect degree |
|---|---:|---:|---:|
| wd_1 | +0.0498 | +0.2640 | 109 |
| wd_2 | +0.0517 | +0.2854 | 70 |
| wd_3 | +0.0447 | +0.1970 | 83 |

This comparison was added after the first cumulative-depth run. Importantly 012–024 never claimed a spatial halo could reconstruct unobserved depth contacts. A depth-limited graph needs additional adjacency even between cells that already appear inside the observed region. The maximum numerical outside-only r error across these settings is 0.2672; no error remains with complete incident-depth adjacency.

The author team's contact-depth findings were already published; our result is a reanalysis showing degree-context sensitivity and why outside-label-only recovery is inadequate in this dataset. It is not a priority claim or a new mechanism. Multiple labeled discs are valuable, but donor identities, segmentation errors and unobserved external contacts remain limitations.
