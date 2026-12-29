# Results — Sarracenia division evidence and a causal-order counterexample

## Published observations: numerical check

Figure 3j from Fukushima et al. reports the following original rounded p-values for hollow-versus-ridge comparisons. Of 254 cell observations, 243 are allocated to six tested layer categories and 11 to middle L3 (no hollow-versus-ridge test). The latter must not be treated as a zero-cell ridge sample.

| Tissue layer | Hollow cells | Ridge cells | Published p | BH adjusted | Bonferroni |
|:--|--:|--:|--:|--:|--:|
| Adaxial L1 | 34 | 3 | 0.08 | 0.135 | 0.48 |
| Adaxial L2 | 11 | 10 | 0.0000057 | 0.0000342 | 0.0000342 |
| Adaxial L3 | 8 | 17 | 0.000022 | 0.000066 | 0.000132 |
| Abaxial L1 | 37 | 32 | 0.79 | 0.90 | 1 |
| Abaxial L2 | 36 | 22 | 0.09 | 0.135 | 0.54 |
| Abaxial L3 | 11 | 22 | 0.90 | 0.90 | 1 |

Only the two inner adaxial contrasts remain below 0.05 after either adjustment across the six displayed tests. Those categories comprise 46 of 254 cell observations; the result is localized, not evidence that all cell layers behave alike. It does not establish absence of effects in the other layers. The counts are observations, **not numbers of independent plants**. Adjusting across the six p-values addresses test multiplicity only; the original test dependence and primordium allocation cannot be audited without raw data.

## Synthetic counterexample: identical observed tissue, different order

The figure illustrates one axis choice starting from a single unit square. In history A, division creates two half-area rectangles, then directed expansion restores unit area. In history B, expansion gives one twice-unit-area rectangle, then a division perpendicular to its longest axis makes two unit squares. Both endpoints contain exactly two identical unit squares.

The same identity holds at each cycle in all 768 combinations of three starting aspect ratios and 256 eight-step axis sequences. There are 6,144 exact cycle-endpoint comparisons, each with identical coordinates in both histories, and 256 final rectangles in each case. The intermediate number of cells differs twofold and the intermediate average area fourfold. Geometry and adjacency alone at paired endpoints cannot identify the order of these two operations. The equality is an algebraic consequence of the deliberately simple construction, not empirical evidence. It is not universal: the shortest-plane rule may select a different axis outside the stipulated aspect-ratio range, as the negative-control unit test demonstrates.

## What this establishes (and does not)

The published anatomical differences of Sarracenia are consistent with multiple interpretations of tissue morphogenesis. Fukushima et al. prescribe regional division directions in a vertex model, whereas Whitewoods et al. show a growth-first explanation compatible with observed directions using a polarity-field model. Our independent mathematical illustration explains the narrow measurement problem: the same final tiling and division orientations can arise through different event order. It neither reproduces those full models nor decides which biological explanation is correct.

Resolving temporal precedence would need existing time-resolved observations of cell shape and growth before, during and after division, matched anatomical regions, verified primordium-level identities, and a prespecified comparison of the competing models against those observations. This is a future empirical validation target, not a new biological finding or an experimental intervention protocol.

Five unit tests pass; the analysis and figure reproduce byte-for-byte.
