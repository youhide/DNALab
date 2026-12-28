# Results · geometry and topology

![Measured topology](figures/empirical-topology.svg)

Across 5,217 observed cells in the five published samples:

| Tissue | Cells | Mean sides | Population SD | Six-sided cells |
|:--|--:|--:|--:|--:|
| Drosophila wing disc | 2,172 | 5.931 | 0.856 | 45.72% |
| Xenopus tail epidermis | 1,051 | 5.939 | 0.967 | 42.91% |
| Hydra outer epidermis | 602 | 5.972 | 0.863 | 46.18% |
| Anagallis meristem | 392 | 5.944 | 0.846 | 47.96% |
| Cucumber epidermis | 1,000 | 5.996 | 0.827 | 47.40% |

Pairwise total variation varies from 1.78% (Drosophila/Hydra) to 8.72% (Xenopus/Cucumber). Plant–animal pairs overlap the range of animal–animal pairs in this deliberately selected dataset. The similarities are descriptive, not statistical equivalence or evidence that tissue mechanics are identical.

The comparison reinforces an important distinction: polygon side counts describe local topology, not material properties or dynamic behavior. The same histogram can arise from multiple arrangements and developmental mechanisms. The earlier Arabidopsis pavement-cell study also shows that selected plants need not fit this shared pattern.

![Abstract simulation output](figures/abstract-connectivity.svg)

The abstract random-walk graphs both have exactly 16 nodes and 24 edges with all degrees equal to three. Graph A has ten edges across the arbitrary grouping; Graph B has two. Starting with probability uniformly distributed across the left group, the right-group probability after the first step is 0.2083 versus 0.0417. The curves illustrate only a property of these example graphs. Identical local degree cannot determine their adjacency matrices or group-to-group connectivity. The simulated curves are not empirical results.

## Next questions

- Use independently published segmentation/adjacency data to measure degree within individual tissue images while excluding incomplete edge cells and respecting specimen-level dependence.
- Validate label conventions, possible multiway junctions and segmentation errors before comparing different tissue assays.
- Keep claims on geometry separate from mechanical or transport measurements. No claims about mutation, cancer resistance, treatment or human health follow from these observations.

All measured distributions, descriptive measures, and simulation traces are in [results/](results/).
