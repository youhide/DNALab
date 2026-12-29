# Boundary-dependent sign reversal in cellular contact-network degree correlations

**Computational research note · preliminary, for critical review · not peer-reviewed**

Updated 2026-12-29: incorporates studies 023–026 without replacing the earlier results.

## Abstract

A spatially restricted tissue graph can measure the very same cell-contact edges with two different definitions of endpoint degree. We audited this distinction in public Arabidopsis leaf, Drosophila wing and mouse hind-paw segmentation datasets. Original-context endpoint correlation was negative in every one of 38 exploratory plant/fly graphs; recomputing degree within the retained component reversed the sign in 36. An exact covariance identity separates the effects of removed neighbours. In 400 synthetic planar crops, the correlation always shifted upward, although reversal was not universal. In two independently published mouse skin regions from one animal, the fixed estimator comparison again reversed the sign. A one-neighbour halo recovers the original-reference statistic exactly when adjacency is known, while a guard ring changes the edge sample. Subsequent audits of deposited Drosophila contacts identify both upward and downward shifts, including sign reversals in both directions. A separate depth audit shows that even retaining all visible cell identities does not guarantee retaining all contacts between them. The results motivate an explicit same-edge sensitivity audit before interpreting tissue topology; they do not establish a new biological mechanism or independent biological replication.

## Measurement target

Let G be the available original contact graph, S the selected region, and E(S) the edges with both endpoints in S. Define D as degree in G, L as the number of neighbours outside S, and D−L as degree in the induced graph. Use symmetric Pearson correlation on E(S), with both orientations of each undirected edge. Keep E(S) fixed throughout.

![Illustrative same-edge degree context diagram](same-edges.svg)

This schematic uses an artificial graph, not cells or observed tissue. The example edge set contains three edges; only the endpoint degrees change. The effect on a larger graph depends on its whole joint degree distribution.

The exact identity on that same edge sample is:

```
Cov(Du − Lu, Dv − Lv)
  = Cov(Du, Dv) + Cov(Lu, Lv) − Cov(Du, Lv) − Cov(Lu, Dv)
```

The covariance of removed-neighbour counts and the cross terms can therefore alter the numerator, while endpoint variance also changes. No sign reversal is mathematically guaranteed.

## Evidence

| Evidence condition | Source units (not independent specimens) | Original-context r | Induced-context r | Reversals |
|:--|--:|--:|--:|--:|
| Arabidopsis leaves, exploratory | 7 snapshots | −0.2028 | +0.0891 | 6/7 |
| Drosophila larval wing, illustrative image | 1 image | −0.2107 | +0.0544 | 1/1 |
| Drosophila larval wing, other images | 14 images | −0.1981 | +0.0456 | 13/14 |
| Drosophila prepupal wing | 16 images | −0.2042 | +0.0998 | 16/16 |
| Mouse hind-paw W-R1, fixed first frame | 1 region | −0.2170 | +0.1111 | 1/1 |
| Mouse hind-paw W-R2, fixed first frame | 1 region | −0.2222 | +0.0711 | 1/1 |

The first four rows report equal-graph means in [011](../../studies/011-degree-context-audit/RESULTS.md). The last two are primary source-interior results from [013](../../studies/013-external-contact-audit/RESULTS.md), and both regions belong to **one mouse**. The two initial counterexamples (dWL9: −0.2092 → −0.0287; 3002_PA-T09: −0.2197 → −0.0070) show why reversal should not be generalized. Across 238 exploratory repeated settings all shifts were positive, with 229 sign flips. Covariance identity absolute residual was ≤2.22×10⁻¹⁶.

![Observed exploratory degree context comparisons](../../studies/011-degree-context-audit/figures/degree-context.svg)

For mathematical ground truth, [012](../../studies/012-planar-crop-control/RESULTS.md) generated uniform-random and jittered planar point sets (40 independent seeds per family) and applied five fixed crop shapes. All 400 shifts were positive, but neither family reversed in any of 40 large-square crops. The small-minus-large mean shift was +0.1368 for uniform and +0.1827 for jittered point sets; approximate Bonferroni-adjusted seed bootstrap intervals excluded zero for both contrasts. This establishes the behavior for these synthetic geometries, not for living tissue.

![Synthetic window comparison](../../studies/012-planar-crop-control/figures/crop-shift.svg)

The fixed metric transferred to an independently authored mouse dataset in 013. Across 36 repeated ROI/frame/threshold combinations all shifts (+0.221 to +0.404) were positive and all signs reversed. These settings are sensitivity analyses, not 36 independent animals. A negative measurement control is important: the archived masks encode zero-labelled membrane gaps and yield no direct face contacts between positive IDs. Nearest-label gap filling produces a contact proxy, not verified physical adjacency; the original graph is not ground truth.

![Mouse external-source audit](../../studies/013-external-contact-audit/figures/external-audit.svg)

## Later external-source checks: direction is not universal

[023](../../studies/023-annotated-embryo-context/RESULTS.md) uses reciprocal contact annotations from a separate published recording of one Drosophila embryo rather than contacts inferred from image gaps. Its fixed first-frame central-half crop gives −0.132248 → +0.019052 on 7,994 identical edges. The original paper flags an unusual fold in this recording, so this is not a representative embryo sample.

[024](../../studies/024-wing-disc-context/RESULTS.md) uses six deposited wing-disc IDs (three canonical and three comparison), with unknown donor animal identities. All three fixed primary comparisons shift upward, but neither primary sign reversal has both |r| ≥ 0.05. The subsequent analysis expands the demonstrated limitations of the earlier exploratory result.

| Spatial crop sensitivity | Repeated settings | Upward | Downward | Negative → positive | Positive → negative | Exact halo references |
|:--|--:|--:|--:|--:|--:|--:|
| 023 · one embryo, 60 frames | 540 | 522 | 18 | 263 | 0 | 540/540 |
| 024 · six disc IDs | 144 | 103 | 41 | 46 | 18 | 144/144 |

![Measured wing-disc sensitivity](../../studies/024-wing-disc-context/figures/context-audit.svg)

The largest downward shift in 024 is −0.3966. Of its 64 sign flips, 23 have both |r| ≥ 0.05, including flips in both directions. This threshold is descriptive, not a test of significance. These repeated settings are not independent biological samples; do not pool their counts into an estimated prevalence in nature.

[026](../../studies/026-meristem-context/RESULTS.md) extends the fixed audit to eight individually identified wild-type Arabidopsis shoot apical meristems from Matz et al. (2022). All eight first-frame central-half x crops shift upward on 3,323 retained contacts overall; seven flip, including two with both absolute correlations ≥ 0.05. Across all 240 repeated cuts and frames, 207 increase, 33 decrease, 111 flip negative-to-positive and 14 positive-to-negative. Every plant has a downward counterexample. The halo exactly recovers the source degrees and correlation throughout. The authors already calculate central-cell network features using the whole available contact graph, so we do not imply a flaw in their published method. Distinct plant IDs strengthen the measurement-context transfer but do not show a new biological mechanism.

![Measured meristem context in eight identified plants](../../studies/026-meristem-context/figures/meristem-context.svg)

## Depth context: a different kind of incomplete contact graph

[025](../../studies/025-depth-context/RESULTS.md) retains the apical edge set E0 of the same six disc IDs from 024 and compares endpoint degrees on E0 with degrees after accumulating all observed contacts through deeper layers. This is a cumulative contact union across sections of a static specimen, rather than a time series or a signal-transmission measurement. Its contrast is **cumulative minus apical r**, not the spatial-crop-minus-original direction used above.

| Canonical disc | Apical r | Cumulative r through nominal 20 μm | New edges joining already apical labels |
|:--|--:|--:|--:|
| wd_1 | +0.1346 | +0.2640 | 148 |
| wd_2 | +0.1041 | +0.2854 | 92 |
| wd_3 | +0.0790 | +0.1970 | 123 |

![Measured fixed-apical-edge depth sensitivity](../../studies/025-depth-context/figures/depth-context.svg)

Of 663 new contacts in this primary comparison, 363 join two already apical labels, 204 connect apical to nonapical labels, and 96 connect two nonapical labels. Across all 466 available layers, the contrast is positive 299 times, negative 161 times and zero at the six apical baselines. Complete incident-edge restoration recovers the archived reference exactly in all 466; adding only contacts to nonapical labels leaves incorrect degrees in 459 settings. The latter is an exploratory comparison, not a prospective test. The source study already established depth-related neighbourhood expansion; the present contribution is a measurement-context audit, not a new claim about how cells signal.

### Unified estimand

More generally, hold the same observed edges E fixed. Let H be the observed contact graph and G a reference graph containing H; for any vertex v incident to E,

```
degree_G(v) = degree_H(v) + count({e ∈ E(G) \\ E(H) : v ∈ e})
```

An induced spatial crop loses only contacts reaching outside its vertex set, so complete one-hop information is sufficient. A general incomplete adjacency observation may instead lose edges with both endpoints already observed. Known missing incident counts (or verified equivalent counts) guarantee exact recovery of endpoint degrees and consequently of r wherever defined. An accidentally matching r alone does not certify degree recovery. If endpoint variance vanishes, Pearson r remains undefined. A guard ring changes the edge set and an exterior-label halo is not sufficient for arbitrary missing internal contacts. The identity does not impute unknown contacts or establish their biological truth.

## Practical correction and limits

Retain the contact graph, freeze S and measure correlation on E(S) using original-context degree. A one-hop graph halo preserves the degrees exactly whenever every neighbour is known. Across all 400 synthetic crops and 36 external sensitivity settings the corrected result matches the corresponding reference to floating-point precision. A guard ring cannot restore unseen data: compute degree within the entire available crop for guard-retained endpoints, specify the new edge set, and report retained counts and sensitivity to the guard choices. The guard is exact on its narrower reference edge set when complete degrees are available, but not an exact estimator of the original ROI-wide correlation. In the mouse audit its mean absolute difference from the ROI reference was 0.0243 (maximum 0.0740).

The plant and fly graph selections were exploratory and already partially inspected in 010; we do not describe them as blinded validation. Mouse 013, embryo 023 and discs 024 and meristems 026 are external-source checks of the same-edge distinction, not specimen-level replication. The six disc IDs in 024 and 025 are reused, not independent datasets. Full archival adjacency is a reference, not verified complete microscopy. Different stages, tissues, archive procedures and inferred contacts prohibit comparisons of correlation magnitudes as biological effects. No animal-level significance or causal inference is reported.

## Prior work and review questions

Carter et al. already described the tendency of highly connected pavement cells to be adjacent to cells with fewer neighbours, in the context of Aboav–Weaire relations. The mean-neighbour-degree relationship in that work is not the same statistic as symmetrized Pearson edge correlation. Sánchez-Gutiérrez et al. and EpiGraph investigated organization beyond polygon counts. Generic network sampling effects on degree and correlation were documented before this note. We have not established priority or novelty of the tissue-specific same-edge comparison; the useful deliverable is a reproducible audit and explicit correction recipe, not a claim of a world-first.

1. Can further held-out, separately curated animal contact graphs with verified donor identities corroborate the estimator sensitivity? The independently identified five-disc archive remains untested due to download failure.
2. Does the effect persist under alternative independently validated contact reconstruction and physical-scale matched windows, including uncertain or fragmented labels?
3. How often are original-context and induced-context degrees conflated in existing analyses? This requires an audit of their methods and software, not an assumption that prior conclusions are wrong.

## Reproduce

Use Python 3.12 and the root pinned requirements. Downloaded input caches are hash-verified and excluded from version control.

```sh
pip install -r requirements.txt
python studies/008-pavement-cell-adjacency/analyze.py
python studies/009-animal-epithelial-adjacency/analyze.py
OPENBLAS_NUM_THREADS=1 python studies/010-degree-preserving-baseline/analyze.py --offline
OPENBLAS_NUM_THREADS=1 python studies/011-degree-context-audit/analyze.py --offline
OPENBLAS_NUM_THREADS=1 python studies/012-planar-crop-control/analyze.py
python studies/013-external-contact-audit/analyze.py
# Later source-specific studies: follow their README for cache/hash options.
python -m pip install -r studies/023-annotated-embryo-context/requirements.txt
python studies/023-annotated-embryo-context/analyze.py --cache /path/to/embryo/cache
python -m pip install -r studies/024-wing-disc-context/requirements.txt
python studies/024-wing-disc-context/analyze.py --cache /path/to/private/cache
python -m pip install -r studies/025-depth-context/requirements.txt
python studies/025-depth-context/analyze.py --cache /path/to/private/cache --offline
python studies/026-meristem-context/analyze.py --cache /path/to/meristem/cache
```

See each study's README for exact command options and dependency versions, source manifest, quality controls, and tests. No original microscopy images are redistributed. All evidence is computational; no medical, therapeutic or other intervention claim is made.

## References

- Carter R et al. (2017). *Pavement cells and the topology puzzle*. Development. [doi:10.1242/dev.157073](https://doi.org/10.1242/dev.157073).
- Sánchez-Gutiérrez D et al. (2016). *Fundamental physical cellular constraints drive self-organization of tissues*. EMBO Journal. [doi:10.15252/embj.201592374](https://doi.org/10.15252/embj.201592374).
- Vicente-Munuera P et al. (2020). *EpiGraph: an open-source platform to quantify epithelial organization*. Bioinformatics. [doi:10.1093/bioinformatics/btz683](https://doi.org/10.1093/bioinformatics/btz683).
- Yamamoto T, Cockburn K, Greco V, Kawaguchi K (2022). *Probing the rules of cell coordination in live tissues by interpretable machine learning based on graph neural networks*. PLOS Computational Biology. [doi:10.1371/journal.pcbi.1010477](https://doi.org/10.1371/journal.pcbi.1010477).
- *What you see is not what you get: how sampling affects macroscopic features of biological networks*. [PMC3262296](https://pmc.ncbi.nlm.nih.gov/articles/PMC3262296/).
- *Sampling networks by nodal attributes*. Physical Review E. [doi:10.1103/PhysRevE.99.052304](https://doi.org/10.1103/PhysRevE.99.052304).

- Brauns F et al. (2024). *The geometric basis of epithelial convergent extension*. eLife. [doi:10.7554/eLife.95521](https://doi.org/10.7554/eLife.95521).
- Paci G et al. (2026). *3D epithelial cell topology tunes signaling range to promote precise patterning*. PNAS. [doi:10.1073/pnas.2522727123](https://doi.org/10.1073/pnas.2522727123).

- Matz TW et al. (2022). *Topological properties accurately predict cell division events and organization of shoot apical meristem in Arabidopsis thaliana*. Development. [doi:10.1242/dev.201024](https://doi.org/10.1242/dev.201024).
