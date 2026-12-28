# 006 · Cross-species evidence map

**Question:** Which aspects of DNA damage response regulation agree across our plant and mammal datasets, and which differ?

![Cross-species marker evidence](figures/evidence-matrix.svg)

This is a qualitative synthesis of five prior computational analyses, not a comparative experiment or a genome-wide pathway-enrichment analysis. The cell colors report directions of **within-dataset** contrasts; a positive cell means the WT response exceeds its mutant/null counterpart. A negative cell means the opposite. Colors do not show effect size, significance, protein activity or biological superiority. Human cells represent one contrast per cell line and are descriptive only. Mouse and plant stars mean an adjusted q-value below 0.05 in their own primary model (study 005), not a cross-species test. Blank cells are not assessed here.

## Map genes before comparing genes

The archived [orthology snapshot](orthology-snapshot.json) records six human-to-mouse correspondences from the official NCBI Datasets gene ortholog API, with Entrez IDs, organism IDs, source URL and SHA-256 of the response. The snapshot retains **only mapping identifiers**, not source database sequences. API responses are mutable; the frozen snapshot records exactly what was checked. This is a curated source of identity mapping, not an evolutionary analysis.

For plants the cross-kingdom correspondences are narrower:

- Arabidopsis BRCA1 (AT4G21070) is characterized as the plant ortholog of human BRCA1 by [Lafarge and Montané (2003)](https://pubmed.ncbi.nlm.nih.gov/12582233/) and [NCBI Gene 827854](https://www.ncbi.nlm.nih.gov/gene/827854).
- Arabidopsis RAD51 (AT5G20850) is a conserved recombination-associated protein; [experimental evidence](https://pubmed.ncbi.nlm.nih.gov/27497297/) and the [primary Arabidopsis response study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6310815/) support pathway correspondence. The present study does not establish one-to-one phylogenetic orthology across kingdoms.
- Plant SOG1 and mammalian p53 have **analogous regulatory roles, not equivalent orthologous genes**. A [review](https://pmc.ncbi.nlm.nih.gov/articles/PMC4091597/) explains distinct regulator evolution; the [primary Arabidopsis study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6310815/) provides the data analyzed here.
- The plant CYCB1;1 and SMR5 marker data are retained in their respective studies but not substituted for human/mouse PLK1, AURKB, CDKN1A or MDM2. Similarity of general biological roles does not establish gene identity.

## Evidence interpretation

Read [RESULTS.md](RESULTS.md) alongside the [model analysis](../005-replicated-count-model/) and the original dataset limitations.

Do not pool the numerical effects: the public datasets differ in species, tissue or established cancer cell line, sampling time, experimental design, exposure, normalization, and measurement platform. The human panel is dual-channel microarray with no independent within-condition replication; the mouse and plant models are RNA-seq counts. Even matched direction does not imply the same upstream mechanism or effect magnitude. Opposite directions do not demonstrate a species-level difference because these confounders remain.

## Reproduce

After running studies 002 and 005 with their pinned dependencies:

```sh
python studies/006-cross-species-evidence/analyze.py
(cd studies/006-cross-species-evidence && python -m unittest -v)
```

The [source table](results/evidence.csv) has one row per marker and dataset/line. This study is a synthesis of public data, not a claim about how to change human biology. There is no clinical, therapeutic, wet-lab or genetic intervention component.

### Educational simulation: why time-matched controls matter

![Control drift simulation](figures/control-drift-simulation.svg)

This deterministic toy example uses arbitrary log-abundance traces. The response is the vertical difference between treated and time-matched control; baseline-only subtraction inadvertently includes control drift. This illustrates an arithmetic confound, not a fit, forecast, molecular mechanism, or evidence that drift caused the observed discrepancy between plant datasets 001 and 003. Regenerate with `python studies/006-cross-species-evidence/simulate.py`.
