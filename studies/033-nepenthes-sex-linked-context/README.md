# 033 — Nepenthes sex-linked evidence at different sequence resolutions

**Question.** Does the overlap of published male-specific candidate records change when the reference representation changes? This is a descriptive cross-taxon reanalysis of selected records, not a new assay or causal gene discovery.

![Overlap across reference representations](figures/overlap.svg)

## Source and units

Scharmann et al. (2019), *Evolution Letters*, [doi:10.1002/evl3.142](https://doi.org/10.1002/evl3.142), supplementary Table S10 (workbook EVL3-3-586-s004.xlsx in [PMC6906984 supplementary archive](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6906984/supplementaryFiles)). Publisher filename: evl3142-sup-0004-TableS3.xlsx. SHA-256: `9987f67fc1c136d33a2e14f4b30ff738b66e6ff5f1d08e85d42f50c6269c970a`. The archived workbook member was extracted and its ZIP CRC verified. Original workbook is not redistributed here.

The source genotyped 131 known-sex plants in three taxonomic groups (50 *N. pervillei*, 20 *N. gracilis*, 61 *N. rafflesiana* sensu lato). The supplementary tables contain selected sequence records, not plants or independent measurements. The two tables use different reference representations and candidate-selection criteria. An empty entry means no designation in this table, not proof of genomic absence.

## Measured results

| Source representation | Selected rows | Male-specific in at least one taxon | Shared by exactly two | Shared by all three |
|---|---:|---:|---:|---:|
| Short ddRAD tags | 183 | 135 | 6 | 0 |
| Direct transcript mapping | 7 | 7 | 6 | 0 |

The 48 remaining short tags are labeled sex-associated rather than male-specific. Among 135 male-specific short tags, 129 are designated in only one taxon; all six shared tags concern *gracilis* and *rafflesiana* s.l. No male-specific short tag is shared with *pervillei* in this selected table.

The direct transcript table instead includes two *pervillei*–*rafflesiana* s.l. records annotated as DYT1-related. Those two records share one assembly identifier prefix. Four *gracilis*–*rafflesiana* s.l. records likewise share one prefix; the seven transcripts reduce to three prefixes, of which two are shared across taxa. Prefix grouping is a sensitivity check, not validated gene/ortholog assignment. Separately, 41 short-tag rows match 38 distinct transcript identifiers.

The published study already recognized the broad resolution dependence and reported perfect agreement with known phenotypic sex for 56 specimens across 22 taxa using its DYT1-associated marker. Our table audit confirms the underlying record counts and separates repeated assembly records from candidate groups. Neither the observed 56/56 agreement nor the selected-set overlap implies universal assay accuracy or that DYT1 alone causes sex determination.

## Context

A subsequent [2025 female *N. mirabilis* genome](https://doi.org/10.1371/journal.pone.0322885) and [2026 male/female chromosome-level study](https://doi.org/10.1093/hr/uhag478) support genomic sex determination and reveal additional structural differences between Nepenthes species. The latter reports three homologous genes shared between the male-specific regions of *mirabilis* and *gracilis*. These are published observations, not independently reproduced genome assemblies in DNALab.

**Interpretation:** absence of overlap among short candidates is not sufficient evidence for independently evolved sex systems. The source study already reported this limitation. The percentage of shared records is not a comparable sensitivity estimate, the candidate universe is not genome-wide, and transcript prefixes may not correspond to biological genes. There is no manipulation, cultivation protocol, or marker-development experiment in this study.

## Reproduce

Download the source archive and extract the identified workbook locally. Python requires pandas and openpyxl. Run:

```sh
python analyze.py /path/to/EVL3-3-586-s004.xlsx
DNALAB_NEPENTHES_TABLE=/path/to/EVL3-3-586-s004.xlsx python -m unittest -v
```

Five tests passed on the pinned workbook. Repeated analysis produced byte-identical JSON and SVG. See [results.json](results.json) for exact counts.
