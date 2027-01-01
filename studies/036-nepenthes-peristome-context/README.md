# 036 — Nepenthes peristome measurement context

**Question:** Does a literal reading of the public measurements reproduce the published developmental changes in epidermal thickness, length and width?

![Original plots from archived cell-dimension data](figures/peristome-context.svg)

## Source and inference boundary

Lessware, Mantell and Bauer (2025), [Annals of Botany 135:643–654, doi:10.1093/aob/mcae147](https://doi.org/10.1093/aob/mcae147), describe a sequence of epidermal shape changes in the lower-pitcher peristome of *Nepenthes × hookeriana*. The authors document contrasting orientations and expansion of the cells, and use microscopy in different developmental stages rather than tracking one cell through time. The present audit checks the consistency of the deposited quantitative worksheet with their reported aggregate statistics. The observations are theirs; the data consistency audit is new to DNALab, not a new morphological mechanism.

From the publisher's [article and supplementary data](https://academic.oup.com/aob/article/135/4/643/7750337), download the supplementary raw material workbook named `mcae147_suppl_supplementary_raw_material.xlsx`. The public publisher CDN copy was retrieved 2027-01-01 (68,387 bytes, SHA-256 `f2b004aa747e89113e3d7c6d8a621acb1f7dbb86648b5661737d1638fc5a1f88`). The PMC link returned HTML rather than the file; Europe PMC did not supply the workbook. The analysis uses only sheet **Raw data Fig 4**. The archived measurements are not redistributed here. The download link in the publisher article can be refreshed if the transient CDN URL changes.

## Analysis

First compare the literal labels for each dimension, treating the workbook's `NA` as missing. Reproduce the published Table 2 residual degrees of freedom, F values and adjacent Tukey comparisons using one-way ANOVA and Tukey–Kramer on the entered rows. These statistics are reproduced as a numerical consistency check, not as new significance tests: the workbook does not identify the independent plants, pitcher specimens or images underlying individual measurements. No cell-level p-value is interpreted as independent biological evidence.

A discrepancy prompted a **post-hoc** sensitivity analysis: retain all values, relabel one block only in the sensitivity variant, or omit one block only in another. Specifically, Excel rows 70–90 (21 thickness values) are labelled radial alignment; compare reassigning them to proto-peristome. Rows 279–290 contain 12 smaller thickness values labelled sharks' teeth; compare excluding them. The combined scenario makes both changes. No source file is changed, and none of the variants is declared the correct annotation. The source may have used different labels, measurement types or QC decisions not explained in the worksheet.

Second, describe length/width direction on rows with both measures. These are recorded pairs, not verified specimen or cell identifiers; the product of the recorded dimensions is a rectangular size proxy, not measured cell area. No thickness is paired to a length or width. No inferential test or lineage reconstruction is performed.

## Reproduce

```sh
python -m pip install -r studies/036-nepenthes-peristome-context/requirements.txt
python studies/036-nepenthes-peristome-context/analyze.py /path/to/mcae147_suppl_supplementary_raw_material.xlsx
python studies/036-nepenthes-peristome-context/plot.py
(cd studies/036-nepenthes-peristome-context && DNALAB_036_SOURCE=/absolute/path/to/mcae147_suppl_supplementary_raw_material.xlsx python -m unittest -v)
```

See [results](RESULTS.md) and the [aggregate output](results.json). No live organism experiment, treatment, cultivation instruction or intervention is proposed.
