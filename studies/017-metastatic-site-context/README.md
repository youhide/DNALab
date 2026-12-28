# 017 — Anatomical context in primary and metastatic PDAC tissue expression

**Question:** Can changing the reference organ alter the apparent bulk-tissue expression difference between primary and metastatic pancreatic ductal adenocarcinoma (PDAC) specimens?

![Measured anatomical marker summaries](figures/site-context-map.svg)

## Source and limitations

Moffitt et al. (2015), [GSE71729](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE71729), [Virtual microdissection of pancreatic ductal adenocarcinoma reveals tumor and stroma subtypes](https://doi.org/10.1038/ng.3398). This public source is particularly relevant because its original authors explicitly addressed separation of tumor, normal and stromal expression. The deposited normalized matrix has 357 arrays, gene-symbol rows collapsed by the original authors and processed on the same platform.

Use six explicitly named archival groups: 145 primary pancreas tumors, 46 normal pancreas, 25 liver metastases, 27 normal liver, 8 lung metastases and 19 normal lung samples (270 arrays). Source sample titles identify the organ and tissue group; 340 parsed tumor/normal titles have unique numeric prefixes, but these are **not verified patient identifiers**. No person pairing, independent donor count, collection interval, treatment or tumor purity is established by these titles. We therefore report descriptive specimen-group summaries, not p-values or biological inference. Other organ groups and cell lines are excluded because the fixed question is a three-organ comparison with local reference groups.

Only the processed public expression matrix is used, verified by [SHA-256](inputs.json). No clinical endpoints, patient identifiers, sample rows or original individual expression profiles are published. The archived normal tissues should not be treated as definitively healthy donors.

## Measurement design

1. Fix four small anatomical expression panels before contrasting groups: acinar-associated, hepatocyte-associated, pulmonary epithelial-associated and duct-associated. Candidates are illustrative identity markers, not validated measurements of cell fractions, tumor-intrinsic states or metastatic drivers. The first, second and fourth reuse previous study markers. The pulmonary panel focuses on established surfactant/club-cell-associated transcripts. Missing symbols are not imputed.
2. Standardize each available gene across the 270 selected group samples, then calculate the mean gene z-score. Repeat with equal total weighting of the six groups for the standardization, rather than allowing the largest specimen group to dominate scale.
3. Show descriptive group means, SD and median, then compare metastasis group vs primary pancreas tumor group. Also compute local normal vs normal pancreas, and the two separate tumor-minus-local-normal group differences.
4. The **context difference** is the difference of those two descriptive group contrasts: (metastasis − local normal) − (primary − normal pancreas). It is arithmetically equivalent to subtracting the difference between the two normal-site means from the raw metastatic-minus-primary comparison. It does not control confounders, recover a tumor-cell-specific effect, establish comparable normal tissue, or identify causal biology.
5. Report the fixed-score leave-one-specimen-out range across the four groups involved in each contrast. This evaluates sensitivity to individual archived samples, not uncertainty or donor-level replication.

The design explicitly focuses on measuring tissue identity and reference choices, not discovering mechanisms of dissemination, predicting future metastasis or proposing interventions.

![Reference choice and descriptive context difference](figures/reference-choice.svg)

## Reproduce

```sh
python studies/017-metastatic-site-context/analyze.py
(cd studies/017-metastatic-site-context && python -m unittest -v)
python studies/017-metastatic-site-context/analyze.py --offline
```

Use the pinned root Python requirements. See [results](RESULTS.md).
