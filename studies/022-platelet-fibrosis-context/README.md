# 022 — Platelet recovery and fibrosis-measurement dependence

**Evidence review, 2026-12-28.** Can cirrhosis be associated with reduced circulating platelets, and does improvement in the platelet count after treatment prove that fibrosis has regressed?

![Published platelet outcomes and mathematical context](figures/platelet-context.svg)

## Clinical physiology, at a high level

Yes. [AASLD clinical review](https://aasldpubs.onlinelibrary.wiley.com/doi/full/10.1002/cld.860) and a [peer-reviewed hematology overview](https://pmc.ncbi.nlm.nih.gov/articles/PMC9540811/) describe several contributors to low platelet counts in chronic liver disease:

- Portal hypertension can enlarge the spleen and increase sequestration of circulating platelets.
- Reduced hepatic production of thrombopoietin, a regulator of platelet production, can contribute to reduced platelet production.
- Changes in marrow function and platelet turnover can contribute, and other coexisting conditions or medications may affect the count.

These factors may coexist; platelet count alone does not identify which predominates. Not every person with cirrhosis has a low platelet count, and low platelets have causes unrelated to cirrhosis. [AASLD practice guidance](https://doi.org/10.1002/hep.31646) describes a complex disturbance of clotting and anticoagulation in liver disease; a platelet count by itself is not a complete assessment of an individual's bleeding or clotting risk.

## Published longitudinal observations

1. [Tajiri et al. 2023](https://doi.org/10.1186/s12876-023-02829-w): retrospective multicentre study of 115 treated HCV-cirrhosis patients, with 110 achieving SVR. At five years 64 remained in the platelet-count analysis. Published group means: platelet counts 102, 120 and 138 thousand/µL before treatment, at year one and at year five. An overlapping department-only subset of 63 had short-term platelet means of 102 and 113 thousand/µL at baseline and week four. The study also reports mean FIB-4 index 6.67 to 4.85 at year one and mean splenic index 37.4 to 33.1 at year two. These are different endpoints and timepoints; changing observation samples and retrospective selection limit interpretation.
2. [Independent study, PMID 32250721](https://pubmed.ncbi.nlm.nih.gov/32250721/): 915 selected patients with chronic HCV, advanced fibrosis/cirrhosis and low platelets. Published medians (IQR) rose from 107 (84–127) to 120 (87–153) thousand/µL at end of treatment, with no additional aggregate change reported by SVR24. This is not the same cohort, follow-up duration or summary statistic as study 1.
3. [Historical international cohort, PMID 26647353](https://pubmed.ncbi.nlm.nih.gov/26647353/): 464 people with advanced fibrosis who received antiviral treatment in an older treatment era. Reported median platelet change +35 thousand/µL among the 187 who achieved SVR and −17 thousand/µL among others. In a 209-participant spleen-size subgroup, spleen size changed by −1.0 cm and +0.6 cm, respectively; correlation of platelet change with spleen-size change was −0.41. Observational selection and confounding preclude assigning causal effects or treatment comparisons.

The measurements are transcribed as published group aggregates in [evidence.json](evidence.json). No individual clinical records are obtained or redistributed. The studies support possible improvement of platelet counts and other measures after HCV clearance, but they are not predictions of individual change and do not establish tissue regeneration.

## Measurement-dependence problem

The original [FIB-4 index](https://doi.org/10.1002/hep.21178) includes platelet count in its denominator, along with liver enzyme and age components. A platelet change and change of this composite index are therefore not independent indicators. If all other components of an inverse-denominator score were held fixed and the denominator rose by 25%, the score would mathematically fall to 80% of its original value. This **dimensionless algebraic illustration is not a clinical calculator**, diagnosis, patient estimate, or claim about measured fibrosis.

Observed reductions in the platelet-containing index cannot be automatically interpreted as structural regression, because inflammation, platelets and other components can change together. A stronger longitudinal design would include independent, validated structural assessment, portal-hypertension measures where available, sample pairing, timing and relevant confounders.

See [results](RESULTS.md). The relation to study 019 is direct: platelet recovery, stiffness, composite indices and actual histology are distinct outcomes. No treatment recommendation, self-treatment, dosing or action on individual lab values is provided.

```sh
python studies/022-platelet-fibrosis-context/analyze.py
(cd studies/022-platelet-fibrosis-context && python -m unittest -v)
```
