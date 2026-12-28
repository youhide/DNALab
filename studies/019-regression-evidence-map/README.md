# 019 — Disease regression, recovery and response: an evidence map

**Review scope (2026-12-28):** What are established clinical recovery endpoints, what is observed but incomplete, and what remains an unvalidated research proxy?

This is a narrative evidence map, not a systematic review, new clinical study, treatment plan, recommendation for a patient, or proposal to test substances. Its purpose is to constrain subsequent DNALab computational work to meaningful outcomes.

![Published endpoint examples](figures/clinical-endpoints.svg)

## Evidence categories and endpoint map

The categories below label the design or source, **not a new formal GRADE assessment**. "Established" means supported here by current authoritative guidance; "randomized clinical evidence" identifies an actual controlled clinical study for its specific endpoint; "observational" describes paired samples without an untreated counterfactual; "research proxy" is a measurement that needs independent clinical validation.

| Domain | What can be measured | Evidence and what it establishes | What it does **not** establish |
|:--|:--|:--|:--|
| Hepatitis C | Sustained virologic response (SVR) after therapy | Established. [WHO](https://www.who.int/en/news-room/fact-sheets/detail/hepatitis-c) reports >95% cure with direct-acting antivirals; [AASLD/IDSA](https://www.hcvguidelines.org/guidance/monitoring-patients-who-are-starting-hcv-treatment-are-on-treatment-or-have-completed-therapy/) defines SVR as no detectable serum HCV RNA at least 12 weeks after treatment. | This is not the same as normalized liver histology or eliminated long-term liver risk; not a personal success probability. |
| HCV-related fibrosis/cirrhosis | Fibrosis stage, quantitative collagen area, liver stiffness; liver function and downstream clinical outcomes | Guideline synthesis and paired observational biopsy studies support the possibility of fibrosis regression after SVR, but not in everyone. | A lower stiffness measurement does not prove architectural reversal. Prior cirrhosis can leave ongoing risk: the guidance retains HCC surveillance after SVR for cirrhosis. Other causes of injury remain relevant. |
| Localized pancreatic cancer | Complete resection, recurrence, survival, function | [NCI PDQ](https://www.cancer.gov/types/pancreatic/hp/pancreatic-treatment-pdq) describes stage-specific clinical care; selected localized cancers can be treated with curative intent, and surgery within multimodality care is a central approach. | Curative intent is not proof of cure for an individual. Recurrence remains possible. |
| Metastatic PDAC | Objective response, duration of response, progression-free survival, overall survival, adverse effects and quality of life | Randomized clinical evidence can quantify benefit for specific trial populations; the 770-person NAPOLI 3 trial is an example, not a ranking or recommendation. | Response is not synonymous with durable remission, cure, or a person's remaining lifespan. |
| Aging and recovery of function | Mobility, cognition, resilience, functional capacity, healthspan and lifespan; molecular measures as research proxies | [NIA strategic directions](https://www.nia.nih.gov/sites/default/files/2026-12/NIA_Strategic_Directions_2026-2030_final_508.pdf) and [NIA workshop report](https://www.nia.nih.gov/sites/default/files/2026-10/ATARP-Executive-Summary-10162026.pdf) emphasize longitudinal validation and functional outcomes. | A changed expression score or molecular age biomarker is not proof that human aging is reversed, healthspan increased or lifespan extended. |

The [NCI definitions](https://www.cancer.gov/about-cancer/diagnosis-staging/prognosis) distinguish partial response (tumor burden declines), complete response (no detectable signs of disease), remission and cure (disease does not return). Even a complete response cannot guarantee cure. [NCI ORR](https://www.cancer.gov/publications/dictionaries/cancer-terms/def/orr) counts partial and complete responders over a defined time period, not years of survival.

## Published clinical examples: measure the actual endpoint

### Liver fibrosis after HCV SVR

[Pan et al. 2018](https://pubmed.ncbi.nlm.nih.gov/30411079/) followed 84 people with baseline advanced fibrosis/cirrhosis who achieved SVR. A selected subset of 15 had paired biopsies; 13 had post-treatment liver stiffness below 9.5 kPa, but only four had histologic stage F1–F2. In a morphometry subset of 11, 10 showed declining collagen content (reported mean reduction 46% among those decreasing). This is evidence for possible structural change and, simultaneously, disagreement between measurement methods. No pooled rate or inference for all 84 is computed from these overlapping selected subgroups.

[Celli et al. 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC10960369/) identified 14 paired liver biopsy cases. Inflammation grade fell in 10, while fibrosis stage decreased in two, stayed unchanged in nine, and increased in three. These observational series differ in timing, selection and methods; they are not estimates of the same recovery probability. They support the need to study separate molecular, inflammatory and architectural trajectories.

### Metastatic pancreatic cancer

[Wainberg et al., NAPOLI 3, 2023](https://pubmed.ncbi.nlm.nih.gov/37708904/) randomized 770 previously untreated metastatic PDAC participants (383 and 387 per arm). Median overall survival was 11.1 months (95% CI 10.0–12.1) vs 9.2 months (8.3–10.6); hazard ratio 0.83 (0.70–0.99). NCI PDQ reports objective response 42% vs 36% (p=0.11), while the primary trial reports grade 3 or higher treatment-emergent adverse event rates of 87% and 86% in the respective safety-evaluable groups. This illustrates that different response and survival endpoints can differ in statistical interpretation and that benefit must be assessed alongside harm. These are trial aggregates and not individual prognosis or an instruction to choose a regimen.

## Research direction

The DNALab next question is whether host tissue expression changes before and after an existing clinical treatment parallel separate, measured clinical outcomes. A suitable design uses paired specimens, fixed longitudinal timepoints, verified fibrosis/tumor/function outcomes where available, known sampling and composition, and a comparator for causal claims. A molecular signature alone does not establish recovery, and a before/after comparison without a suitable control does not establish a treatment effect.

The data file [evidence.json](evidence.json) transcribes only published aggregate values with direct source links. The figure is an original visualization, not a patient record. It deliberately keeps percentages and survival months separate. No experimental compounds, doses, treatment protocols or individualized advice are supplied.

```sh
python studies/019-regression-evidence-map/analyze.py
(cd studies/019-regression-evidence-map && python -m unittest -v)
```
