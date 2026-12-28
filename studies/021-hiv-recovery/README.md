# 021 — HIV: viral suppression, immune recovery and the limits of cure

**Evidence review, 2026-12-28.** Why can established clinical care control HIV very effectively while no broadly applicable cure is currently available? This study distinguishes an infection endpoint, human immune recovery, and exceptional remission cases. It is not a treatment protocol, patient-specific advice or an investigation of viral mechanisms.

![Published treatment-access and immune-recovery aggregates](figures/immune-recovery.svg)

## What is established

[NIH HIVinfo](https://hivinfo.nih.gov/understanding-hiv/fact-sheets/what-latent-hiv-reservoir) explains that HIV can persist in long-lived immune cells as a latent reservoir despite effective antiretroviral therapy (ART). An undetectable clinical blood test does not demonstrate absence of all persistent virus. ART provides effective ongoing control and allows many people to regain immune function and live long, healthy lives, but it is not a broadly applicable cure. See [NIH treatment basics](https://hivinfo.nih.gov/understanding-hiv/fact-sheets/hiv-treatment-basics) and [WHO HIV/AIDS fact sheet](https://www.who.int/en/news-room/fact-sheets/detail/hiv-aids/).

[NIH clinical guidance on immune recovery](https://clinicalinfo.hiv.gov/en/guidelines/hiv-clinical-guidelines-adult-and-adolescent-arv/suboptimal-cd4-cell-recovery) distinguishes sustained suppression from recovery of circulating CD4 T cells. Most people improve, but some do not recover immune function fully, even with successful control. A single immune-cell measure is not equivalent to overall health or absence of infection.

Rare long-term HIV remission cases have been publicly described in primary clinical research, including [Gupta et al. 2020](https://pubmed.ncbi.nlm.nih.gov/32169158/) and a [2024 Nature Medicine case report](https://www.nature.com/articles/s41591-024-03365-0). These are exceptional outcomes in people receiving stem-cell transplants in the context of serious blood cancers. They establish that durable remission has been observed, not that the procedure is safe, established or suitable for general HIV treatment. Transplantation can entail serious risks ([NCI background](https://www.cancer.gov/about-cancer/treatment/types/stem-cell-transplant)). No procedure, pharmacological strategy, experimental parameters or cure instructions are evaluated here. These exceptional observations do not justify altering prescribed treatment.

**There is no credible evidence in these sources that a proven, safe, general HIV cure is being deliberately concealed.** Persistent viral reservoirs and the difficulty of demonstrating durable clinical benefit at acceptable risk are established obstacles. The rare cases are publicly published. WHO data also show ongoing real access barriers; concerns about affordability or availability should be evaluated independently of unsupported claims of cure suppression.

## Public aggregate evidence

Use published population and longitudinal immune-recovery aggregates, not individual clinical records, genomic data or virus-specific target analyses.

1. WHO's July 2026 fact sheet reports an estimated 41.0 million people living with HIV at the end of 2025. The global 2025 cascade is conditional: 88% know their status, 89% of those diagnosed receive ART, and 95% of those on ART have suppressed viral loads. The script derives a rounded common-denominator cascade: 88.0%, 78.3%, and 74.4% of all people living with HIV. The figures are estimates from rounded percentages, not an exact census. WHO separately reports about 32.1 million people receiving treatment in its [HIV fact file](https://www.who.int/news-room/facts-in-pictures/detail/hiv-aids).
2. [German longitudinal cohorts, 2026](https://doi.org/10.1007/s15010-026-02740-y): 8,927 previously untreated adults entering continuous ART follow-up. Published median CD4 trajectories, not individual paired changes; follow-up attrition is substantial (740 completed ten years). The authors report similar trends in the complete-case sensitivity, but this is not an independently reanalysed result.
3. [Wolday et al. 2020, Ethiopian cohort](https://doi.org/10.1371/journal.pone.0240880): 227 selected adults with sustained suppression, median observation 12 years. Use published baseline and end-of-observation CD4 and CD4/CD8 aggregate values. No comparison of person-level susceptibility, viral rebound, treatment interruption, genotype or risk prediction is attempted.

See [results and endpoint distinctions](RESULTS.md). The figure and derived cascade calculations use manually checked, attributed public aggregates in [evidence.json](evidence.json). Separate cohort plots deliberately avoid pooling, interpolation as measured data, or treating cohort medians as individual changes.

## Reproduce

```sh
python studies/021-hiv-recovery/analyze.py
(cd studies/021-hiv-recovery && python -m unittest -v)
```

No additional input downloads are required. This is an evidence synthesis, not a new clinical experiment or therapeutic proposal. Future computational studies should verify clinical outcome definitions, source-level pairing and independently sampled host observations before inference.
