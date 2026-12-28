# Results — consistent directional respiration signal, but no corrected primary association

![Aggregate age associations in three muscle contexts](figures/age-associations.svg)

| Curated expression set | GSE164471 healthy muscle, 53 (per decade) | GSE38718 biceps, 22 (older vs younger) | GSE5086 surgical muscle, 62 (per decade) |
|:--|--:|--:|--:|
| ECM organization | +0.047 | +0.118 | −0.016 |
| Innate immune system | +0.035 | −0.088 | −0.015 |
| Respiratory electron transport | −0.046 | −0.596 | −0.040 |

The scores use 306 common ECM genes, 1,000 innate immune genes and 135 respiratory electron transport genes from Reactome. All three datasets show a negative mean respiratory expression association with chronological age or the age group, while ECM and innate immune directions differ. **None of the nine primary sex-adjusted associations meets BH q < 0.05.** The biceps respiratory comparison has a pointwise 95% interval [−1.074, −0.118] but q=0.156 after the full primary family correction. Reporting only its nominal p-value would overstate the evidence.

## Model and scaling sensitivity

The unadjusted analyses agree with all nine primary coefficient directions and do not produce corrected significance. In the healthy RNA-seq cohort, alternative median-ratio normalization yields ECM +0.012 (q=0.749), innate immune −0.0078 (q=0.749), respiratory electron transport −0.0991 (q=0.0606 in the separate three-test sensitivity family). The last has a pointwise interval [−0.182, −0.016], but it does not meet the corrected threshold. The innate-immune direction flips under normalization. These results should not be interpreted as absence of age-associated biological change, nor as a robust estimate of a causal age effect.

Prior muscle aging studies, including GSE5086 and [Tumasian et al.](https://doi.org/10.1038/s41467-021-22168-2), reported gene- and pathway-level age associations using different statistical methods and features. Our predefined three-set score question is narrower and not a reproduction of their full analyses. Decreased respiratory expression is a directionally consistent observation in these chosen results, not a newly discovered mechanism, a measure of mitochondrial activity, a prediction of remaining lifespan, or an intervention target.

More informative validation would require a sufficiently large independently collected longitudinal or repeated-measure cohort with matched muscle anatomy and composition data, standardized collection, measurements of metabolic function, and prespecified age-shape models. Chronological age at sampling is not a direct measure of healthspan, and older participants who are able to enroll may differ systematically from the rest of the population. No clinical advice or inference on how to extend life is supported by these data.
