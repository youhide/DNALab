# Results — changing organ reference changes the apparent expression contrast

![Aggregate anatomical expression scores](figures/site-context-map.svg)

Four marker panels establish a simple numerical observation: the expected local-organ marker signals are larger in the corresponding normal reference tissue than in the other organ groups. All six acinar genes, six hepatocyte genes and four duct genes are available; four of five pulmonary candidates are measured.

| Site and panel | Raw metastatic − primary difference | Local normal − normal pancreas | Difference of descriptive contrasts |
|:--|--:|--:|--:|
| Liver, pancreatic acinar-associated | −0.940 | −1.715 | +0.775 |
| Liver, hepatocyte-associated | +1.148 | +1.961 | −0.813 |
| Lung, pancreatic acinar-associated | −1.017 | −1.721 | +0.704 |
| Lung, pulmonary epithelial-associated | +2.920 | +3.049 | −0.130 |
| Liver, duct-associated | −0.066 | −0.994 | +0.928 |
| Lung, duct-associated | −0.040 | −0.072 | +0.032 |

These are differences of dataset-standardized mean marker scores, not fold changes or biological quantities. The positive hepatocyte-marker difference in the raw liver-metastasis versus primary comparison becomes negative after subtracting the difference between normal liver and normal pancreas. The same occurs for the lung-associated marker contrast, but the latter is also **unstable**: fixed-score leave-one-specimen-out range [−0.302,+0.087]. The acinar and liver hepatocyte reversals persist across every single-specimen omission and the alternative equal-group scaling. The duct-associated lung context difference is also small and unstable [−0.045,+0.139].

![Reference choice audit](figures/reference-choice.svg)

This illustrates why bulk expression comparisons across anatomical sites cannot be read as tumor-cell identity or a change in metastatic behavior without additional evidence. The context contrast is not a causal adjustment. It includes variation in tumor fraction, normal tissue fraction, stroma, specimen acquisition and different patients. The same-source normal references add useful context even when they cannot be treated as matched healthy controls.

The original study already explicitly addressed tumor/stroma/normal tissue mixture. This audit is consistent with that established methodological concern; we do not claim discovery of a new mechanism. No p-values are reported because person-level independence/pairing is not verified. Next meaningful validation: independent paired primary and metastatic specimens with explicitly labeled local organ reference and measured mixture/purity. GSE151580's GEO description states data availability restrictions; the current work did not attempt to circumvent them. No source with the necessary independently verified paired plus local-reference data has been analysed here. A causal role, a person's future risk or a treatment recommendation is outside these results.
