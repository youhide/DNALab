# Results — time-specific transcript detection in Venus flytrap

## Primary: published adjusted p-values, common target universe

The source reports 174 discoveries at one hour and 151 at 24 hours. Both counts reproduce from the full archived tables. Across the 15,146 and 14,861 respective tested targets, 14,703 exact IDs appear in both; 443 are tested only at one hour and 158 only at 24 hours.

| At original q ≤ 0.05 | Target count |
|:--|--:|
| Detected at one hour only, among common targets | 162 |
| Detected at both times | 12 |
| Detected at 24 hours only, among common targets | 130 |
| Detected at 24 hours, not tested at one hour | 9 |
| Detected at one hour, not tested at 24 hours | 0 |

The Jaccard overlap among tested-in-both discoveries is 12/304 = 3.95%. This is a comparison of detection sets, not a count of genes proven to switch biological roles; differing power, variance and transcript detectability can change lists.

## Threshold and ranking sensitivity

| Original q threshold | 1h detected (common) | 24h detected (common) | Shared | Jaccard |
|--:|--:|--:|--:|--:|
| .01 | 0 | 30 | 0 | 0.00% |
| .025 | 43 | 53 | 2 | 2.13% |
| .05 | 174 | 142 | 12 | 3.95% |
| .10 | 811 | 248 | 41 | 4.03% |
| .20 | 2,960 | 410 | 137 | 4.24% |

Weak overlap persists even when comparing equal-sized top p-value lists: 7/100, 24/250, 60/500 and 141/1,000 shared. No ties occur at the specified rank cutoffs. Spearman correlation of the two archived p-value ranks on the full 14,703 common IDs is +0.07789. The thresholds beyond .05 are sensitivity analyses, not changes in the original study's discovery definition.

## Numerical checks and interpretation

Both tables contain unique target IDs, finite p and q values in [0,1], and finite test statistics. The original BH corrections reproduce to absolute error below 2.1×10⁻¹⁴ without changing their tested universes. There are 1,149 negative raw likelihood-ratio statistics at one hour and 2,087 at 24 hours; all correspond to p=1 and are never called significant. They are not signed fold changes.

Rentsch et al. already establish temporally dynamic transcriptional responses in Venus flytrap, including changing functional annotations. Our narrower result quantifies the instability of the detected lists under two time contexts and separates absent tests from nondetections. There is no evidence here of directions reversing, individual gene effects, treatment-time interaction or a new molecular mechanism. A later sample-level analysis would need independent biological units, explicit timing contrasts, matched controls and a suitable interaction model; a list comparison cannot substitute for that analysis.
