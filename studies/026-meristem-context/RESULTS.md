# Results — eight independently identified Arabidopsis meristems

## Fixed primary comparison

| Plant | Archived cells | Archived contacts | Retained contacts | Archived degree r | Crop degree r | Δr |
|:--|--:|--:|--:|--:|--:|--:|
| P1 | 339 | 958 | 510 | −0.0440 | +0.1439 | +0.1880 |
| P2 | 244 | 681 | 364 | −0.0465 | +0.0778 | +0.1242 |
| P5 | 288 | 805 | 423 | −0.1126 | +0.0646 | +0.1772 |
| P6 | 237 | 657 | 335 | −0.0128 | +0.1330 | +0.1459 |
| P8 | 238 | 660 | 361 | −0.0858 | +0.0526 | +0.1384 |
| P9 | 355 | 1,000 | 551 | −0.0470 | +0.0944 | +0.1414 |
| P10 | 235 | 650 | 343 | +0.0763 | +0.1790 | +0.1026 |
| P11 | 287 | 800 | 436 | −0.0123 | +0.1010 | +0.1134 |

All eight primary comparisons on 3,323 retained contacts shift upward (median +0.1399); seven reverse sign, but only two reversals have both |r| ≥ 0.05 (exploratory threshold, not a significance test). The remaining plant is a clear non-reversal despite a positive shift. The paper identifies these eight wild-type plants as separate specimens, unlike the unknown donor IDs in study 024. This is an external specimen-level measurement-context replication, not independent evidence of a biological mechanism.

## Repeated sensitivity conditions and negative findings

| Plant | Upward shifts | Downward shifts | Strict sign flips |
|:--|--:|--:|--:|
| P1 | 29 | 1 | 25 |
| P2 | 25 | 5 | 9 |
| P5 | 26 | 4 | 14 |
| P6 | 23 | 7 | 13 |
| P8 | 24 | 6 | 12 |
| P9 | 29 | 1 | 21 |
| P10 | 23 | 7 | 13 |
| P11 | 28 | 2 | 18 |
| Total | 207 | 33 | 125 |

Across 240 repeated settings, 111 flip from negative to positive and 14 in the opposite direction. Of these, 30 meet |r| ≥ 0.05 on both measurements (23 and 7 respectively). **Every plant has at least one downward shift.** The largest decrease occurs in P6 at T4, central quarter x, on 53 contacts: +0.2532 → −0.1620 (Δ −0.4152). It is a counterexample, not a claim about late plant development; frame and crop dimensions are repeated and the retained edge count is small.

## Measurement checks

All 80 archived input files pass their pinned SHA-256 checksums. The eight zero-weight directed contact rows in two frames (P9 T4 and P10 T3) have reciprocal zero support; they are excluded as four zero-weight undirected pairs under the positive-support rule. No missing endpoint, duplicate, self-contact or asymmetric positive-support row is accepted. Two equivalent geometry header spellings are supported. All 240 endpoint-degree halos restore the archive exactly, independently checked against symmetric oriented-edge Pearson calculation. Of 240 guard comparisons, 235 are defined and exactly equal on the narrower edge set, with five undefined. Repeated analysis reproduces both CSV and SVG byte for byte. Six unit tests pass.

## Interpretation

Matz et al. (2022) explicitly use full-tissue topology to compute central-cell features, already demonstrating the importance of context in their published analysis. This audit does not question their results or claim a novel biological mechanism. The independent meristem specimens strengthen the case for documenting the same-edge estimand, including counterexamples where the direction differs. The boundaries of each deposited segmentation remain unknown relative to the whole living tissue; the halo only recovers the deposited context. No disease, signaling, therapeutic, or population inference is supported.

The study is an extension of 011–013 and 023–025 with an individually identified WT plant cohort. The five-specimen fly archive remains pending; nothing in this result establishes independent biological replication of a disease or intervention effect.
