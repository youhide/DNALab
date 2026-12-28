# Results — external source, fixed same-edge estimator

![External-source same-edge comparison](figures/external-audit.svg)

| Frame-zero region | ROI | Retained labels | Edges | Original degree r | Induced degree r | Halo r |
|:--|:--|--:|--:|--:|--:|--:|
| W-R1 | source interior | 240 | 635 | −0.217 | +0.111 | −0.217 |
| W-R2 | source interior | 230 | 611 | −0.222 | +0.071 | −0.222 |
| W-R1 | central half | 87 | 219 | −0.184 | +0.112 | −0.184 |
| W-R2 | central half | 88 | 223 | −0.238 | +0.087 | −0.238 |

Primary threshold: two inferred shared face pixels. The two primary source-interior results are the leading evidence; the central-half rows are a fixed spatial sensitivity.

Across all 36 settings (two regions × three frames × three thresholds × two ROI definitions), the difference between induced and original correlation was positive (+0.221 to +0.404) and every sign reversed. These are repeated calculations, **not 36 independent observations**. The halo estimator reproduced the corresponding original-degree correlation to floating-point precision in all settings. The guard estimator reproduced the reference *on the guard edge subset* to floating-point precision, but differed from the original ROI estimate by a mean absolute 0.0243 and maximum 0.0740 because it uses fewer edges. Thus a guard and a halo do not answer identical questions.

![Inferred contact maps and guard layers](figures/external-crop-maps.svg)

## Negative measurement control

Raw archived positive IDs never share a face directly in any of the six inspected masks. Zero-labelled pixels account for approximately 9–10% of each image. A direct adjacency count would return zero edges, even though the tissue is not contact-free. The previously stated nearest-label fill creates 926–1,075 candidate pairs per image; contact thresholds and exclusions then reduce them. This is a segmentation-encoding issue, not biological evidence. The inference method can create false contacts or omit actual ones; validation against manually curated contacts and different segmentation recipes remains worthwhile.

Three region labels were fragmented in two inspected frames (two in W-R1 frame 14 and one in W-R2 frame 7); these were excluded with other incomplete labels and their immediate neighbours. The quality-control CSV reports the exclusions rather than treating them as biological outliers.

## Interpretation and limit

This is an externally acquired source from a different group, organism and tissue than 008–009, and evaluates a fixed numerical question from the previous studies. It establishes the transfer of the **degree-context sensitivity within our inferred contact graphs**, not the magnitude or sign of an in-vivo biological neighbour relationship. It does not independently replicate a biological conclusion because both recorded regions were drawn from a single mouse. The original source graph is an imperfect reference with finite boundaries; a halo cannot restore neighbours missing from that source.

The result supports the [practical correction recipe](../012-planar-crop-control/CORRECTION.md): record the ROI edge set, compute endpoint degree using a separately specified broader context when available, and state whether a guard changes the estimand. General graph sampling and border effects are known; novelty is not established by repeated numerical agreement. Next useful independent check: a specimen-identified dataset with multiple organisms and manually validated adjacency (including an alternative gap-contact reconstruction), analysed with the same frozen estimator and with specimen-level summaries.
