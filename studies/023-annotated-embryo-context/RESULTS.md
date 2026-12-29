# Results — annotated embryo context

## Fixed primary comparison

| Quantity | TP01, central half of x extent |
|---|---:|
| Archived cells / contacts | 4,935 / 14,521 |
| Retained cells / identical retained contacts | 2,749 / 7,994 |
| Reference r (full archived degrees) | −0.132248 |
| Crop-induced r | +0.019052 |
| Same-edge delta | +0.151301 |
| Out-of-slab one-hop cells / crossing edges | 175 / 340 |
| Halo r | −0.132248 |
| Guard contacts / r | 7,484 / −0.136887 |

The primary crop reverses sign even with the source-authored reciprocal adjacency list; no nearest-label filling or rescoring of contacts was required. The restored reference is the correlation of the same edge endpoints under the deposited degrees, not a measurement of molecular signaling or a tissue property free of archival errors.

## Sensitivity and counterexamples

| Repeated settings (not independent) | All shifts | Negative-to-positive |
|---|---:|---:|
| 60 snapshots, central half x | 51 upward / 9 downward | 9/60 |
| 60 snapshots × 3 axes × 3 widths | 522 upward / 18 downward | 263/540 |

The 540 deltas range −0.022192 to +0.311514, median +0.116037. **The shift is not guaranteed to be upward, nor to flip sign.** The 18 downward settings and 277 non-reversals are included, with no positive-to-negative sign reversals in these data. A simple counterexample is TP31, central 75% x, delta −0.022192. For all 540 settings, one-hop halo restored the original degrees for every retained cell and the correlation exactly; the guard produced identical degrees on its restricted edges, with zero correlation error. Guard and original edge samples can differ.

Compared with the earlier 238 settings in study 011 (all upward), these real topology tables narrow the empirical generalization. They are evidence of a measurement-context artifact in a distinct recording and a counterexample to universal directional shift, not independent biological replication of a genotype or disease effect. The exact halo equality is a mathematical identity when the reference adjacency is complete for the retained nodes. This cannot recover neighbours never observed by the investigators. General network sampling bias predates this work; no novelty priority is claimed.

See [figure](figures/context-audit.svg) and [full aggregate CSV](results/audit.csv). The original five independent-specimen cohort remains an open validation target.
