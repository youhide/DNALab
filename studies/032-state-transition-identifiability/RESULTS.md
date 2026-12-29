# Results — abstract state transitions do not identify lineage

## Synthetic examples

| Snapshot | State A | State B | State C | Total |
|---|---:|---:|---:|---:|
| t0 | 12 | 6 | 2 | 20 |
| t1 | 8 | 8 | 4 | 20 |
| t2 | 6 | 8 | 6 | 20 |

There are 137 feasible integer transition tables from t0 to t1, and 400 from t1 to t2. Under the unconstrained, conserved-population model, all 137 × 400 = **54,800** ordered pairs of tables can generate the three identical count snapshots. These are table sequences, not a count of individually labeled trajectories.

| Interval | Minimum number whose endpoint label differs | Maximum | Possible A-to-C count |
|:--|--:|--:|:--|
| t0 → t1 | 4 | 20 | 0–4 |
| t1 → t2 | 2 | 20 | 0–6 |

For t0→t1, two concrete tables give the same observed counts:

```
                 End A  B  C
Minimal changes:      8  2  2   Start A
                      0  6  0   Start B
                      0  0  2   Start C

Maximal changes:      0  8  4   Start A
                      6  0  0   Start B
                      2  0  0   Start C
```

One implies four entities differ from their individual starting label, the other twenty. Neither is uniquely selected by the observed margins. If labels can change more than once between observations, these endpoints cannot identify an event count even given a table.

## Exact general check

For fixed three-label input and output counts a and b with equal total n, the minimum number with different endpoint labels is half the sum of absolute count differences. For the maximum, subtract the sum of forced diagonal entries max(0, a_i + b_i − n) from n. Enumerating all 12,870 nonnegative integer tables summing to eight verifies these extrema for all 2,025 possible initial/terminal margin pairs. Of these, 1,764 have different minimum and maximum endpoint-change counts, and 261 do not. These are mathematical cases, not empirical frequencies or biological samples.

## Interpretive limits

Cellular reprogramming concerns a change in cell identity or state; similarity of transcript profiles is not by itself direct evidence of lineage or functional identity. This toy model shows how even exact state counts, more informative than whole-tissue expression distances, can leave individual histories unresolved. Real tissues additionally have changing cell number, sampling bias, spatial structure, proliferation, loss and possibly other heterogeneous states. The model does not simulate a genetic modification, identify a reprogramming target or claim an intervention is effective. Independent lineage and functional evidence would be needed before interpreting actual observations as identity changes.

Five unit tests and deterministic output replay verify the enumeration. No biological dataset was analyzed in this study.
