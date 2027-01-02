# Results — gland scaling arithmetic

**Evidence tier:** exploratory reanalysis of published aggregate numbers. Not independent biological replication.

## Two crossed factors in the Drosophyllum columns

Table 2's gland/cell and zone/gland factors were inferred from four printed summaries with exact rational intervals. The combined feasible factor intervals are shown below. No confidence intervals are inferred.

| Source column | Cells / gland: printed → implied range | Glands / zone: printed → implied range |
|---|---:|---:|
| *Drosophyllum*, sessile | 46 → 172.928–173.840 | 41 → 21.381–21.388 |
| *Drosophyllum*, stalked | 174 → 46.115–46.138 | 21 → 40.992–40.996 |
| *Drosera capensis* | 208 → 207.962–208.569 | 225 → 224.752–224.778 |
| *Drosera roseana* | 36 → 35.376–35.558 | 107 → 107.350–107.413 |
| *Dionaea muscipula* | 24 → 24.402–24.454 | 5,213 → 5,211.951–5,213.806 |
| *Nepenthes × ventrata* | 164 → 163.448–163.658 | 19,139 → 19,138.466–19,139.805 |

The four non-*Drosophyllum* columns each have overlap with the same-column count after accounting for the displayed rounding precision. The two *Drosophyllum* columns match **neither** of their declared component factors; all 16 of their component metric checks fail. Opposite-type count intervals overlap both implied stages for both columns.

| Exploratory anatomical mapping (Drosophyllum only) | Metric overlaps / 48 | Combined stage overlaps / 12 | Jointly feasible columns / 6 |
|---|---:|---:|---:|
| Literal labels | 32 | 8 | 4 |
| Swap cell-count factors only | 40 | 10 | 4 |
| Swap gland-count factors only | 40 | 10 | 4 |
| Swap both factors | 48 | 12 | 6 |

For the last row the analysis constructs an exact rational witness for each column: a pair of positive scaling factors such that for each of the four metrics there is **one** feasible intermediate gland value within its printed interval, simultaneously consistent with its cell and zone intervals. Merely intersecting separate stage ratios would not guarantee this.

The four area-based Table 1 columns also have area/gland-cell area ratios compatible with their originally labelled anatomical cell-per-gland intervals. This shows independent internal numerical agreement in Table 1, but it does not resolve which source labels or computations are correct.

## Remaining exception — a combined count

In the joint case that swaps both component count factors, the combined Table 1 cells-per-zone row and Table 2 scaling are jointly compatible in five of six columns. The remaining exception is *Dionaea muscipula*: the intersection of the four direct Table 2 cell-to-zone ratio bounds is **127,249.733–127,438.967**, while the printed combined anatomy estimate is 126,675. Even accounting for its integer rounding interval, a gap of at least 574 cells remains (approximately 0.45% of the printed count). It is small relative to the major *Drosophyllum* discrepancy and may reflect separate estimation or unreported intermediate precision or grouping, rather than a transcription error.

The exact unrounded witness factors are retained as rational strings in [results.json](results.json). They are mathematical compatibility witnesses, **not estimates of actual anatomical values**, nor are they recommended replacement numbers.

## Limits and source novelty check

- The two crossed component factors are a reproducible inconsistency **conditional on the constant-scaling interpretation and published labels**. A switched table label, switched intermediate factors, separately estimated anatomy, or another unpublished workflow could produce the observed pattern. No corrected biological values are asserted.
- Glands are nested in leaves or traps; source specimen-level assignments and raw numbers are unavailable here. The six columns, means and SD are not 48 independent data points. The 48 checks are comparisons of arithmetic constraints, not tests of biological significance; no multiple-testing p-values apply.
- Source absolute zone definitions differ by species. No cross-species biological ranking or physiological inference is intended.
- On 2027-01-02, searches for the DOI with “correction” and “erratum”, and the title with the two printed volumes and *Drosophyllum*, did not locate an author correction or prior account of this specific mismatch. The publisher table, PMC PDF and downloaded XML agree on the column labels and figures. This is a limited literature check, not evidence of priority or proof that no correction exists.
- The article authors' raw measurements or calculation workbook and clarification of the column assignments are necessary to adjudicate the alternatives. No communication or external submission was made.

Twelve local tests passed with the archived XML supplied. The analysis is fully reproducible from the frozen source and uses exact rational arithmetic throughout the compatibility checks.
