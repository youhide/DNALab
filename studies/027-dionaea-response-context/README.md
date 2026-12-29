# 027 — Venus flytrap response context across time

**Question:** How much of the published prey-associated transcriptional signal at one hour is still detected at 24 hours, when the tested feature universe and multiple-testing threshold are made explicit?

![Measured significance-set overlap and rank sensitivity](figures/response-context.svg)

Rentsch, Blanco and Leebens-Mack (2024) sampled *Dionaea muscipula* traps at multiple times and contrasted prey-containing versus mechanically triggered traps without prey. Source: [PLOS ONE, doi:10.1371/journal.pone.0305117](https://doi.org/10.1371/journal.pone.0305117), public project PRJNA981540, [author analysis tables](https://github.com/mellamosummer/2022VenusFlyTrap/tree/50a014f9bfc3e6f34c69cf5767eaa9216eaa6697).

The article reports four biological replicate traps in each of the four groups used for these two time-matched contrasts (16 libraries in total). The two downloaded tables summarize the original Sleuth likelihood-ratio tests; this is an audit of those outputs, not a refit to the original count matrices or longitudinal measurements of the same plant.

## Exploratory design

- Primary: match exact deposited target IDs (not gene symbols or orthologs). Preserve the original q-values calculated separately within each contrast's universe; count overlapping discoveries at q ≤ 0.05 in the common universe. Report discoveries not assessed at the other time separately.
- Recompute Benjamini–Hochberg adjusted p-values over each entire deposited table as a numerical check, without re-adjusting on the common subset.
- Sensitivity: q thresholds 0.01, 0.025, 0.05, 0.1, 0.2; rank by original p-value with deterministic ID tie breaking, inspect top 100, 250, 500 and 1,000 common targets and report boundary ties. Calculate descriptive Spearman correlation of p-values (not signed expression).
- A likelihood-ratio test statistic is not a signed fold change. Detection at one time only is not evidence that a target changed between times; there is no time-by-treatment interaction fit. Preserve untested targets explicitly. Negative available test statistics paired with p=1 are audited rather than interpreted as downregulation.
- No inferential overlap p-value: correlated features and independent time-group samples invalidate a naive target-as-independent-replicate interpretation. No biological mechanism, intervention, clinical or priority claim.

## Reproduce

```sh
python -m pip install -r studies/027-dionaea-response-context/requirements.txt
python studies/027-dionaea-response-context/analyze.py --cache /path/to/private/cache
python studies/027-dionaea-response-context/plot.py
(cd studies/027-dionaea-response-context && python -m unittest -v)
```

With previously verified downloads, use `--offline`. The two tables (about 6 MB total) are excluded from version control. Only aggregate derived counts and charts are shared. See [results](RESULTS.md).
