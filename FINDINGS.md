# Findings ledger

An openly auditable record of what the evidence supports, what failed, and what should be tested next. A new analysis of earlier public data is not a new biological experiment.

## Evidence tiers

| Tier | Meaning | What makes it stronger |
|:--|:--|:--|
| **Published observation** | A claim or measurement reported by identified source investigators. | Verify source, design, access conditions, and provenance. |
| **Reanalysis** | Independently written code computes a result from existing measurements. | Exact input hashes, explicit contrasts/definitions, reproducible outputs, uncertainty where warranted. |
| **Exploratory signal** | A pattern, counterexample, outlier or discrepancy motivates a testable question; selected after inspecting data. | State competing explanations, negative results, sensitivity and the comparison plan before testing genuinely new data. |
| **Independent replication** | A defined result persists in newly collected or independently designed suitable data under appropriately matched conditions. | Appropriate specimen-level replication, explicit tests and independent assessment; a cross-data computational consistency check alone does not qualify. |

A finding may be noteworthy without being novel. Before making any priority claim, conduct documented primary-literature review and independent validation. All numeric claims below are limited to their source data and definitions. A simulation is labelled separately and cannot substitute for empirical evidence.

## Current observations and open questions

| Evidence | Observation or correction | Unresolved question |
|:--|:--|:--|
| Reanalysis [001](studies/001-arabidopsis-sog1/) | Early Arabidopsis SOG1-associated transcript response differs by genotype; SMR5 has no assigned counts in the dataset. | Can independent data, matched controls and biological readouts corroborate this? |
| Reanalysis [002](studies/002-human-tp53/) | Some marker directions agree across human cell lines, but there is no independent within-condition replication. | Seek better-replicated matched public data. |
| Reanalysis [003](studies/003-arabidopsis-matched-mock/) | Six-hour descriptive patterns differ between baseline-only and time-matched plant datasets, even though early markers agree. The datasets themselves differ, so control drift alone cannot explain this. | Match timing, background and control structure in independent data. |
| Reanalysis [004](studies/004-mouse-trp53-hspc/), [005](studies/005-replicated-count-model/) | Count modeling changes the evidence: mouse Mdm2 interaction survives BH correction and stricter filtering, but Cdkn1a and other examined markers do not. Plant SMR5 remains unestimable. | Larger independent count datasets and alternative mature count models. |
| Synthesis [006](studies/006-cross-species-evidence/) | Marker directions sometimes agree across species, but raw magnitudes are not comparable; plant SOG1 and animal p53 are analogous regulators, not orthologous genes. | Predefine pathway/orthology sets in more comparable datasets. |
| Reanalysis [007](studies/007-tissue-topology/) | Five selected prior tissue samples show similar polygon histograms; primary source confirms two ten-sided frog cells omitted from the later table. | Test other tissue types before generalizing the pattern. |
| Reanalysis [008](studies/008-pavement-cell-adjacency/) | Arabidopsis pavement-cell neighbour distributions depart from that selected range. Two source-mask checks show high graph agreement, but not identical adjacency. | Assess specifiable contact and border definitions on additional tissue masks. |
| Reanalysis [009](studies/009-animal-epithelial-adjacency/) | Animal contact histograms remain similar across tested digital thresholds and border exclusions. Image-to-organism independence is unknown. | Repeat with specimen IDs and calibrated, independent masks. |
| Reanalysis [010](studies/010-degree-preserving-baseline/) | Observed graphs have much greater local triangle closure than degree-only nonspatial rewiring; this is expected in spatial contact networks. Largest-component selection is substantial for some plant images. | Compare against spatial, planar references; preserve region information. |
| **Exploratory signal [011](studies/011-degree-context-audit/)** | With the edge set fixed, using original versus induced endpoint degree changes the apparent correlation: 36/38 primary graphs flip from negative to positive; two remain negative. All 238 repeated settings shift upward. Covariance decomposition identifies the numerical contribution of dropped-neighbour covariation. | Is this crop and degree-context artifact consistent in newly obtained specimen-identified datasets and geometry-controlled reference graphs? |
| **Mathematical validation [012](studies/012-planar-crop-control/)** | Across 400 synthetic crop conditions the correlation shift recurs without biology; smaller/elongated windows produce larger mean shifts in two reference families. A one-neighbour halo with unchanged ROI edges exactly restores the known reference, whereas a guard ring changes the edge sample. | Test the frozen [correction recipe](studies/012-planar-crop-control/CORRECTION.md) on an external segmentation dataset; report unavailable neighbours and specimen limitations. |
| **External-source check [013](studies/013-external-contact-audit/)** | In two mouse hind-paw regions from one animal, all 36 repeated settings reverse sign under induced degree; exact halo recovery on matched edges. Direct positive-face adjacency is absent because masks encode gaps. | Test the same estimand on manually validated contact graphs from multiple identified animals; distinguish measurement proxy and biological inference. |
| **Host-tissue reanalysis [014](studies/014-hcv-host-fibrosis/)** | Bulk HCV-cirrhotic liver has higher ECM, immune and duct-associated scores than normal liver, while the hepatocyte score does not meet the correction threshold. A separate small high/low fibrosis cohort does not show the same ECM increase within captured compartments. | Comparable severity cohorts with composition, procurement and confounder information; aggregate data do not establish a mechanism or clinical use. |
| **Paired tissue reanalysis [015](studies/015-pdac-paired/)** | In 45 PDAC tissue pairs, ECM and duct scores rise and acinar score falls; immune score does not meet correction threshold. All four group-mean directions agree in a second dataset with 36 archived pairs, and remain under fixed-score single-pair omissions, but the original QC exclusion is unresolved. | Verify source QC and measure anatomical composition; no individual, causal or therapeutic inference. |
| **Methodological counterexample [016](studies/016-shared-tissue-signals/)** | Curated ECM expression is positively associated with primary bulk cirrhosis and paired PDAC contrasts, but it is not universal. In an independent mixed-CVH F4 vs earlier fibrosis comparison, CPM and median-ratio scaling reverse mean ECM and innate-immune directions. | Match tissue procurement, etiology and stage; measure composition and verify scaling assumptions. No clinical or causal inference. |
| **Anatomical-context audit [017](studies/017-metastatic-site-context/)** | In archival PDAC tissue, liver hepatocyte marker comparison reverses from +1.148 (metastasis vs primary) to −0.813 after subtracting the descriptive normal-site difference. Lung marker reversal is unstable under single-sample omission. | Verified matched specimens and tissue purity; the difference of group contrasts is not causal adjustment or a metastatic mechanism. |

**No independent biological replication is claimed by the laboratory to date.** No disease, therapeutic or clinical claim follows from these studies. The strongest current methodological signal is 011–013, with explicit exceptions, same-edge mathematical controls and external-source consistency checks (not independent biological replication). General network sampling bias is already documented; novelty of the exact tissue implementation has not been established.

A concise, shareable [research note](notes/boundary-degree-context/) consolidates studies 011–013, including counterexamples and the exact estimand distinction. It is not peer-reviewed.

## Practice for future studies

- Record an inference target before testing new data; separate exploratory choices from prospectively fixed validation.
- Keep biological samples (or the closest known source-level units) separate from cells, technical repeats, simulated draws and image patches. Unknown specimen identity precludes specimen-level significance claims.
- Explicitly identify relevant covariates, alternate controls, measurement limitations and rejected hypotheses.
- Use mature methods and multiple-testing correction when appropriate; no misleading p-values for correlated pseudo-replicates.
- Publish clear counterexamples, null results and later corrections alongside agreements. A later clarification should link back to, not silently overwrite, the earlier numerical result.
