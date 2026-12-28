# 001 · SOG1 and the plant DNA damage response

**Status:** measured descriptive reanalysis of published data · not independent biological replication

## Question

How do transcriptional responses to DNA damage differ between wild-type *Arabidopsis thaliana* seedlings and the sog1-1 mutant over 24 hours? The published work described SOG1 as a central transcriptional regulator and reported a reduced response for many damage-responsive genes in sog1-1. This study asks whether that qualitative pattern is visible in publicly reprocessed RNA-seq count data.

## Design and provenance

- Primary paper: Bourbousse, Vegesna & Law, *PNAS* (2018), [doi:10.1073/pnas.1810582115](https://doi.org/10.1073/pnas.1810582115), [full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC6310815/).
- Source accession: [GEO GSE112748](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112748) (t vs. t₀).
- Processed counts: [NASA OSDR OSD-508](https://osdr.nasa.gov/bio/repo/data/studies/OSD-508), [DOI 10.26030/jk73-dr85](https://doi.org/10.26030/jk73-dr85), version 5, STAR unnormalized gene count matrix.
- 36 public RNA-seq libraries: two genotypes × nine sampling points × two biological samples. Samples are whole seedlings. Compare each genotype to its own t₀. This is not a time-matched mock design.
- All count columns agree with GEO accessions and titles; the genotype, time and treatment fields were independently checked from the GEO series metadata. NASA's published count-matrix MD5 matches the downloaded counts.
- The downloaded NASA SampleTable CSV was not used because its independently checked MD5 did not match the published entry. The authoritative GEO series metadata is used instead. All **used** inputs are pinned in [inputs.json](inputs.json), including the NASA checksum manifest.

## Analysis

1. Read all 32,833 gene-count rows; check the exact design, integer counts, unique IDs and complete metadata.
2. Calculate median-of-ratios size factors using the 19,673 genes positive in every library, rescaled to geometric mean one. Divide each sample's counts by its factor. This method assumes many expressed genes are not strongly shifted; it estimates relative, not absolute RNA abundance.
3. Retain genes with at least 10 raw counts in at least two libraries (21,038 genes).
4. For each genotype and time point, calculate the log₂ ratio of the two-sample mean normalized count plus one to the same genotype's t₀ mean plus one. Evaluate sensitivity using pseudocounts 0.5, 1, and 2. The WT response minus mutant response is additionally generated as a descriptive contrast, **not** a causal genotype interaction estimate.
5. Inspect four literature-selected loci: RAD51 and BRCA1 (DNA-repair related), CYCB1;1 (plant cell-cycle/repair-associated), and SMR5 (checkpoint-associated); absent signal is reported as not estimable.
6. Use exploratory PCA of centered log₂(normalized count + 1) for retained genes, without feature scaling. Axis signs are arbitrary; neither separation nor proximity demonstrates causation.

This is an effect-size and quality-assessment analysis. A twofold cutoff is descriptive, not a differential-expression significance test. We make no p-value, confidence interval or target-prioritization claim. With only two samples per group and no matched mock throughout the time course, stronger causal or inferential conclusions would be misleading.

## Results

![Four preselected marker time courses](figures/marker-trajectories.svg)

At 90 minutes, the measured log₂ response versus each genotype's t₀ was:

| Marker | Wild type | sog1-1 |
|---|---:|---:|
| RAD51 (AT5G20850) | +6.578 | −0.726 |
| BRCA1 (AT4G21070) | +7.367 | −0.883 |
| CYCB1;1 (AT4G37490) | +4.429 | +0.018 |
| SMR5 (AT1G07500) | not estimable | not estimable |

The first three examples show marked early induction in WT, less so in sog1-1, consistent with the direction of the original work. **SMR5 returned zero assigned reads in every sample in the specific reprocessed matrix**. This is a data/quantification limitation, not evidence that SMR5 is biologically absent or unaffected. No alternative marker was substituted to conceal that result.

![Genome-wide descriptive response](figures/global-response.svg)

At 90 minutes, 3,113 WT genes and 1,414 mutant genes exceeded the twofold descriptive effect threshold (pseudocount 1). At six hours the pattern reversed for that global metric (2,899 WT versus 3,790 mutant). The same ordering held at both time points for pseudocounts 0.5 and 2; it would be incorrect to claim *all* responses are smaller in sog1-1. This threshold-based count cannot be equated to the paper's differential-expression calls, direct-target analysis or network path assignments.

![Sample quality and PCA](figures/sample-pca.svg)

Library totals ranged from 5.49 to 18.52 million assigned counts; size factors ranged from 0.482 to 1.604. PC1 and PC2 explain 24.56% and 18.11% of the variance in this descriptive transformation. The plot is a check of sample structure, not a clustering or hypothesis test.

Small generated tables: [sample QC](results/sample-qc.csv), [marker effects](results/marker-effects.csv), [global response and sensitivity](results/global-response.csv), [run summary](results/summary.json).

## Reproduce

From the root:

```sh
python -m pip install -r requirements.txt
python studies/001-arabidopsis-sog1/analyze.py
(cd studies/001-arabidopsis-sog1 && python -m unittest -v)
```

After a verified download, add `--offline` to replay without the network. Use `--cache DIR` and `--output DIR` to control local paths. The generated full contrast table is ignored by Git to keep this repository compact. Figures are generated as SVG and PNG. The five tests cover normalization, input validation, real metadata completeness, checksum rejection and baseline/effect arithmetic. The analysis was executed with Python 3.12.16, NumPy 2.3.5, pandas 2.2.3 and Matplotlib 3.10.8 in Linux.

## Limitations and next questions

- These are the same original biological samples reprocessed by NASA, not independent organisms or a new wet-lab experiment.
- The original metadata reports Columbia-0 WT and a mixed Landsberg erecta/Columbia background for sog1-1 with a reporter. Genotype differences may therefore reflect background and reporter differences, as well as SOG1.
- The published time-course treatment is specific to experimental plant seedlings; it does not represent a human intervention. Effects can mix treatment, development, time, and organism-level composition. Sample counts are small and comparisons use genotype-specific t₀, not a time-matched mock.
- RNA abundance does not establish protein activity, repair efficiency, cell survival, clinical benefit or mechanisms of metastasis. This is not a therapeutic proposal.
- The study does not reproduce the paper's DREM model, binding peaks, or full differential-expression analysis. The observed early marker trajectories and aggregate effects are a bounded qualitative check.
- Next: evaluate a time-matched mock dataset from the same paper and a separate human p53 dataset. Cross-species comparisons need verified functional/orthology mappings and careful treatment of distinct experimental designs.

## References for marker selection

- Yoshiyama et al. (2009), [doi:10.1073/pnas.0810304106](https://doi.org/10.1073/pnas.0810304106), including RAD51, BRCA1 and AT1G07500 in the published response table.
- Weimer et al. (2016), [doi:10.15252/embj.201593083](https://doi.org/10.15252/embj.201593083), on CYCB1;1 in the plant DNA damage response.
- Gene identifiers: [BRCA1](https://www.ncbi.nlm.nih.gov/gene/827854), [CYCB1;1](https://www.ncbi.nlm.nih.gov/gene/829904), [SMR5](https://www.ncbi.nlm.nih.gov/gene/837264).
