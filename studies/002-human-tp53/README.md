# 002 · TP53 and the human cell-line DNA damage response

**Status:** measured descriptive reanalysis of published gene expression · not independent biological replication or clinical research

## Question

Do published human colorectal cancer cell-line arrays show different transcriptional responses to DNA damage for cells with wild-type TP53 versus TP53-null status, within the same cell-line background?

This parallel study complements [001 — SOG1 in Arabidopsis](../001-arabidopsis-sog1/). It does not assume the plant and human regulatory proteins are evolutionary orthologs, or that their tissues, experimental conditions or measurement technologies are comparable.

## Design and sources

- Sur et al. (2009), *PNAS*, [doi:10.1073/pnas.0813333106](https://doi.org/10.1073/pnas.0813333106), [full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC2656188/). The paper reports differences in the expression response of PLK1 and other cell-cycle-associated genes across TP53 backgrounds.
- Public [GEO GSE13886](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE13886): 13 cell-line arrays, 24 hours after the published DNA damage exposure. These are established human colorectal cancer cell lines, not clinical outcomes or individual patient records. The dataset specifically states that there are **no biological replicates**.
- Platform [GPL4133](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL4133): Agilent whole human genome microarray, feature-number version. The [sample-level measurement definition](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM349761) states the VALUE is the normalized log₂ ratio of irradiated to nonirradiated samples on the same array.
- Source files are independently pinned by SHA-256 in [inputs.json](inputs.json). No raw array signals, sequence data, individual patient data, probe sequences or full source matrices are stored in the repository.

## Analysis

1. Verify complete GEO expression matrix (45,015 features × 13 arrays), sample-level organism and 24-hour metadata, and exact within-line WT/null sample IDs.
2. Read only feature, Entrez gene ID and symbol columns of the public reference platform annotation. Exclude multiply mapped/unannotated features; retain unique numeric Entrez IDs and single symbols. For each gene, summarize all its retained feature measurements by their median **within each individual array** (32,876 features → 19,200 genes). Multiple features are not biological replicates.
3. Inspect six literature-motivated markers: CDKN1A and MDM2 (known p53 response markers); PLK1 and AURKB (highlighted in the paper's expression findings); RAD51 and BRCA1 (also observed in study 001, included for descriptive continuity, not formal orthology analysis). Require exact unambiguous symbol/Entrez mappings.
4. Compute the deposited log₂ response difference (null minus WT) for the explicit WT/null pairs in HCT116, RKO and SW48. DLD-1 does not have that same WT/null panel and is displayed but not included in that contrast. No variant is pooled into another.
5. Report measured ratios and differences, not significance, confidence intervals, biological causal effects, or proposed treatment targets.

## Results

![Human cell-line expression marker panel](figures/marker-panel.svg)

![Within-line response contrasts](figures/within-line-contrasts.svg)

| Marker | HCT116 null − WT | RKO null − WT | SW48 null − WT |
|---|---:|---:|---:|
| CDKN1A | -2.065 | -0.738 | -1.851 |
| MDM2 | -1.016 | -1.473 | -1.883 |
| PLK1 | +1.195 | +0.271 | +1.829 |
| AURKB | +1.302 | +0.586 | +2.456 |
| RAD51 | +1.591 | +0.460 | +1.670 |
| BRCA1 | +0.482 | -0.490 | -0.423 |

The PLK1 and AURKB responses are more positive in the null contrast across all three backgrounds. CDKN1A and MDM2 responses are smaller in the null contrast across the same backgrounds. These are qualitative observations consistent with the published cell-line response, not proof of a mechanism or a new biological result.

The RAD51 and BRCA1 patterns are not the same as the early plant marker trends observed in study 001. In particular, these human arrays represent established cancer cell lines at a different sampling time and exposure; there is no basis to attribute these differences to organism-level DNA repair ability. The human experiment is not a test of healthy human cells.

Small generated results: [sample design](results/samples.csv), [marker ratios](results/marker-ratios.csv), [within-line contrasts](results/within-line-contrasts.csv), [run summary](results/summary.json).

## Reproduce

```sh
python -m pip install -r requirements.txt
python studies/002-human-tp53/analyze.py
(cd studies/002-human-tp53 && python -m unittest -v)
```

The full source files are cached locally. After download use `--offline` for a network-independent replay. The four unit tests check exact within-line contrast signs, probe collapse and ambiguous gene labels, source checksum rejection and matrix/annotation validation. Tested under Python 3.12.16 with the same pinned dependencies as study 001.

## Interpretation and limitations

- The data are author-deposited, already normalized; the analysis does not recreate the scanner normalization or probe-level error estimates.
- **One array per variant** means genuine biological variability cannot be estimated. The three cell backgrounds are not biological replicates for one another, and feature multiplicity does not fix this problem. No statistical-significance or population inference is made.
- Cancer cell-line histories and genetic background limit generalizability. These data cannot determine p53 behavior in normal human tissue or an intact organism.
- Differences in relative transcript abundance do not measure DNA repair, cancer progression, drug effects or clinical outcomes. No drug recommendation, intervention, cell manipulation or sequence engineering is proposed.
- Direct cross-species contrasts would require independent data, matched biological contexts and verified orthology. SOG1 and p53 have analogous regulatory roles in the literature but are not interchangeable molecules.

