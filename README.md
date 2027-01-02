<div align="center">

# DNALab

**Open computational biology · reproducible experiments · public scientific data**

Research notebooks for understanding how living systems protect, regulate and renew themselves.

[Studies](#study-index) · [Findings ledger](FINDINGS.md) · [Reproduce a study](#reproduce) · [Research boundaries](#research-boundaries)

</div>

![Measured Arabidopsis DNA damage response](studies/001-arabidopsis-sog1/figures/marker-trajectories.svg)

*Actual public RNA-seq counts, independently reanalyzed. The plot shows transcript responses, not DNA damage removal or clinical outcomes.*

## Study index

| Study | System | Question | Evidence |
|:--|:--|:--|:--|
| [001 — SOG1 and the plant DNA damage response](studies/001-arabidopsis-sog1/) | *Arabidopsis thaliana* | Does the response differ in wild type and sog1-1 over time? | 36 RNA-seq samples; 21,038 retained genes |
| [002 — TP53 and the human cell-line response](studies/002-human-tp53/) | Human cancer cell lines | Do matched TP53-null / WT cell lines differ in their transcriptional response? | 13 deposited arrays; 19,200 collapsed genes |
| [003 — Time-matched plant controls](studies/003-arabidopsis-matched-mock/) | *Arabidopsis thaliana* | Does the early response persist with time-matched controls? | 48 RNA-seq samples; 20,756 retained genes |
| [004 — Trp53 response in mouse HSPCs](studies/004-mouse-trp53-hspc/) | *Mus musculus* | How variable is the response across animal-derived RNA libraries? | 12 libraries; 13,753 retained genes |
| [005 — Replicated count models](studies/005-replicated-count-model/) | Plant + mouse | Which interactions withstand a count model and BH correction? | 20 libraries in separate fits; sensitivity analysis |
| [006 — Cross-species evidence map](studies/006-cross-species-evidence/) | Plant + mouse + human | Which marker directions agree, and which differ? | Orthology mapping, evidence matrix, labeled toy simulation |
| [007 — Tissue topology](studies/007-tissue-topology/) | Two plants + three animals | How much do local neighbour distributions agree? | 5,217 published cell counts; abstract graph illustration |
| [008 — Arabidopsis pavement-cell adjacency](studies/008-pavement-cell-adjacency/) | *Arabidopsis thaliana* | Is the shared polygon pattern universal? | 14 deposited adjacency graphs; two direct image checks |
| [009 — Animal epithelial adjacency](studies/009-animal-epithelial-adjacency/) | *Drosophila melanogaster* | Are inferred contact histograms robust to digital definitions? | 31 real segmented images; contact and border sensitivity |
| [010 — Degree-preserving graph baseline](studies/010-degree-preserving-baseline/) | Plant + animal networks | Does local triangle closure exceed a nonspatial degree-only reference? | 38 primary graphs; 1,408 computational draws including sensitivity |
| [011 — Degree-context audit](studies/011-degree-context-audit/) | Plant + animal networks | Can restricting degree change apparent neighbour correlation on the same edges? | 38 primary graphs; 238 repeated analysis settings; exact covariance audit |
| [012 — Synthetic planar crop controls](studies/012-planar-crop-control/) | Artificial planar graphs | Does crop shape affect degree correlation and can a halo preserve it? | 400 synthetic crops; exact estimator check; correction recipe |
| [013 — External empirical contact audit](studies/013-external-contact-audit/) | Mouse epidermis | Does the fixed same-edge correction transfer to another public tissue dataset? | Two regions of one mouse; 36 repeated settings; exact halo check |
| [014 — Host liver fibrosis expression](studies/014-hcv-host-fibrosis/) | Human liver | Do bulk cirrhotic expression differences agree with anatomical compartment differences? | 60 bulk samples; 9 independent subjects across 72 repeated captures; aggregate only |
| [015 — Paired pancreatic tissue expression](studies/015-pdac-paired/) | Human pancreas | Are host marker-panel differences consistent across paired tumor/non-tumor cohorts? | 45 primary pairs, 36 archived external pairs; QC sensitivity |
| [016 — Shared host tissue signals](studies/016-shared-tissue-signals/) | Human liver + pancreas | Do curated expression sets agree across contexts and normalization choices? | Reactome release 99; seven fixed contrasts; independent stage RNA-seq counterexample |
| [017 — Metastatic-site expression context](studies/017-metastatic-site-context/) | Human PDAC + local organ reference tissue | How does reference-organ choice alter bulk expression contrasts? | 270 archival tissue samples; unpaired descriptive context audit |
| [018 — Observational muscle aging](studies/018-observational-aging/) | Human skeletal muscle; comparative longevity context | Are broad age-associated expression directions consistent across cohorts? | 53 healthy adult biopsies, 22 biceps and 62 surgical adult muscle samples; no primary association passes correction |
| [019 — Disease regression evidence map](studies/019-regression-evidence-map/) | Human clinical evidence | What distinguishes molecular change, regression, remission, cure and functional recovery? | Official clinical guidance and attributed aggregate endpoints; not a treatment plan |
| [020 — Paired recovery expression audit](studies/020-paired-recovery/) | Human liver | Are longitudinal host-expression changes consistent with tissue recovery measurements? | Nine immediate EOT pairs; 19 separate year-one archived pairs; explicit outcome metadata discrepancy |
| [021 — HIV recovery evidence](studies/021-hiv-recovery/) | Human clinical and population evidence | Why is sustained suppression distinct from cure and immune recovery? | WHO cascade denominators; two published longitudinal immune cohorts; exceptional remission context |
| [022 — Platelets and fibrosis context](studies/022-platelet-fibrosis-context/) | Human clinical evidence | Does platelet recovery establish fibrosis regression? | Three published aggregate cohorts; denominator-dependence illustration |
| [023 — Annotated embryo contact-network context](studies/023-annotated-embryo-context/) | *Drosophila melanogaster* embryo | Does same-edge crop sensitivity persist with source-provided contacts? | One archived embryo, 60 frames, 540 repeated cuts; 18 downward shifts; exact halo recovery |
| [024 — Wing-disc context across identified specimens](studies/024-wing-disc-context/) | *Drosophila melanogaster* wing discs | Does boundary-context sensitivity persist across source-identified discs? | Three canonical and three comparison discs; 144 repeated cuts; 64 sign flips in both directions; exact halo |
| [025 — Depth-limited contact context](studies/025-depth-context/) | *Drosophila melanogaster* wing discs | Do deeper contacts alter degree correlations on fixed apical edges? | Six discs, 466 cumulative settings; outside-only restoration inadequate, complete incident-depth recovery exact |
| [026 — Individually identified plant meristems](studies/026-meristem-context/) | *Arabidopsis thaliana* shoot apices | Does the same-edge audit generalize across distinct plants? | Eight WT plants, 40 frames, 240 settings; seven primary sign reversals, bidirectional counterexamples |
| [027 — Venus flytrap temporal response context](studies/027-dionaea-response-context/) | *Dionaea muscipula* | How stable are detected transcript sets across two time-matched contrasts? | Two archived tests, 14,703 common targets; 12 shared discoveries at original q ≤ 0.05 |
| [028 — Sarracenia morphogenesis context](studies/028-sarracenia-morphogenesis-context/) | *Sarracenia purpurea* | Can observed division angles and tissue geometry determine causal order? | 254 published cell observations; six displayed tests; 768 abstract simulations with exact endpoints |
| [029 — Lizard tail regrowth context](studies/029-lizard-recovery-context/) | *Anolis carolinensis* | Does molecular similarity depend on temporal reference and cell weighting? | Ten archived libraries, 36,510 barcodes; matched-date and day-zero comparisons under four weighting/filter conditions |
| [030 — Skin recovery in spiny and laboratory mice](studies/030-spiny-mouse-skin-context/) | *Acomys cahirinus* + *Mus musculus* | Is approach toward unwounded tissue similar during differing repair outcomes? | 23 libraries, 14,548 shared features; four distances and leave-one-baseline sensitivity |
| [031 — Mouse digit-tip recovery context](studies/031-mouse-digit-recovery-context/) | *Mus musculus* digit tips | Does aggregate expression steadily approach an unamputated reference? | Six archived libraries, 50,040 barcodes; day 17 closest under eight sensitivity measures, day 28 farther |
| [032 — Cell-state reprogramming: identifiability](studies/032-state-transition-identifiability/) | Abstract mathematical model | Can repeated state-count snapshots determine individual state changes? | 54,800 feasible two-step tables; exact exhaustive check of 2,025 margin pairs; no biological data |
| [033 — Nepenthes sex-linked evidence context](studies/033-nepenthes-sex-linked-context/) | *Nepenthes* | Does cross-taxon candidate overlap depend on sequence representation? | 183 short-tag rows, seven transcript records and three assembly prefixes; selected-set comparison |
| [034 — Skin recovery across expression platforms](studies/034-skin-recovery-platform-audit/) | *Acomys cahirinus* + *Mus musculus* | Does baseline proximity and relative recovery ordering persist in earlier array data? | 33 arrays; both species approach baseline in all 20 settings; ordering depends on metric and feature subset |
| [035 — Sampling variability in skin recovery distances](studies/035-skin-centroid-sampling/) | *Acomys cahirinus* + *Mus musculus* | Does the estimated centroid approach survive finite-sample dispersion adjustment and library omissions? | 56 archived libraries/arrays, 12 configurations; 86 of 1,130 omission settings reverse the adjusted contrast |
| [036 — Nepenthes peristome measurement context](studies/036-nepenthes-peristome-context/) | *Nepenthes × hookeriana* | Does the deposited worksheet reproduce the reported dimension statistics? | 599 worksheet rows; literal length/width match; post-hoc thickness regrouping reproduces reported F, df and all six adjacent Tukey comparisons |
| [037 — Carnivorous-plant gland scaling context](studies/037-carnivorous-gland-scaling/) | *Drosophyllum*, *Drosera*, *Dionaea*, *Nepenthes* | Are nested published scaling factors consistent with anatomical column labels? | Six published aggregate columns; 32/48 literal overlaps vs 48/48 under a crossed-factor sensitivity; one combined-count exception |

**Comparative botany:** [Cannabis sativa source eligibility](notes/cannabis-comparative-botany/) · archived anatomical and general cellular-expression evidence; quantitative contact-network validation pending.

**Comparative carnivorous plants:** [Nepenthes, Dionaea, Drosera and Sarracenia source registry](notes/carnivorous-plant-biology/) · specimen and tissue context; response, morphology, sex-linked, measurement-context and cross-gland scaling audits in 027–028, 033 and 036–037.

**Research note:** [Boundary-dependent sign reversal in cellular contact-network degree correlations](notes/boundary-degree-context/) · preliminary synthesis of studies 011–013 and 023–026, including spatial and depth-context limits, for review.

## Purpose

DNALab is an independent computational research workspace, not a medical or wet-lab service. It is organized around small, testable questions across plants, animals, humans and other organisms. Each study has an explicit question, a frozen data reference, code, figures, measured results and limitations. Data processing and interpretation are kept separate from hypotheses. The [findings ledger](FINDINGS.md) records evidence tiers, negative results, corrections and validation questions.

The initial theme is the DNA damage response: how conserved biological processes are regulated in different organisms. Future studies may examine other cellular mechanisms. A negative or ambiguous result is a valid result, and a new analysis of published data is not an independent biological replication.

## Reproduce

Use Python 3.12 and the pinned scientific dependencies. Each study documents its own entry point and cache requirements.

```sh
python3 -m venv .venv
. .venv/bin/activate
pip install -r requirements.txt
python studies/001-arabidopsis-sog1/analyze.py
(cd studies/001-arabidopsis-sog1 && python -m unittest -v)
```

The study verifies downloaded inputs against exact checksums. Original public counts stay in a local cache, not in this repository. Small aggregate results and vector graphics accompany each study. All figures are generated from the stated sources; the illustrative simulation in study 006 is explicitly labeled. Study 005 additionally uses `requirements-model.txt`.

## Research boundaries

- Public, non-identifying scientific data only; no patient-level or personal records.
- Computational analyses and non-operational educational models; no wet-lab or human experiments.
- No diagnostic, clinical, therapeutic or commercial claims.
- Cite primary studies, preserve source provenance and distinguish evidence from interpretation.
- Review scientific issues before extending the scope; reproducible code and critical corrections are welcome.
