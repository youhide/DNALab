# 037 — Carnivorous-plant gland scaling context

**Question:** Are the published cell-to-gland and gland-to-zone scaling factors numerically consistent with the anatomical counts assigned to each gland type?

![Original audit figure, from published numeric summaries](figures/gland-scaling.svg)

## Source and scope

Ivesic et al. (2023), [*Plants* 12(2):341](https://doi.org/10.3390/plants12020341), report measurements of glandular anatomy and cellular endocytotic vesicle summaries across five carnivorous-plant species. The two types of gland in *Drosophyllum lusitanicum* are listed in separate columns; the four other columns are *Drosera capensis*, *D. roseana*, *Dionaea muscipula* and *Nepenthes × ventrata*.

This audit uses the **published aggregate table entries only**, not raw images or individual cell measurements. Source Table 1 contains anatomical counts; Table 2 contains the printed volume and marker-mass summaries at three nested levels. The paper describes different areas for some species and geometric estimation or direct counting depending on the gland. None of the six columns represents an independently replicated biological sample in this audit. Raw observations are not included in the public article; the authors say they are available on request. No external contact was made.

The source is open access (CC BY 4.0). The [archived full-text XML](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9863405/fullTextXML) was retrieved on 2027-01-02 and checked against the [publisher's Tables 1–2](https://www.mdpi.com/2223-7747/12/2/341) and the [PMC PDF table](https://pmc.ncbi.nlm.nih.gov/articles/PMC9863405/pdf/#page=6). The full XML stays in a local cache, not this repository. See [source.json](source.json) for its exact hash.

## Calculation and interpretation

1. Read the original column headers from XML, including their two-column span. Hold the published species and gland labels fixed.
2. Treat each positive printed mean or SD as a closed interval of half its last displayed decimal unit on either side. These are **rounding bounds**, not biological confidence intervals.
3. Take the ratio of each pair of nested summaries (gland/cell and zone/gland). For each column and scaling stage, intersect the four independently printed ratio bounds: volume mean, volume SD, marker-mass mean and marker-mass SD. These four constraints are algebraically related, not independent observations.
4. Compare the intersected factors with the same-column anatomical mean count intervals. As a **post-hoc exploratory sensitivity** after noticing the two *Drosophyllum* mismatches, enumerate the identity and three possible within-species swaps of the two anatomical factor rows. Other species stay fixed. Check exact joint feasibility across all three printed levels, including one shared intermediate value for each metric. Separately check the combined anatomical cell-per-zone mean, where the component counts belong to a single source column.
5. Check the independent printed area-ratio arithmetic in the four columns estimated from gland area/cell area.

The mathematical compatibility test assumes the published aggregate groups were scaled by constant mean factors. It deliberately does not assert that the source necessarily used this exact computation or that the true specimen-level numbers are known. No new statistical p-values, intervention, nutrient-uptake estimate, production or physiological optimization is supplied. The alternative mapping is not a validated correction, and no organism-specific performance claim follows.

## Reproduce

```sh
curl -fL https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9863405/fullTextXML -o PMC9863405.xml
python -m pip install -r studies/037-carnivorous-gland-scaling/requirements.txt
python studies/037-carnivorous-gland-scaling/analyze.py PMC9863405.xml
python studies/037-carnivorous-gland-scaling/plot.py
(cd studies/037-carnivorous-gland-scaling && DNALAB_037_SOURCE=/absolute/path/PMC9863405.xml python -m unittest -v)
```

See [results](RESULTS.md) for the crossed-factor finding, the remaining exception, and limits. The XML hash must match before analyzing; if the provider has revised it, inspect the source rather than weakening the hash check.
