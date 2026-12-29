# 023 — Annotated embryo contact-network context

**Question:** Does the fixed-edge degree-context contrast of [011](../011-degree-context-audit/) occur in a source-provided, rather than independently gap-filled, epithelial adjacency network? Is the upward shift universal across repeated cuts?

![Measured correlations and sensitivity](figures/context-audit.svg)

## Source and design

- Brauns et al. (2024), [The geometric basis of epithelial convergent extension](https://doi.org/10.7554/eLife.95521), eLife. Authors' [pinned deposited files](https://github.com/f-brauns/GastrulationTensionIsogonal/tree/0f8f55f4e99e2ba97a1b28a714c1f61147f5da4d/Data/Snail/Snapshot%20Meshes). One `snail` mutant Drosophila embryo recording, accession `202207111700`, from the [Drosophila morphodynamic atlas](https://doi.org/10.25349/D9WW43). The source authors processed segmentation/tracking with TissueAnalyzer and custom code; they flag an unusual fold in this embryo. The analysis uses the archived coordinate and adjacency tables, not raw microscopy or a new segmentation. It does not compare genotypes.
- The original intended five-specimen validation cohort ([Dye and Popovic, 2026](https://doi.org/10.5281/zenodo.22760592)) is public CC BY 4.0, but byte download could not be completed in the analysis environment. This fallback is a **different** source and only one biological specimen, not equivalent replication.
- Two HDF5 blobs, pinned commit and SHA-256 in [analyze.py](analyze.py); the script rejects wrong hashes, unexpected frame names, missing/duplicate IDs, self edges, nonreciprocal contacts or unknown positive neighbours. Zero-padded contact rows are decoded into unordered reciprocal edges. No original input file redistributed. All 60 frame tables passed QC.
- The primary rule, fixed before evaluating correlations: use first frame TP01 and the central half of the observed first-coordinate extent (x). Sensitivity: all archived 60 timepoints and independently each x/y/z coordinate, central 25/50/75% of extent. These are coordinate slabs of a curved closed tissue surface, not equal-area or equal-physical-size planar crops. The full archived network is the reference, not unobserved whole-tissue ground truth.
- Compare symmetric Pearson correlations across the **identical** within-slab edge list using full deposited degrees and degrees recomputed after cutting. Recover the full degree by including only one-hop out-of-slab neighbours; evaluate the guard as a different, restricted edge subset. Every frame and setting remains visible, including downward shifts and non-reversals. Timepoints are dependent repeated views of the same biological specimen, so there is no specimen-level inference or significance test.

## Reproduce

```sh
python -m pip install -r studies/023-annotated-embryo-context/requirements.txt
python studies/023-annotated-embryo-context/analyze.py --cache /path/to/private/cache
python studies/023-annotated-embryo-context/plot.py
(cd studies/023-annotated-embryo-context && python -m unittest -v)
```

Input files are about 76 MB in total; `--offline` uses the previously verified cache. [Results](RESULTS.md) and [all 540 aggregate rows](results/audit.csv) are included; no input images or raw tables are committed.
