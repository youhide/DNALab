# 009 · Animal epithelial contact networks from binary masks

**Question:** In a different, independently published animal tissue dataset, does the local neighbour-count distribution remain similar under reasonable digital contact and boundary definitions?

![Image-level sensitivity](figures/contact-sensitivity.svg)

This study reconstructs adjacency from 31 deposited binary segmentations of ordinary fruit fly wing epithelium: 15 larval wing images (`dWL`) and 16 prepupal wing images (`dWP`). These are **image counts, not established counts of independent organisms**. We do not include perturbation samples, clinical samples, or synthetic tessellations in the archive.

## Source provenance

- Vicente-Munuera et al. (2020; online 2019), [EpiGraph: an open-source platform to quantify epithelial organization](https://doi.org/10.1093/bioinformatics/btz683), open-access article under CC BY 4.0. Its [author source repository](https://github.com/ComplexOrganizationOfLivingMatter/Epigraph) distributes `DatasetOfImages.zip` at exact commit `13e8a4eca973d7905016d77fd188dd7d36519713`; SHA-256 `1b2346f067b43155633f13a8b1a6beba3e7deb309f58907239b58503df333f2e`.
- The corresponding primary measurements are described by Sánchez-Gutiérrez et al. (2016), [Fundamental physical cellular constraints drive self-organization of tissues](https://doi.org/10.15252/embj.201592374), Methods: 15 larval and 16 prepupal wing images among other groups. The archive matches these two group counts exactly. These datasets are independent of the measurements in [007](../007-tissue-topology/) but reuse published segmentation masks, not new biological samples collected by DNALab.
- EpiGraph's code repository is GPLv3. The binary image archive does not display a separate dataset license notice. The original BMPs and original upstream code stay in cache, are not redistributed here, and retain their original rights. Published outputs are new factual numerical summaries and original data plots. All source attribution is retained.

## Method

1. Validate exact archive SHA-256, expected filenames and binary RGB/grayscale values. Read only the specified BMP members without extracting to disk or executing upstream code. Log SHA-256 for each image member.
2. Label black pixels using 4-connectivity; the white network is the segmented boundary. Connected black regions are candidate labels, not proof of distinct biological cells.
3. Allocate white pixels to their nearest labelled black pixel (Euclidean distance transform; tie behavior determined by the pinned SciPy implementation). Count shared horizontal/vertical pixel faces. This approximates an interface in the supplied segmentation, not a direct physical measurement of membrane contact.
4. Exclude labels touching the outer image edge (before or after allocation) and tiny components below ten black pixels. Exclude their neighbours under a one-pixel contact rule (depth 1), then one more layer for sensitivity (depth 2). Use this same interior selection while varying minimum inferred interface length of 1, 3 and 5 pixel faces. Count degree against the original candidate-label graph for each threshold, not just within the retained-node induced subgraph.
5. Report per-image distributions, equal-image means and between-image SD/range. Do **not** interpret between-image SD as organism-level uncertainty; repeat imaging or multiple fields per specimen cannot be excluded with available metadata. No cell-level hypothesis test, biological stage effect, or pooled plant–animal significance test is conducted.

![Real mask-derived degree distributions](figures/degree-distributions.svg)

![Data-point centroid maps](figures/centroid-maps.svg)

These newly generated centroid plots show labelled pixel-region centers. They are numerical data maps, not microscopy photographs or reconstructions of cell biology.

## Reproduce

From repository root with Python 3.12 and `requirements.txt`:

```sh
python studies/009-animal-epithelial-adjacency/analyze.py
(cd studies/009-animal-epithelial-adjacency && python -m unittest -v)
```

Use `--offline` after downloading the verified 45 MB archive. See [RESULTS.md](RESULTS.md) and [results/](results/). The analysis is computational only; no medical or therapeutic conclusion follows.
