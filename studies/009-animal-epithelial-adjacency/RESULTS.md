# Results · sensitivity of inferred neighbourhood distributions

![Contact and edge sensitivity](figures/contact-sensitivity.svg)

Under the primary 3-pixel inferred contact criterion and depth-1 border exclusion:

| Image group | Images | Retained labels | Equal-image six-neighbour fraction | Between-image SD |
|:--|--:|--:|--:|--:|
| Larval wing | 15 | 9,066 | 43.97% | 2.29 pp |
| Prepupal wing | 16 | 6,871 | 48.21% | 3.91 pp |

Among the six combinations of 1/3/5-pixel inferred contact lengths and one/two excluded boundary layers, the equal-image six-neighbour fraction ranges from 43.09–44.30% for larval and 47.52–48.21% for prepupal images. The primary distributions across individual images overlap (larval 39.98–47.82%, prepupal 42.39–57.77%). This is a descriptive difference between available sets of images, not a formal stage effect. Both groups peak at six neighbours in their equal-image mean distributions.

![Degree distributions](figures/degree-distributions.svg)

The central larval fraction is consistent with the separately published polygon counts in 007, while the Arabidopsis pavement-cell sample in 008 had a substantially lower six-neighbour fraction. These are comparisons of static local graph descriptors. The original segmentation methods, measurement units, developmental tissues and identification of true geometrical contacts differ; none of the data establishes a species-wide difference or causal mechanism.

Our independent digital contact algorithm is not a certified biological segmentation method. Residual short contacts may arise from nearest-label tie assignments near multiway junctions, and any border restriction may preferentially remove particular tissue regions. The sensitivity analysis checks changes in our digital definitions, not errors in the original segmented masks.

## Next question

Local degree histograms do not determine the adjacency graph. We can compare higher-order graph measures with degree-preserving randomized networks while recognizing that unrestricted random rewiring destroys geometric locality. That distinction is an abstract topological baseline, not evidence about molecular or disease processes.
