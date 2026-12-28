# Practical recipe · preserve the measurement context

**Goal:** compare degree correlation over a selected spatial region without silently redefining the degree of each endpoint.

Let the full segmented contact graph be \(G\), and region-of-interest labels be \(S\). Define the sampled edges as all edges of \(G\) with both endpoints in \(S\). For each endpoint, compute its degree using **all verified neighbours in the original graph**, not just those in \(S\). Compute correlation on the same sampled edge list. The ROI-restricted degree is a different valid statistic, but should be named and interpreted as such.

## When additional context exists

1. Keep the original label image or contact network and immutable label IDs.
2. Define the ROI before inspecting results; record contact definitions and the inclusion rule.
3. Retain a sufficient halo of labelled neighbours around the ROI, or calculate degrees directly from the verified full graph. One graph-neighbour halo is sufficient for a one-hop degree metric; deeper metrics require their own context.
4. Select edge pairs inside the ROI; calculate endpoint degrees using the halo/full graph, while retaining only ROI edge pairs in the measurement. This exactly preserves the full-degree-on-ROI-edges reference when adjacency is complete.
5. Audit overlap, missing labels and original image boundaries; a halo within already truncated source data cannot recover unseen neighbours.

## When only a cropped image is available

1. Mark every label touching or near the crop boundary as incomplete under an explicitly defined digital neighbour criterion. Include uncertain mask fragments in the exclusion set.
2. Use an interior guard ring to exclude edges whose endpoints may have truncated neighbour lists. Compute endpoint degree **in the entire available crop**, not the new guard-induced graph; the latter repeats the original problem.
3. Only regard an endpoint's degree as complete if every actual neighbour is represented. In an incomplete real segmentation this is an assumption requiring QC, not a mathematical guarantee. Report the retained edge count and sensitivity to a deeper guard.
4. The guard changes the edge sample and therefore the target estimand; it cannot reconstruct the ROI-wide reference exactly without additional information. Do not impute missing tissue or treat an approximate guard result as ground truth.
5. Report original/crop-context results side-by-side where feasible and quantify uncertainty at the specimen level. Avoid interpreting cells, edges or image patches as independent specimens.

## Validation gate for external data

Publish this definition and frozen metric before evaluating previously unseen, appropriately licensed segmentation datasets. Retain source provenance, image/specimen identities where available, exact graph-adjacency validation and all failures or missing cases. Geometry-only simulations and cross-image reanalyses establish numerical properties of the estimator, not how living tissue behaves.
