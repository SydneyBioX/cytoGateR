# Changelog

## cytoGateR 0.99.1

### Breaking changes

- [`run_tree_gating()`](https://sydneybiox.github.io/cytoGateR/reference/run_tree_gating.md)
  now uses BiocParallel for parallel tree building. The `workers`
  argument is replaced by `BPPARAM`, for example
  `BPPARAM = BiocParallel::MulticoreParam(4)`. The future and furrr
  dependencies are removed.
- [`train_custom_randomforest()`](https://sydneybiox.github.io/cytoGateR/reference/train_custom_randomforest.md),
  [`train_custom_knn()`](https://sydneybiox.github.io/cytoGateR/reference/train_custom_knn.md)
  and
  [`train_custom_dl()`](https://sydneybiox.github.io/cytoGateR/reference/train_custom_dl.md)
  no longer have a `seed` argument. Call
  [`set.seed()`](https://rdrr.io/r/base/Random.html) before these
  functions for reproducible results.

### Other changes

- Functions that run in parallel
  ([`run_tree_gating()`](https://sydneybiox.github.io/cytoGateR/reference/run_tree_gating.md),
  [`train_custom_knn()`](https://sydneybiox.github.io/cytoGateR/reference/train_custom_knn.md)
  and
  [`predict_hierarchical_knn_recursive()`](https://sydneybiox.github.io/cytoGateR/reference/predict_hierarchical_knn_recursive.md))
  now give reproducible results after
  [`set.seed()`](https://rdrr.io/r/base/Random.html) with any
  BiocParallel backend, and the same result for serial and parallel
  backends. Results of
  [`run_tree_gating()`](https://sydneybiox.github.io/cytoGateR/reference/run_tree_gating.md)
  may differ slightly from earlier versions on datasets with more than
  2,000 cells.
- [`predict_hierarchical_knn_recursive()`](https://sydneybiox.github.io/cytoGateR/reference/predict_hierarchical_knn_recursive.md)
  now documents its return value.
- The `cytoGateR_example` dataset is smaller (values rounded to three
  decimals); its cells and columns are unchanged.
- Removed the Basic Pipeline vignette, which depended on a large
  external download.
- Added the website article “Speeding up large analyses”.

## cytoGateR 0.99.0

- Initial Bioconductor submission.
- Marker-aware tree gating
  ([`run_tree_gating()`](https://sydneybiox.github.io/cytoGateR/reference/run_tree_gating.md))
  and soft gating
  ([`run_soft_gating()`](https://sydneybiox.github.io/cytoGateR/reference/run_soft_gating.md))
  for `SpatialExperiment` and `SummarizedExperiment` objects.
- Selection of high-confidence reference cells with
  [`apply_cutoff_labels()`](https://sydneybiox.github.io/cytoGateR/reference/apply_cutoff_labels.md).
- Supervised prediction of remaining cells with weighted kNN, random
  forest, hierarchical kNN and optional torch-based deep learning.
- Annotation uncertainty and spatial-prior labels with
  [`calculate_uncertainty()`](https://sydneybiox.github.io/cytoGateR/reference/calculate_uncertainty.md)
  and
  [`calculate_spatial_prior_labels()`](https://sydneybiox.github.io/cytoGateR/reference/calculate_spatial_prior_labels.md).
- Visualisation of gating trees, marker distributions, probabilities and
  labels.
