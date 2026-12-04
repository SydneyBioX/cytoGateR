# cytoGateR 0.99.1

## Breaking changes

* `run_tree_gating()` now uses BiocParallel for parallel tree building. The
  `workers` argument is replaced by `BPPARAM`, for example
  `BPPARAM = BiocParallel::MulticoreParam(4)`. The future and furrr
  dependencies are removed.
* `train_custom_randomforest()`, `train_custom_knn()` and `train_custom_dl()`
  no longer have a `seed` argument. Call `set.seed()` before these functions
  for reproducible results.

## Other changes

* Functions that run in parallel (`run_tree_gating()`, `train_custom_knn()`
  and `predict_hierarchical_knn_recursive()`) now give reproducible results
  after `set.seed()` with any BiocParallel backend, and the same result for
  serial and parallel backends. Results of `run_tree_gating()` may differ
  slightly from earlier versions on datasets with more than 2,000 cells.
* `predict_hierarchical_knn_recursive()` now documents its return value.
* The `cytoGateR_example` dataset is smaller (values rounded to three
  decimals); its cells and columns are unchanged.
* Removed the Basic Pipeline vignette, which depended on a large external
  download.
* Added the website article "Speeding up large analyses".

# cytoGateR 0.99.0

* Initial Bioconductor submission.
* Marker-aware tree gating (`run_tree_gating()`) and soft gating
  (`run_soft_gating()`) for `SpatialExperiment` and
  `SummarizedExperiment` objects.
* Selection of high-confidence reference cells with
  `apply_cutoff_labels()`.
* Supervised prediction of remaining cells with weighted kNN, random forest,
  hierarchical kNN and optional torch-based deep learning.
* Annotation uncertainty and spatial-prior labels with
  `calculate_uncertainty()` and `calculate_spatial_prior_labels()`.
* Visualisation of gating trees, marker distributions, probabilities and
  labels.
