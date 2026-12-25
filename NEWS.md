# antagonist 1.0.1

## Bug fixes

* **Results can differ from 1.0.0.** The signed KS score in
  `five_rank_method()` is now 0 whenever the up- and down-regulated gene sets
  score in the same direction, as in So et al. 2017. Before, it was 0 only when
  the two scores were exactly equal. Signature ranks can shift, so results made
  with 1.0.0 may not match exactly.
* `aggregate_and_prioritize()` no longer returns nothing when
  `limit.models.to` names a single model.

## New features

* `aggregate_and_prioritize()` has a new option, `iterative.aggregate`
  (default `TRUE`). Set it to `FALSE` to run each model separately without the
  run across all models. It applies when `iterative.tissue = TRUE` and there
  is more than one model.
* The run across models is now always written to the `ALL` folder and covers
  the models in `limit.models.to`, if given. With `iterative.tissue = FALSE`,
  this is the only run.
* New function `plot_tissue_drug_sensitivity_matrix()` plots chosen compounds
  across tissue and cell type models, one figure per GWAS, as rank percentile
  or pseudo z-score. It saves a PDF, a PNG and two CSV files with the plotted
  values.

## Other changes

* `pbapply` and `R.utils` are now required and listed in `DESCRIPTION`.
* August 2025 Drug Repurposing Hub drug and sample annotation files were added
  to `inst/extdata/resources.CDR`. No function uses them yet; the default
  compound annotation is still `TRT_CP.INFO.20200324`.
* The version in `DESCRIPTION` now matches the release. Version 1.0.0 was
  labelled 0.1.0.
