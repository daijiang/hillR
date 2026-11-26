# hillR 0.6.1

This release includes the changes made for 0.6.0, which was not released on CRAN.

- `hill_phylo()` once again measures all sites against the same reference tree (the phylogeny of all species in `comm`), so branches between the root and the most recent common ancestor of a site's species are included, following Chao et al. (2010). This restores the results of hillR 0.5.2 and agrees with `adiv::evodiv()` and `phylospatial::ps_diversity()`. The 0.6.0 development version had dropped those branches for each site, which changed results and gave `NA` for sites with a single species.
- New argument `trim_to_site` in `hill_phylo()` (default `FALSE`). Set it to `TRUE` to measure each site on the subtree of its own species, which gives the same result as analyzing that site on its own. Sites with a single species then get `NA`. Unlike the 0.6.0 implementation, this also works with `rel_then_pool = FALSE`.
- `hill_phylo()` now works when `comm` is a matrix with a single site (it was previously collapsed to a vector, giving an error).
- `hill_taxa()` returns `NA` for sites without any species when `q > 0` (previously 1 or `Inf`).
- `hill_phylo()` stops with an informative error if fewer than 2 species remain after cleaning the data.
- The `hill_*()`, `hill_*_parti()` and `hill_*_parti_pairwise()` functions now remove sites without any species (with a warning) in addition to species not observed in any site. This fixes errors in `hill_taxa_parti()` and `hill_func_parti()` when `comm` contains empty sites.

# hillR 0.5.0

- Skip tests that used `vegetarian` package, which was off CRAN.
- `hill_phylo` has an argument `return_dt` now, so that users can decide whether to return the Phylogenetic Hill numbers Dt, default is `FALSE`.

# hillR 0.5.0

- `hill_phylo` set of functions are now much faster after getting rid of `ade4::newick2phylog()`.
- Replaced all `.` in arguments with `_` to standardize styles.
- `hill_phylo_parti_pairwise` now calculate the node/tips by site matrix first to speed things up.
- Added progress bar to all `hill_xxx_parti_pairwise` functions with `.progress` argument, which can be set to `FALSE` to turn it off.

# hillR 0.3.0

- Added a `NEWS.md` file to track changes to the package.
- `hill_func` and `hill_func_parti` no longer standardize distance matrix to have max value of 1 by default.
  + set `stand_dij = TRUE` if want to do so.
- `hill_func_parti` function now reports site **similarity** instead of dissimilarity, to be consistent with the `hill_taxa_parti` functions. Make sure to change your interpretations.
- Added `hill_phylo` functions.
