## Resubmission

This is a resubmission. Version 0.6.0 was cancelled because the reverse
dependency phylospatial failed its tests with it. The cause was a change in
`hill_phylo()` in 0.6.0 that dropped, for each site, the branches between the
root of the phylogeny and the most recent common ancestor of the site's
species. This version restores the results of hillR 0.5.2 (the current CRAN
version) by default; the 0.6.0 behaviour is now optional
(`trim_to_site = TRUE`). phylospatial's tests pass again.

This version also fixes several bugs, speeds up computations considerably, and
removes plyr, geiger and ade4 from Imports (see NEWS.md).

## Test environments

* local macOS 27 (aarch64), R 4.6.0
* GitHub Actions:
  - macOS (latest), R 4.6.2
  - Windows (latest), R 4.6.2
  - Ubuntu (latest), R-devel (4.7.0), R 4.6.2 and R 4.5.3

## R CMD check results

0 errors | 0 warnings | 0 notes

## Reverse dependencies

There are two reverse dependencies, chemodiv (0.3.1) and phylospatial (1.7.0).
Both pass R CMD check with this version.
