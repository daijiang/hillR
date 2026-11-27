dummy = FD::dummy
n = ncol(dummy$abun)
set.seed(11)
tree = ape::rtree(n, tip.label = colnames(dummy$abun))

test_that("all functions stop with the same message when comm has NA", {
  m = as.matrix(dummy$abun)
  m[1, 3] = NA
  calls = list(
    hill_taxa = function() hill_taxa(m, q = 1),
    hill_taxa_vector = function() hill_taxa(m[1, ], q = 1),
    hill_taxa_parti = function() hill_taxa_parti(m, q = 1),
    hill_taxa_parti_pairwise = function() hill_taxa_parti_pairwise(m, q = 1, .progress = FALSE),
    hill_func = function() hill_func(m, dummy$trait, q = 1),
    hill_func_parti = function() hill_func_parti(m, dummy$trait, q = 1),
    hill_func_parti_pairwise = function() hill_func_parti_pairwise(m, dummy$trait, q = 1, .progress = FALSE),
    hill_phylo = function() hill_phylo(m, tree, q = 1),
    hill_phylo_parti = function() hill_phylo_parti(m, tree, q = 1),
    hill_phylo_parti_pairwise = function() hill_phylo_parti_pairwise(m, tree, q = 1, .progress = FALSE)
  )
  for (f in names(calls)) {
    expect_error(calls[[f]](), "missing values \\(NA\\)", info = f)
  }
})

test_that("comm with infinite values is an error", {
  m = as.matrix(dummy$abun)
  m[1, 3] = Inf
  expect_error(hill_taxa(m, q = 1), "infinite")
  expect_error(hill_phylo(m, tree, q = 1), "infinite")
})

test_that("negative values are an error in all functions", {
  m = as.matrix(dummy$abun)
  m[1, 3] = -1
  expect_error(hill_taxa(m, q = 1), "Negative")
  expect_error(hill_taxa_parti(m, q = 1), "Negative")
  expect_error(hill_func(m, dummy$trait, q = 1), "Negative")
  expect_error(hill_phylo(m, tree, q = 1), "Negative")
})
