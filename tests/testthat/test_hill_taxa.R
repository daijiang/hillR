context("comparing taxa diversity")
dummy = FD::dummy

test_that("vegetarian package vs hillR, taxa alpha diversity, q = 0", {

  skip_if_not_installed("vegetarian")

  a = apply(dummy$abun, 1, vegetarian::d, lev = "alpha", q = 0)
  b = hillR::hill_taxa(dummy$abun, q = 0)
  expect_equal(a, b)
})

test_that("vegetarian package vs hillR, taxa alpha diversity, q = 0.9999", {

  skip_if_not_installed("vegetarian")

  a = apply(dummy$abun, 1, vegetarian::d, lev = "alpha", q = 0.9999)
  b = hillR::hill_taxa(dummy$abun, q = 0.9999)
  expect_equal(a, b)
})

test_that("vegetarian package vs hillR, taxa alpha diversity, q = 1", {

  skip_if_not_installed("vegetarian")

  a = apply(dummy$abun, 1, vegetarian::d, lev = "alpha", q = 1)
  b = hillR::hill_taxa(dummy$abun, q = 1)
  expect_equal(a, b)
})

test_that("vegetarian package vs hillR, taxa alpha diversity, q = 2", {

  skip_if_not_installed("vegetarian")

  a = apply(dummy$abun, 1, vegetarian::d, lev = "alpha", q = 2)
  b = hillR::hill_taxa(dummy$abun, q = 2)
  expect_equal(a, b)
})

test_that("vegetarian package vs hillR, taxa beta diversity, q = 0", {

  skip_if_not_installed("vegetarian")

  a = vegetarian::d(dummy$abun, lev = "beta", q = 0)
  b = hillR::hill_taxa_parti(dummy$abun, q = 0)
  expect_equal(a, b$TD_beta)

  a2 = vegetarian::M.homog(dummy$abun, q = 0)
  expect_equal(a2, b$M_homog)

  a3 = vegetarian::similarity(dummy$abun, q = 0)
  expect_equal(a3, b$local_similarity)
})

test_that("vegetarian package vs hillR, taxa beta diversity, q = 0.9999", {

  skip_if_not_installed("vegetarian")

  a = vegetarian::d(dummy$abun, lev = "beta", q = 0.9999)
  b = hillR::hill_taxa_parti(dummy$abun, q = 0.9999)
  expect_equal(a, b$TD_beta)

  a2 = vegetarian::M.homog(dummy$abun, q = 0.9999)
  expect_equal(a2, b$M_homog)

  a3 = vegetarian::similarity(dummy$abun, q = 0.9999)
  expect_equal(a3, b$local_similarity)
})

test_that("vegetarian package vs hillR, taxa beta diversity, q = 1", {

  skip_if_not_installed("vegetarian")

  a = vegetarian::d(dummy$abun, lev = "beta", q = 1)
  b = hillR::hill_taxa_parti(dummy$abun, q = 1)
  expect_equal(a, b$TD_beta)

  a2 = vegetarian::M.homog(dummy$abun, q = 1)
  expect_equal(a2, b$M_homog)

  a3 = vegetarian::similarity(dummy$abun, q = 1)
  expect_equal(a3, b$local_similarity)
})

test_that("vegetarian package vs hillR, taxa beta diversity, q = 2", {

  skip_if_not_installed("vegetarian")

  a = vegetarian::d(dummy$abun, lev = "beta", q = 2)
  b = hillR::hill_taxa_parti(dummy$abun, q = 2)
  expect_equal(a, b$TD_beta)

  a2 = vegetarian::M.homog(dummy$abun, q = 2)
  expect_equal(a2, b$M_homog)

  a3 = vegetarian::similarity(dummy$abun, q = 2)
  expect_equal(a3, b$local_similarity)
})

test_that("vegetarian package vs hillR, taxa beta diversity, q = 2, two sites", {

  skip_if_not_installed("vegetarian")

  a = vegetarian::d(dummy$abun[1:2,], lev = "beta", q = 2)
  b = hillR::hill_taxa_parti(dummy$abun[1:2,], q = 2)
  expect_equal(a, b$TD_beta)

  a2 = vegetarian::M.homog(dummy$abun[1:2,], q = 2)
  expect_equal(a2, b$M_homog)

  a3 = vegetarian::similarity(dummy$abun[1:2,], q = 2)
  expect_equal(a3, b$local_similarity)
})

test_that("taxanomic similarity should be between 0 and 1; q = 0", {
  a = hillR::hill_taxa_parti(comm = dummy$abun, q = 0)
  expect_lte(a$local_similarity, 1)
  expect_gte(a$local_similarity, 0)
  expect_lte(a$region_similarity, 1)
  expect_gte(a$region_similarity, 0)
})

test_that("taxanomic similarity should be between 0 and 1; q = 1", {
  a = hillR::hill_taxa_parti(comm = dummy$abun, q = 1)
  expect_lte(a$local_similarity, 1)
  expect_gte(a$local_similarity, 0)
  expect_lte(a$region_similarity, 1)
  expect_gte(a$region_similarity, 0)
})

test_that("taxanomic similarity should be between 0 and 1; q = 2", {
  a = hillR::hill_taxa_parti(comm = dummy$abun, q = 2)
  expect_lte(a$local_similarity, 1)
  expect_gte(a$local_similarity, 0)
  expect_lte(a$region_similarity, 1)
  expect_gte(a$region_similarity, 0)
})

test_that("pairwise similarity", {
  a = hillR::hill_taxa_parti_pairwise(comm = dummy$abun, q = 0, .progress = FALSE)
  expect_equal(nrow(a), choose(nrow(dummy$abun), 2))

  a2 = hillR::hill_taxa_parti_pairwise(comm = dummy$abun, q = 1, .progress = FALSE)
  expect_equal(nrow(a2), choose(nrow(dummy$abun), 2))
})

test_that("when N = 2, hill_taxa_parti equals Sorensen", {

  skip_if_not_installed("betapart")

  toy.comm = matrix(nrow = 2, ncol = 6)
  rownames(toy.comm) = c("A","B")
  colnames(toy.comm) = c("sp1","sp2","sp3","sp4","sp5","sp6")
  toy.comm[1,] = c(1,1,1,0,0,0)
  toy.comm[2,] = c(0,0,1,1,1,1)

  toy.betamulti = betapart::beta.multi(toy.comm, index.family = "sor")
  toy.betamulti2 = betapart::beta.multi(toy.comm, index.family = "jac")
  toy.hill = hillR::hill_taxa_parti(toy.comm)
  # local_similarity equals with Sorensen
  expect_equal(1 - toy.betamulti$beta.SOR, toy.hill$local_similarity)
  # regional_similarity equals with Jaccard
  expect_equal(1 - toy.betamulti2$beta.JAC, toy.hill$region_similarity)
})

test_that("hill_taxa matches direct formulas", {
  p = dummy$abun / rowSums(dummy$abun)
  expect_equal(hill_taxa(dummy$abun, q = 0), rowSums(dummy$abun > 0))
  expect_equal(hill_taxa(dummy$abun, q = 1), exp(-rowSums(ifelse(p > 0, p * log(p), 0))))
  expect_equal(hill_taxa(dummy$abun, q = 2), 1 / rowSums(p^2))
  expect_equal(hill_taxa(dummy$abun, q = 1), hill_taxa(dummy$abun, q = 1 - 1e-7), tolerance = 1e-5)
})

test_that("hill_taxa: MARGIN = 2 gives the same results, also with an empty site", {
  m = as.matrix(dummy$abun)
  m[3, ] = 0
  for (q in c(0, 1, 2)) {
    a = suppressWarnings(hill_taxa(m, q = q))
    b = suppressWarnings(hill_taxa(t(m), q = q, MARGIN = 2))
    expect_equal(a, b)
    expect_length(b, nrow(m))
  }
})

test_that("hill_taxa returns NA for empty sites, with or without row names", {
  m = as.matrix(dummy$abun)
  m[2, ] = 0
  rownames(m) = NULL
  expect_warning(a <- hill_taxa(m, q = 1), "do not have any species")
  expect_true(is.na(a[2]))
  expect_true(is.na(suppressWarnings(hill_taxa(m, q = 2))[2]))
  expect_equal(hill_taxa(m, q = 0)[2], 0)
  expect_true(is.na(suppressWarnings(hill_taxa(rep(0, 5), q = 1))))
})

test_that("hill_taxa works on a single site given as a vector or a one-row data frame", {
  x = dummy$abun[1, ]
  expect_equal(hill_taxa(x, q = 2), unname(hill_taxa(dummy$abun, q = 2)[1]))
  expect_equal(hill_taxa(as.data.frame(dummy$abun)[1, ], q = 2), unname(hill_taxa(dummy$abun, q = 2)[1]))
})

test_that("`base` is deprecated and does not change taxonomic results", {
  expect_warning(a <- hill_taxa(dummy$abun, q = 1, base = 2), "deprecated")
  expect_equal(a, hill_taxa(dummy$abun, q = 1))
  expect_warning(b <- hill_taxa_parti(dummy$abun, q = 1, base = 10), "deprecated")
  expect_equal(b, hill_taxa_parti(dummy$abun, q = 1))
  expect_silent(hill_taxa(dummy$abun, q = 1, base = exp(1)))
})

test_that("hill_taxa_parti_pairwise equals hill_taxa_parti on each pair", {
  for (q in c(0, 0.5, 1, 2)) {
    for (rtp in c(TRUE, FALSE)) {
      pw = hill_taxa_parti_pairwise(dummy$abun, q = q, rel_then_pool = rtp, .progress = FALSE)
      expect_equal(nrow(pw), choose(nrow(dummy$abun), 2))
      ref = do.call(rbind, lapply(seq_len(nrow(pw)), function(k) {
        hill_taxa_parti(dummy$abun[c(pw$site1[k], pw$site2[k]), ], q = q,
                        rel_then_pool = rtp, show_warning = FALSE)
      }))
      cols = c("TD_gamma", "TD_alpha", "TD_beta", "local_similarity", "region_similarity")
      expect_equal(as.data.frame(pw)[, cols], ref[, cols], info = paste("q =", q, "rel_then_pool =", rtp))
    }
  }
})

test_that("hill_taxa_parti_pairwise output formats agree", {
  m = hill_taxa_parti_pairwise(dummy$abun, q = 1, output = "matrix", pairs = "full", .progress = FALSE)
  full = hill_taxa_parti_pairwise(dummy$abun, q = 1, pairs = "full", .progress = FALSE)
  uniq = hill_taxa_parti_pairwise(dummy$abun, q = 1, .progress = FALSE)
  expect_equal(nrow(full), nrow(dummy$abun)^2)
  expect_equal(full$TD_beta, as.vector(m$TD_beta))
  expect_equal(uniq$TD_gamma, m$TD_gamma[upper.tri(m$TD_gamma)])
  # diagonal: a site compared with itself
  expect_equal(unname(diag(m$TD_beta)), rep(1, nrow(dummy$abun)))
  expect_equal(unname(diag(m$TD_gamma)), unname(hill_taxa(dummy$abun, q = 1)))
  expect_equal(unname(diag(m$local_similarity)), rep(1, nrow(dummy$abun)))
})

test_that("hill_taxa_parti_pairwise works on a matrix without row names", {
  m = as.matrix(dummy$abun)
  rownames(m) = NULL
  a = hill_taxa_parti_pairwise(m, q = 0, .progress = FALSE)
  expect_equal(nrow(a), choose(nrow(m), 2))
  expect_equal(a$site1[1], "1")
})
