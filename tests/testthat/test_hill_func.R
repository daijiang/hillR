dummy = FD::dummy

test_that("FDis, FD vs hillR", {
  a = hillR::hill_func(comm = dummy$abun, traits = dummy$trait, q = 0)
  b = FD::fdisp(FD::gowdis(dummy$trait), dummy$abun)$FDis
  expect_equal(a["FDis", ], b)
})

test_that("functional similarity should be between 0 and 1; q = 0", {
  a = hillR::hill_func_parti(comm = dummy$abun, traits = dummy$trait, q = 0)
  expect_lte(a$local_similarity, 1)
  expect_gte(a$local_similarity, 0)
  expect_lte(a$region_similarity, 1)
  expect_gte(a$region_similarity, 0)
})

test_that("functional similarity should be between 0 and 1; q = 1", {
  a = hillR::hill_func_parti(comm = dummy$abun, traits = dummy$trait, q = 1)
  expect_lte(a$local_similarity, 1)
  expect_gte(a$local_similarity, 0)
  expect_lte(a$region_similarity, 1)
  expect_gte(a$region_similarity, 0)
})

test_that("functional similarity should be between 0 and 1; q = 2", {
  a = hillR::hill_func_parti(comm = dummy$abun, traits = dummy$trait, q = 2)
  expect_lte(a$local_similarity, 1)
  expect_gte(a$local_similarity, 0)
  expect_lte(a$region_similarity, 1)
  expect_gte(a$region_similarity, 0)
})

test_that("pairwise similarity", {
  a = hillR::hill_func_parti_pairwise(comm = dummy$abun, traits = dummy$trait, q = 0, .progress = FALSE)
  expect_equal(nrow(a), choose(nrow(dummy$abun), 2))

  a2 = hillR::hill_func_parti_pairwise(comm = dummy$abun, traits = dummy$trait, q = 1, .progress = FALSE)
  expect_equal(nrow(a2), choose(nrow(dummy$abun), 2))
})

dd = as.matrix(FD::gowdis(dummy$trait))
num_tr = dummy$trait[, c("num1", "num2")]

test_that("hill_func does not depend on the row order of traits", {
  for (q in c(0, 1, 2)) {
    expect_equal(hill_func(dummy$abun, num_tr[8:1, ], q = q, fdis = FALSE),
                 hill_func(dummy$abun, num_tr, q = q, fdis = FALSE), info = paste("q =", q))
  }
})

test_that("hill_func_parti with traits_as_is does not depend on the order of the distance matrix", {
  for (q in c(0, 1, 2)) {
    expect_equal(hill_func_parti(dummy$abun, dd[8:1, 8:1], traits_as_is = TRUE, q = q),
                 hill_func_parti(dummy$abun, dd, traits_as_is = TRUE, q = q), info = paste("q =", q))
  }
})

test_that("traits_as_is accepts both dist objects and matrices", {
  d0 = FD::gowdis(dummy$trait)
  expect_equal(hill_func_parti(dummy$abun, d0, traits_as_is = TRUE, q = 1),
               hill_func_parti(dummy$abun, dd, traits_as_is = TRUE, q = 1))
  expect_equal(hill_func(dummy$abun, dd, traits_as_is = TRUE, q = 1),
               hill_func(dummy$abun, d0, traits_as_is = TRUE, q = 1))
})

test_that("hill_func works with extra species in traits and species never observed", {
  tr_extra = rbind(num_tr, sp9 = c(1, 1))
  expect_equal(hill_func(dummy$abun, tr_extra, q = 1, fdis = FALSE),
               hill_func(dummy$abun, num_tr, q = 1, fdis = FALSE))
  cm0 = dummy$abun
  cm0[, "sp8"] = 0
  expect_warning(a <- hill_func(cm0, dummy$trait, q = 1), "not observed")
  expect_equal(dim(a), c(5, nrow(cm0)))
})

test_that("hill_func is continuous at q = 1 and returns NA for empty sites", {
  expect_equal(hill_func(dummy$abun, dummy$trait, q = 1),
               hill_func(dummy$abun, dummy$trait, q = 1 - 1e-7), tolerance = 1e-5)
  m = dummy$abun
  m[2, ] = 0
  a = suppressWarnings(hill_func(m, dummy$trait, q = 2))
  expect_equal(ncol(a), nrow(m))
  expect_true(all(is.na(a[, 2])))
  expect_equal(a[, -2], suppressWarnings(hill_func(dummy$abun[-2, ], dummy$trait, q = 2)))
})

test_that("hill_func div_by_sp keeps row names", {
  expect_equal(rownames(hill_func(dummy$abun, dummy$trait, q = 2, div_by_sp = TRUE)),
               c("Q", "FDis", "D_q", "MD_q", "FD_q"))
})

test_that("`base` is deprecated and does not change functional results", {
  expect_warning(a <- hill_func(dummy$abun, dummy$trait, q = 1, base = 2), "deprecated")
  expect_equal(a, hill_func(dummy$abun, dummy$trait, q = 1))
  expect_warning(b <- hill_func_parti(dummy$abun, dummy$trait, q = 1, base = 2), "deprecated")
  expect_equal(b, hill_func_parti(dummy$abun, dummy$trait, q = 1))
})

test_that("hill_func_parti removes species with missing traits regardless of show_warning", {
  tr = dummy$trait[, "num1", drop = FALSE]
  tr$num1[3] = NA
  expect_equal(hill_func_parti(dummy$abun, tr, q = 1, show_warning = FALSE),
               suppressWarnings(hill_func_parti(dummy$abun, tr, q = 1)))
})

test_that("hill_func_parti_pairwise equals hill_func_parti on each pair with shared distances", {
  for (q in c(0, 1, 2)) {
    for (rtp in c(TRUE, FALSE)) {
      pw = hill_func_parti_pairwise(dummy$abun, dummy$trait, q = q, rel_then_pool = rtp, .progress = FALSE)
      ref = do.call(rbind, lapply(seq_len(nrow(pw)), function(k) {
        hill_func_parti(dummy$abun[c(pw$site1[k], pw$site2[k]), ], dd, traits_as_is = TRUE, q = q,
                        rel_then_pool = rtp, show_warning = FALSE)
      }))
      cols = c("FD_gamma", "FD_alpha", "FD_beta", "local_similarity", "region_similarity")
      expect_equal(as.data.frame(pw)[, cols], ref[, cols], info = paste("q =", q, "rel_then_pool =", rtp))
    }
  }
})

test_that("hill_func_parti_pairwise works on a matrix without row names", {
  m = as.matrix(dummy$abun)
  rownames(m) = NULL
  expect_equal(nrow(hill_func_parti_pairwise(m, dummy$trait, q = 0, .progress = FALSE)),
               choose(nrow(m), 2))
})

test_that("distances for a single categorical trait equal ade4::dist.binary(method = 2)", {
  skip_if_not_installed("ade4")
  tr = data.frame(f = factor(c("a", "b", "a", "c", "b", "c", "a", "b"), levels = c("a", "b", "c", "d")),
                  row.names = colnames(dummy$abun))
  x.dummy = diag(nlevels(tr$f))[tr$f, , drop = FALSE]
  d_ade4 = ade4::dist.binary(data.frame(x.dummy, row.names = rownames(tr)), method = 2)
  for (q in c(0, 1, 2)) {
    expect_equal(hill_func(dummy$abun, tr, q = q), hill_func(dummy$abun, d_ade4, traits_as_is = TRUE, q = q),
                 info = paste("q =", q))
    expect_equal(hill_func_parti(dummy$abun, tr, q = q),
                 hill_func_parti(dummy$abun, d_ade4, traits_as_is = TRUE, q = q), info = paste("q =", q))
  }
})
