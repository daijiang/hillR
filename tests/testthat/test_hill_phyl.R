context("testing phylogenetic diversity")
dummy = FD::dummy
n = ncol(dummy$abun)
set.seed(20251126)
tree = ape::rtree(n, tip.label = paste0("sp", 1:n))

# Independent reference implementation of Chao et al. (2010) qPD(T) for one site,
# using the full tree as the reference: abundance of each branch is the sum of
# the relative abundances of its descendant tips (accumulated in postorder).
ref_phylo_pd = function(x, tree, q) {
  tree = ape::reorder.phylo(tree, "postorder")
  ntip = ape::Ntip(tree)
  node_abun = numeric(ntip + tree$Nnode)
  node_abun[seq_len(ntip)] = x[tree$tip.label] / sum(x)
  for (k in seq_len(nrow(tree$edge))) {
    node_abun[tree$edge[k, 1]] = node_abun[tree$edge[k, 1]] + node_abun[tree$edge[k, 2]]
  }
  a = node_abun[tree$edge[, 2]]
  L = tree$edge.length[a > 0]
  a = a[a > 0]
  TT = sum(L * a)
  if (q == 1) exp(-sum(L * (a / TT) * log(a / TT))) else sum(L * (a / TT)^q)^(1 / (1 - q))
}

test_that("PD of each site", {
  a = hillR::hill_phylo(comm = dummy$abun, tree, q = 0)
  expect_length(a, nrow(dummy$abun))
  expect_named(a, rownames(dummy$abun))
  expect_true(all(is.finite(a)))
})

toy_tree = ape::read.tree(text = "((A:1,B:1):2,C:3);")
toy_comm = matrix(c(1, 1, 0,
                    1, 0, 1,
                    0, 0, 5), nrow = 3, byrow = TRUE,
                  dimnames = list(c("s1", "s2", "s3"), c("A", "B", "C")))

test_that("hill_phylo matches hand calculation on a toy tree (shared reference tree)", {
  # s1: A, B (0.5 each) -> branches A(1), B(1) at 0.5, stem AB(2) at 1; T = 3
  # q = 0: 1 + 1 + 2 = 4; q = 2: 1 / (2 * 1 * (0.5/3)^2 + 2 * (1/3)^2) = 3.6
  # s3: C only -> one lineage of length 3, so PD = 3 for any q
  expect_equal(unname(hillR::hill_phylo(toy_comm, toy_tree, q = 0)[c("s1", "s3")]), c(4, 3))
  expect_equal(unname(hillR::hill_phylo(toy_comm, toy_tree, q = 2)[c("s1", "s3")]), c(3.6, 3))
  expect_equal(unname(hillR::hill_phylo(toy_comm, toy_tree, q = 1)["s3"]), 3)
})

test_that("hill_phylo matches an independent implementation (shared reference tree)", {
  for (q in c(0, 0.5, 1, 2, 3)) {
    a = hillR::hill_phylo(dummy$abun, tree, q = q)
    b = apply(as.matrix(dummy$abun), 1, ref_phylo_pd, tree = tree, q = q)
    expect_equal(a, b, info = paste("q =", q))
  }
})

test_that("hill_phylo is continuous at q = 1", {
  expect_equal(hillR::hill_phylo(dummy$abun, tree, q = 1),
               hillR::hill_phylo(dummy$abun, tree, q = 1 - 1e-7), tolerance = 1e-5)
})

test_that("hill_phylo with q = 0 does not depend on rel_then_pool", {
  for (trim in c(FALSE, TRUE)) {
    expect_equal(hillR::hill_phylo(dummy$abun, tree, q = 0, trim_to_site = trim),
                 hillR::hill_phylo(dummy$abun, tree, q = 0, rel_then_pool = FALSE, trim_to_site = trim),
                 info = paste("trim_to_site =", trim))
  }
})

test_that("trim_to_site = TRUE matches analyzing each site on its own", {
  for (q in c(0, 1, 2)) {
    for (rtp in c(TRUE, FALSE)) {
      a = hillR::hill_phylo(dummy$abun, tree, q = q, rel_then_pool = rtp,
                            trim_to_site = TRUE, show_warning = FALSE)
      b = sapply(rownames(dummy$abun), function(s) {
        unname(hillR::hill_phylo(dummy$abun[s, , drop = FALSE], tree, q = q,
                                 rel_then_pool = rtp, show_warning = FALSE))
      })
      expect_equal(a, b, info = paste("q =", q, "rel_then_pool =", rtp))
    }
  }
})

test_that("trim_to_site on the toy tree", {
  a = hillR::hill_phylo(toy_comm, toy_tree, q = 0, trim_to_site = TRUE)
  # s1 measured on (A:1,B:1) only; s3 has a single species -> NA
  expect_equal(unname(a["s1"]), 2)
  expect_true(is.na(a["s3"]))
})

test_that("phylogenetic similarity should be between 0 and 1; q = 0", {
  a = hillR::hill_phylo_parti(comm = dummy$abun, tree, q = 0)
  expect_lte(a$local_similarity, 1)
  expect_gte(a$local_similarity, 0)
  expect_lte(a$region_similarity, 1)
  expect_gte(a$region_similarity, 0)
})

test_that("phylogenetic similarity should be between 0 and 1; q = 1", {
  a = hillR::hill_phylo_parti(comm = dummy$abun, tree, q = 1)
  expect_lte(a$local_similarity, 1)
  expect_gte(a$local_similarity, 0)
  expect_lte(a$region_similarity, 1)
  expect_gte(a$region_similarity, 0)
})

test_that("phylogenetic similarity should be between 0 and 1; q = 2", {
  a = hillR::hill_phylo_parti(comm = dummy$abun, tree, q = 2)
  expect_lte(a$local_similarity, 1)
  expect_gte(a$local_similarity, 0)
  expect_lte(a$region_similarity, 1)
  expect_gte(a$region_similarity, 0)
})

test_that("pairwise similarity", {
  a = hillR::hill_phylo_parti_pairwise(comm = dummy$abun, tree, q = 0, .progress = FALSE)
  expect_equal(nrow(a), choose(nrow(dummy$abun), 2))

  a2 = hillR::hill_phylo_parti_pairwise(comm = dummy$abun, tree, q = 1, .progress = FALSE)
  expect_equal(nrow(a2), choose(nrow(dummy$abun), 2))
})

test_that("when N = 2, hill_phylo_parti equals Sorensen", {
  toy.comm = matrix(nrow = 2, ncol = 6)
  rownames(toy.comm) = c("A","B")
  colnames(toy.comm) = c("sp1","sp2","sp3","sp4","sp5","sp6")
  toy.comm[1,] = c(1,1,1,0,0,0)
  toy.comm[2,] = c(0,0,1,1,1,1)

  toy.tree = ape::read.tree(text="(((sp1:1,sp2:1):5,(sp3:3,sp4:3):3):2,(sp5:7,sp6:7):1);")

  skip_if_not_installed("betapart")

  toy.phylobetamulti = betapart::phylo.beta.multi(toy.comm, toy.tree, index.family = "sor")
  toy.phylobetamulti2 = betapart::phylo.beta.multi(toy.comm, toy.tree, index.family = "jac")
  toy.hill = hillR::hill_phylo_parti(toy.comm, toy.tree)
  # local_similarity equals with phylo Sorensen
  expect_equal(1 - toy.phylobetamulti$phylo.beta.SOR, toy.hill$local_similarity)
  # regional_similarity equals with phylo Jaccard (1 - UniFrac)
  expect_equal(1 - toy.phylobetamulti2$phylo.beta.JAC, toy.hill$region_similarity)
})

test_that("hill_phylo keeps empty sites as NA", {
  m = as.matrix(dummy$abun)
  m[3, ] = 0
  expect_warning(a <- hill_phylo(m, tree, q = 1), "do not have any species")
  expect_length(a, nrow(m))
  expect_true(is.na(a[3]))
  expect_equal(a[-3], hill_phylo(dummy$abun[-3, ], tree, q = 1))
  dt = suppressWarnings(hill_phylo(m, tree, q = 1, return_dt = TRUE))
  expect_equal(dim(dt), c(2, nrow(m)))
  expect_true(all(is.na(dt[, 3])))
})

test_that("`base` is deprecated and does not change phylogenetic results", {
  expect_warning(a <- hill_phylo(dummy$abun, tree, q = 1, base = 2), "deprecated")
  expect_equal(a, hill_phylo(dummy$abun, tree, q = 1))
  expect_warning(b <- hill_phylo_parti(dummy$abun, tree, q = 1, base = 2), "deprecated")
  expect_equal(b, hill_phylo_parti(dummy$abun, tree, q = 1))
})

test_that("hill_phylo_parti applies rel_then_pool also when check_data = FALSE", {
  cm = as.matrix(dummy$abun)[, tree$tip.label]
  for (rtp in c(TRUE, FALSE)) {
    expect_equal(hill_phylo_parti(cm, tree, q = 1, rel_then_pool = rtp, check_data = FALSE),
                 hill_phylo_parti(cm, tree, q = 1, rel_then_pool = rtp))
  }
})

test_that("hill_phylo_parti_pairwise equals hill_phylo_parti on each pair", {
  for (q in c(0, 1, 2)) {
    for (rtp in c(TRUE, FALSE)) {
      pw = hill_phylo_parti_pairwise(dummy$abun, tree, q = q, rel_then_pool = rtp, .progress = FALSE)
      expect_equal(nrow(pw), choose(nrow(dummy$abun), 2))
      ref = do.call(rbind, lapply(seq_len(nrow(pw)), function(k) {
        hill_phylo_parti(dummy$abun[c(pw$site1[k], pw$site2[k]), ], tree, q = q,
                         rel_then_pool = rtp, show_warning = FALSE)
      }))
      cols = c("PD_gamma", "PD_alpha", "PD_beta", "local_similarity", "region_similarity")
      expect_equal(as.data.frame(pw)[, cols], ref[, cols], info = paste("q =", q, "rel_then_pool =", rtp))
    }
  }
})

test_that("hill_phylo_parti_pairwise honours rel_then_pool", {
  a = hill_phylo_parti_pairwise(dummy$abun, tree, q = 1, .progress = FALSE)
  b = hill_phylo_parti_pairwise(dummy$abun, tree, q = 1, rel_then_pool = FALSE, .progress = FALSE)
  expect_false(isTRUE(all.equal(a$PD_beta, b$PD_beta)))
})

# Run `expr` with hill_phylo() processing one site per chunk.
withr_local_chunk = function(cells, expr) {
  old = options(hillR.chunk_cells = cells)
  on.exit(options(old))
  expr
}

test_that("hill_phylo gives the same results when sites are processed in chunks", {
  for (q in c(0, 1, 2)) {
    for (trim in c(FALSE, TRUE)) {
      a = hill_phylo(dummy$abun, tree, q = q, trim_to_site = trim, return_dt = TRUE)
      b = withr_local_chunk(1, hill_phylo(dummy$abun, tree, q = q, trim_to_site = trim, return_dt = TRUE))
      expect_equal(a, b, info = paste("q =", q, "trim_to_site =", trim))
    }
  }
})

test_that("hill_phylo handles zero-length branches", {
  t0 = tree
  t0$edge.length[c(1, 3, 5)] = 0
  for (q in c(0, 1, 2)) {
    expect_equal(hill_phylo(dummy$abun, t0, q = q),
                 apply(as.matrix(dummy$abun), 1, ref_phylo_pd, tree = t0, q = q), info = paste("q =", q))
  }
  # all branch lengths 0: PD is 0 for q = 0 (total branch length), undefined for q > 0
  t0$edge.length[] = 0
  expect_equal(unname(hill_phylo(dummy$abun, t0, q = 0)), rep(0, nrow(dummy$abun)))
  expect_true(all(is.na(hill_phylo(dummy$abun, t0, q = 1))))
})
