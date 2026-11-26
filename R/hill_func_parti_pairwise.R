#' Pairwise comparisons for all sites.
#'
#' Calculate pairwise functional gamma, alpha, and beta diversity for communities, as
#'  well as site similarity. It is based on \code{\link{hill_func_parti}}.
#'  If comm has >2 sites, this function will give results for all pairwise comparisons.
#'
#' @inheritParams hill_func_parti
#' @inheritParams hill_taxa_parti_pairwise
#' @param ... additional arguments \code{ord} and \code{stand_dij}, as in \code{hill_func_parti()}.
#' @export
#' @references Chao, Anne, Chun-Huo Chiu, and Lou Jost. Unifying Species Diversity, Phylogenetic Diversity, Functional Diversity, and Related Similarity and Differentiation Measures Through Hill Numbers. Annual Review of Ecology, Evolution, and Systematics 45, no. 1 (2014): 297–324. <doi:10.1146/annurev-ecolsys-120213-091540>.
#'
#' Chiu, Chun-Huo, and Anne Chao. Distance-Based Functional Diversity Measures and Their Decomposition: A Framework Based on Hill Numbers. PLoS ONE 9, no. 7 (July 7, 2014): e100014. <doi:10.1371/journal.pone.0100014>.
#' @return A data frame (tibble) with results for all pairwise comparisons, or a list of matrices
#'   if \code{output = "matrix"}. Distances between species are computed once from all species in
#'   \code{comm} and shared by all pairs, so they match \code{hill_func_parti()} on all sites.
#'   Sites without any species are removed first.
#' @seealso \code{\link{hill_func_parti}}
#' @examples
#' \dontrun{
#' dummy = FD::dummy
#' hill_func_parti_pairwise(comm = dummy$abun, traits = dummy$trait, q = 0)
#' hill_func_parti_pairwise(comm = dummy$abun, traits = dummy$trait, q = 0,
#'                          output = 'matrix')
#' hill_func_parti_pairwise(comm = dummy$abun, traits = dummy$trait, q = 0,
#'                          output = 'matrix', pairs = 'full')
#' hill_func_parti_pairwise(comm = dummy$abun, traits = dummy$trait, q = 1)
#' hill_func_parti_pairwise(comm = dummy$abun, traits = dummy$trait, q = 0.9999)
#' hill_func_parti_pairwise(comm = dummy$abun, traits = dummy$trait, q = 2)
#' hill_func_parti_pairwise(comm = dummy$abun, traits = dummy$trait, q = 3)
#' }
hill_func_parti_pairwise <- function(comm, traits, traits_as_is = FALSE,
                                     q = 0, rel_then_pool = TRUE,
                                     output = c("data.frame", "matrix"),
                                     pairs = c("unique", "full"),
                                     .progress = TRUE, show_warning = TRUE,
                                     ...) {
  warn_base_dots(...)
  dots <- list(...)
  ord <- match.arg(dots$ord, c("podani", "metric"))
  stand_dij <- isTRUE(dots$stand_dij)

  comm <- as_comm_matrix(comm)
  if (any(comm < 0))
    stop("Negative value in comm data")

  if (any(colSums(comm) == 0) & show_warning)
    warning("Some species in comm data were not observed in any site,\n delete them...")

  if (any(rowSums(comm) == 0) & show_warning)
    warning("Some sites in comm data do not have any species,\n delete them...")

  sites <- site_names(comm)
  keep <- rowSums(comm) != 0
  comm <- comm[keep, colSums(comm) != 0, drop = FALSE]
  sites <- sites[keep]

  # one distance matrix for all species, shared by all pairs
  prep <- func_prep(comm, traits, traits_as_is, ord = ord, show_warning = show_warning)
  comm <- prep$comm
  keep <- rowSums(comm) != 0
  comm <- comm[keep, , drop = FALSE]
  sites <- sites[keep]
  dij <- clean_dij(prep$dij, stand_dij)

  output <- match.arg(output)
  pairs <- match.arg(pairs)
  nsite <- nrow(comm)
  if (nsite < 2) stop("Need at least 2 sites with species for pairwise comparisons")

  # Each pair is hill_func_parti() with N = 2, written so that site i is compared
  # with all sites j >= i at once.
  A <- if (rel_then_pool) comm / rowSums(comm) else comm
  tot <- rowSums(A)
  XL <- xlogx(A)
  PQ <- if (q != 0 && q != 1) pow0(A, q) else NULL
  pres <- (A > 0) * 1
  self_pres <- row_quad(pres, dij)  # total distance among species of each site

  gamma_pair <- alpha_pair <- beta_pair <- local_simi <- region_simi <- matrix(NA_real_, nsite, nsite)
  progbar <- pairwise_progress(.progress, nsite)
  for (i in seq_len(nsite)) {
    if (!is.null(progbar)) utils::setTxtProgressBar(progbar, i)
    J <- i:nsite
    TT <- tot[i] + tot[J]                                    # pooled total of each pair
    U <- sweep(A[J, , drop = FALSE], 2, A[i, ], "+")         # pooled abundance
    G <- U / TT                                              # pooled relative abundance
    Qg <- row_quad(G, dij)
    gamma <- func_gamma(G, dij, Qg, q)

    cc <- Qg * TT^2
    if (q == 0) {
      un <- pmax(pres[J, , drop = FALSE], rep(pres[i, ], each = length(J)))  # union of species
      alpha <- (self_pres[i] + self_pres[J] + 2 * row_quad(un, dij)) / 4
    } else if (q == 1) {
      V <- sweep(XL[J, , drop = FALSE], 2, XL[i, ], "+")
      H <- (row_quad(V, dij, U) + row_quad(U, dij, V) - log(cc) * row_quad(U, dij)) / cc
      alpha <- exp(-H) / 4
    } else {
      Sq <- sweep(PQ[J, , drop = FALSE], 2, PQ[i, ], "+")
      alpha <- (cc^(-q) * row_quad(Sq, dij))^(1 / (1 - q)) / 4
    }
    alpha[Qg == 0] <- 1e-05

    beta <- gamma / alpha
    sim <- func_similarity(beta, gamma, alpha, 2, q)
    gamma_pair[i, J] <- gamma_pair[J, i] <- gamma
    alpha_pair[i, J] <- alpha_pair[J, i] <- alpha
    beta_pair[i, J] <- beta_pair[J, i] <- beta
    local_simi[i, J] <- local_simi[J, i] <- sim$local
    region_simi[i, J] <- region_simi[J, i] <- sim$region
  }
  if (!is.null(progbar)) close(progbar)

  pairwise_output(list(gamma_pair, alpha_pair, beta_pair, local_simi, region_simi),
                  q = q, prefix = "FD", sites = sites, output = output, pairs = pairs)
}
