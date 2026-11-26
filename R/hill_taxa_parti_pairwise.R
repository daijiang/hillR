#' Pairwise comparisons for all sites
#'
#' Calculate pairwise taxonomic gamma, alpha, and beta diversity for communities, as
#' well as site similarity. It is based on \code{\link{hill_taxa_parti}}.
#' If comm has >2 sites, this function will give results for all pairwise comparisons.
#'
#' @inheritParams hill_taxa
#' @inheritParams hill_taxa_parti
#' @param output output type: data.frame (default) or matrix. If matrix, then this function will return a list of matrices.
#' @param pairs full or unique (default). Do you want to compare all possible pairs (i.e. n^2) or just unique pairs (i.e. \code{choose(n, 2))}?
#' @param .progress Whether to show progress bar. Default is `TRUE`.
#' @param ... Not used, except for the deprecated \code{base} argument.
#' @export
#' @return A data frame (tibble) with results for all pairwise comparisons, or a list of matrices
#'   if \code{output = "matrix"}. Sites without any species are removed first. With \code{pairs = "full"},
#'   the diagonal compares each site with itself (beta diversity and similarities of 1).
#' @references Chao, Anne, Chun-Huo Chiu, and Lou Jost. Unifying Species Diversity, Phylogenetic Diversity, Functional Diversity, and Related Similarity and Differentiation Measures Through Hill Numbers. Annual Review of Ecology, Evolution, and Systematics 45, no. 1 (2014): 297–324. <doi:10.1146/annurev-ecolsys-120213-091540>.
#'
#' Jost, Lou. Entropy and diversity. Oikos 113, no. 2 (2006): 363-375. <doi:10.1111/j.2006.0030-1299.14714.x>.
#' @seealso \code{\link{hill_taxa_parti}}
#' @examples
#' \dontrun{
#' dummy = FD::dummy
#' hill_taxa_parti_pairwise(comm = dummy$abun, q = 0)
#' hill_taxa_parti_pairwise(comm = dummy$abun, q = 0, output = 'matrix')
#' hill_taxa_parti_pairwise(comm = dummy$abun, q = 1)
#' hill_taxa_parti_pairwise(comm = dummy$abun, q = 0.9999999)
#' hill_taxa_parti_pairwise(comm = dummy$abun, q = 0.9999999, rel_then_pool = FALSE)
#' hill_taxa_parti_pairwise(comm = dummy$abun, q = 1, rel_then_pool = FALSE)
#' hill_taxa_parti_pairwise(comm = dummy$abun, q = 2)
#' hill_taxa_parti_pairwise(comm = dummy$abun, q = 3)
#' }
hill_taxa_parti_pairwise <- function(comm, q = 0, rel_then_pool = TRUE,
                                     output = c("data.frame", "matrix"),
                                     pairs = c("unique", "full"),
                                     .progress = TRUE,
                                     show_warning = TRUE, ...) {
  warn_base_dots(...)
  comm <- as_comm_matrix(comm)
  if (any(comm < 0))
    stop("Negative value in comm data")
  if (any(colSums(comm) == 0) & show_warning)
    warning("Some species in comm data were not observed in any site,\n delete them...")
  if (any(rowSums(comm) == 0) & show_warning)
    warning("Some sites in comm data do not have any species,\n delete them...")

  output <- match.arg(output)
  pairs <- match.arg(pairs)
  sites <- site_names(comm)
  keep <- rowSums(comm) != 0
  comm <- comm[keep, colSums(comm) != 0, drop = FALSE]
  sites <- sites[keep]
  nsite <- nrow(comm)
  if (nsite < 2) stop("Need at least 2 sites with species for pairwise comparisons")

  # Each pair is hill_taxa_parti() with N = 2, written so that site i is compared
  # with all sites j >= i at once.
  A <- if (rel_then_pool) comm / rowSums(comm) else comm
  tot <- rowSums(A)
  rich <- rowSums(A > 0)
  sum_xlogx <- rowSums(xlogx(A))
  sum_pow <- if (q != 0 && q != 1) rowSums(pow0(A, q)) else NULL

  gamma_pair <- alpha_pair <- beta_pair <- local_simi <- region_simi <- matrix(NA_real_, nsite, nsite)
  progbar <- pairwise_progress(.progress, nsite)
  for (i in seq_len(nsite)) {
    if (!is.null(progbar)) utils::setTxtProgressBar(progbar, i)
    J <- i:nsite
    TT <- tot[i] + tot[J]                                  # pooled total of each pair
    G <- sweep(A[J, , drop = FALSE], 2, A[i, ], "+") / TT  # pooled relative abundance
    if (q == 0) {
      gamma <- rowSums(G > 0)
      alpha <- (rich[i] + rich[J]) / 2
    } else if (q == 1) {
      gamma <- exp(-rowSums(xlogx(G)))
      alpha <- exp(-((sum_xlogx[i] + sum_xlogx[J]) / TT - log(TT))) / 2
    } else {
      gamma <- rowSums(pow0(G, q))^(1 / (1 - q))
      alpha <- (TT^(-q) * (sum_pow[i] + sum_pow[J]))^(1 / (1 - q)) / 2
    }
    beta <- gamma / alpha
    if (q == 1) {
      if (rel_then_pool) {
        local <- (log(2) - log(gamma) + log(alpha)) / log(2)
      } else {
        local <- (log(alpha) - log(gamma) - xlogx(tot[i] / TT) - xlogx(tot[J] / TT)) / log(2)
      }
      region <- local
    } else {
      local <- (2^(1 - q) - beta^(1 - q)) / (2^(1 - q) - 1)
      region <- ((1 / beta)^(1 - q) - (1 / 2)^(1 - q)) / (1 - (1 / 2)^(1 - q))
    }
    gamma_pair[i, J] <- gamma_pair[J, i] <- gamma
    alpha_pair[i, J] <- alpha_pair[J, i] <- alpha
    beta_pair[i, J] <- beta_pair[J, i] <- beta
    local_simi[i, J] <- local_simi[J, i] <- local
    region_simi[i, J] <- region_simi[J, i] <- region
  }
  if (!is.null(progbar)) close(progbar)

  pairwise_output(list(gamma_pair, alpha_pair, beta_pair, local_simi, region_simi),
                  q = q, prefix = "TD", sites = sites, output = output, pairs = pairs)
}
