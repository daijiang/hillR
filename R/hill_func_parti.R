#' Decomposition of functional diversity through Hill Numbers
#'
#' Calculate functional gamma, alpha, and beta diversity for all communities, as
#'  well as site similarity. These values are based on ALL communities.
#'
#' @inheritParams hill_taxa
#' @inheritParams hill_func
#' @inheritParams hill_taxa_parti
#' @export
#' @references Chao, Anne, Chun-Huo Chiu, and Lou Jost. Unifying Species Diversity, Phylogenetic Diversity, Functional Diversity, and Related Similarity and Differentiation Measures Through Hill Numbers. Annual Review of Ecology, Evolution, and Systematics 45, no. 1 (2014): 297–324. <doi:10.1146/annurev-ecolsys-120213-091540>.
#'
#' Chiu, Chun-Huo, and Anne Chao. Distance-Based Functional Diversity Measures and Their Decomposition: A Framework Based on Hill Numbers. PLoS ONE 9, no. 7 (July 7, 2014): e100014. <doi:10.1371/journal.pone.0100014>.
#' @return  a data frame with one row (across all sites), including these columns: q, RaoQ of pooled assemblage,
#' gamma diversity, alpha diversity, beta diversity, local species overlap (similar to Sorensen), and region species
#' overlap (similar to Jaccard). See Chiu and Chao 2014 Table 3 for more information.
#' @seealso \code{\link{hill_taxa_parti}}, \code{\link{hill_func}}
#'
#' @examples
#' dummy = FD::dummy
#' hill_func_parti(comm = dummy$abun, traits = dummy$trait, q = 0)
#' hill_func_parti(comm = dummy$abun, traits = dummy$trait, q = 1)
#' hill_func_parti(comm = dummy$abun, traits = dummy$trait, q = 0.9999)
#' hill_func_parti(comm = dummy$abun, traits = dummy$trait, q = 2)
#' hill_func_parti(comm = dummy$abun, traits = dummy$trait, q = 3)
#'
hill_func_parti <- function(comm, traits, traits_as_is = FALSE, q = 0, base = exp(1),
                            check_data = TRUE, rel_then_pool = TRUE, ord = c("podani", "metric"), stand_dij = FALSE,
                            show_warning = TRUE) {
  if (!missing(base)) warn_base(base)
  ord <- match.arg(ord)
  comm <- as_comm_matrix(comm)
  if (check_data) {
    if (any(comm < 0))
      stop("Negative value in comm data")

    if (any(colSums(comm) == 0) & show_warning)
      warning("Some species in comm data were not observed in any site,\n delete them...")

    if (any(rowSums(comm) == 0) & show_warning)
      warning("Some sites in comm data do not have any species,\n delete them...")
  }

  comm <- comm[rowSums(comm) != 0, colSums(comm) != 0, drop = FALSE]
  prep <- func_prep(comm, traits, traits_as_is, ord = ord, show_warning = show_warning)
  comm <- prep$comm
  comm <- comm[rowSums(comm) != 0, , drop = FALSE]  # in case sites lost all species
  dij <- clean_dij(prep$dij, stand_dij)

  N <- nrow(comm)
  if (rel_then_pool) {
    comm_alpha <- comm / rowSums(comm)  # relative abun
    comm_gamma <- colSums(comm_alpha) / N
  } else {
    comm_alpha <- comm
    comm_gamma <- colSums(comm) / sum(comm)
  }

  if (!isTRUE(all.equal(sum(comm_gamma), 1)))
    stop("Accumulative relative abundance should be 1")

  Q_gamma <- as.vector(comm_gamma %*% dij %*% comm_gamma)
  FD_q_gamma <- func_gamma(matrix(comm_gamma, nrow = 1), dij, Q_gamma, q)

  ## FD_q_alpha, Chiu & Chao 2014 p.8, eq 7. The sums over all pairs of sites (k, m)
  ## and species (i, j) of dij * f(a_ik * a_jm) factorise into sums over sites.
  ## If Q_gamma is 0, no need to calc alpha.
  if (Q_gamma == 0) {
    FD_q_alpha <- 1e-05
  } else {
    cc <- Q_gamma * sum(comm_alpha)^2
    if (q == 0) {
      # sum over pairs of sites of the total distance among species in either site
      pres <- (comm_alpha > 0) * 1
      C <- crossprod(pres)  # number of sites shared by species i and j
      n <- colSums(pres)
      FAD <- 2 * N * sum(dij * C) + sum(dij * C * C) + 2 * sum(n * (dij %*% n)) -
        4 * sum((dij * C) %*% n)
      FD_q_alpha <- FAD / N^2
    } else if (q == 1) {
      u <- colSums(comm_alpha)
      v <- colSums(xlogx(comm_alpha))
      H <- (sum(v * (dij %*% u)) + sum(u * (dij %*% v)) - log(cc) * sum(u * (dij %*% u))) / cc
      FD_q_alpha <- exp(-H) / N^2
    } else {
      sq <- colSums(pow0(comm_alpha, q))
      FD_q_alpha <- (cc^(-q) * sum(sq * (dij %*% sq)))^(1 / (1 - q)) / N^2
    }
  }

  FD_q_beta <- FD_q_gamma / FD_q_alpha
  sim <- func_similarity(FD_q_beta, FD_q_gamma, FD_q_alpha, N, q)

  return(data.frame(q = q, raoQ_gamma = Q_gamma, FD_gamma = FD_q_gamma, FD_alpha = FD_q_alpha,
                    FD_beta = FD_q_beta, local_similarity = sim$local, region_similarity = sim$region))
}

#' Replace non-finite distances by 0 (with a warning) and optionally standardize
#' @noRd
clean_dij <- function(dij, stand_dij = FALSE) {
  if(any(!is.finite(dij))){
    warning("Some species pairs have distance of NA or NaN, set it to zero (this may be incorrect!)")
    dij[!is.finite(dij)] <- 0
  }
  if (stand_dij)
    dij <- dij / max(dij)
  dij
}

#' Functional gamma diversity for each row of G (pooled relative abundances)
#'
#' Chiu & Chao 2014 p.7, eq 6: (sum_ij dij * (gi*gj/Q)^q)^(1/(1-q)), and its limit at q = 1.
#' @noRd
func_gamma <- function(G, dij, Q, q) {
  if (q == 1) {
    # sum_ij dij * (gi*gj/Q) * log(gi*gj/Q)
    H <- (rowSums(xlogx(G) * (G %*% t(dij))) + rowSums(xlogx(G) * (G %*% dij)) - Q * log(Q)) / Q
    out <- exp(-H)
  } else {
    out <- (Q^(-q) * row_quad(pow0(G, q), dij))^(1 / (1 - q))
  }
  out[Q == 0] <- 0
  out
}

#' Functional local and regional similarity (Chiu & Chao 2014, Table 3)
#' @noRd
func_similarity <- function(beta, gamma, alpha, N, q) {
  if (q == 1) {
    local <- region <- 1 - ((log(gamma) - log(alpha)) / (2 * log(N)))
  } else {
    local <- (N^(2 * (1 - q)) - beta^(1 - q)) / (N^(2 * (1 - q)) - 1)
    region <- ((1 / beta)^(1 - q) - (1 / N)^(2 * (1 - q))) / (1 - (1 / N)^(2 * (1 - q)))
  }
  list(local = local, region = region)
}
