#' Species-by-species distance matrix from trait data
#'
#' Same rules as before: one numeric trait -> Euclidean; one ordered trait ->
#' Euclidean on ranks; one categorical trait -> simple matching distance; several
#' traits -> Euclidean on scaled traits if all are numeric without NA, otherwise
#' FD::gowdis(). Binary factors are coded as 0/1.
#' @noRd
traits_to_dist <- function(traits, ord = "podani", show_warning = TRUE) {
  traits <- as.data.frame(traits)
  if (ncol(traits) == 1) {
    # only 1 trait
    if (anyNA(traits[, 1])) {
      if (show_warning)
        warning("Species with missing trait values have been excluded.", call. = FALSE)
      traits <- traits[!is.na(traits[, 1]), , drop = FALSE]
    }
    x <- traits[, 1]
    if (is.logical(x)) x <- factor(x)
    if (is.numeric(x)) {
      dij <- dist(traits)
    } else if (is.ordered(x)) {
      dij <- dist(data.frame(rank(x), row.names = rownames(traits)))
    } else {
      # Simple matching distance on the dummy-coded categories, sqrt(1 - s)
      # (Sokal & Michener; same as ade4::dist.binary(method = 2) used previously):
      # 0 for species in the same category, sqrt(2 / number of levels) otherwise.
      x.f <- as.factor(x)
      dij <- sqrt(2 / nlevels(x.f)) * outer(as.integer(x.f), as.integer(x.f), "!=")
      dimnames(dij) <- list(rownames(traits), rownames(traits))
    }
  } else {
    # more than 1 trait
    for (i in seq_len(ncol(traits))) {
      if (is.factor(traits[, i]) && nlevels(traits[, i]) == 2) {
        traits[, i] <- as.numeric(traits[, i]) - 1  # so to be 0, 1
      }
    }
    if (all(sapply(traits, is.numeric)) && !anyNA(traits)) {
      dij <- dist(scale(traits, center = TRUE, scale = TRUE))
    } else {
      dij <- FD::gowdis(x = traits, asym.bin = NULL, ord = ord)
    }
  }
  as.matrix(dij)
}

#' Match community data with traits and return the distance matrix
#'
#' Species are matched by name: species in comm without traits are removed from
#' comm, species in traits but not in comm are ignored, and the distance matrix
#' is put in the same order as the columns of comm.
#' @return A list with the (possibly reduced) comm matrix and the distance matrix.
#' @noRd
func_prep <- function(comm, traits, traits_as_is, ord = "podani", show_warning = TRUE) {
  if (is.null(colnames(comm))) stop("\n Comm data have no col names\n")
  if (traits_as_is) {
    dij <- as.matrix(traits)
    if (is.null(rownames(dij)) && is.null(colnames(dij)))
      stop("\n Traits distance matrix has no labels\n")
    if (is.null(rownames(dij))) rownames(dij) <- colnames(dij)
    if (is.null(colnames(dij))) colnames(dij) <- rownames(dij)
    trait_sp <- rownames(dij)
  } else {
    if (is.null(rownames(traits))) stop("\n Traits have no row names\n")
    trait_sp <- rownames(traits)
  }
  if (any(!colnames(comm) %in% trait_sp)) {
    if (show_warning)
      warning("\n There are species from community data that are not on traits matrix\n
              Delete these species from comm data...\n")
    comm <- comm[, colnames(comm) %in% trait_sp, drop = FALSE]
  }
  sp <- colnames(comm)
  if (traits_as_is) {
    dij <- dij[sp, sp, drop = FALSE]
  } else {
    dij <- traits_to_dist(traits[sp, , drop = FALSE], ord = ord, show_warning = show_warning)
    comm <- comm[, rownames(dij), drop = FALSE]  # species with missing trait values removed
  }
  list(comm = comm, dij = dij)
}

#' Functional diversity through Hill Numbers
#'
#' Calculate functional diversity for each site (alpha diversity).
#'
#' @inheritParams hill_taxa
#' @param traits A data frame of species functional traits data. Species as rows, traits as columns.
#' It can include both continuous and categorical data. It will be transformed into a distance
#' matrix using `FD::gowdis(traits)`. If all traits are numeric, then it will use Euclidean distance.
#' @param traits_as_is if \code{FALSE} (default) traits data frame will be transformed into a distance
#' matrix. Otherwise, will use as is (i.e. traits is a symmetric distance matrix, either a \code{dist}
#' object or a matrix, with species names as labels). In both cases, species are matched with the
#' columns of \code{comm} by name.
#' @param check_data whether to check data first? Default is \code{TRUE}.
#' @param div_by_sp as FD calculated in this way will be highly correlated with taxonomic diversity,
#' one potential simple way to correct this is to divide the results by the number of species.
#' However, a more common way to deal with correlations is to use null models and calculate standardized effect sizes.
#' Therefore, I set the default to be \code{FALSE}.
#' @param ord ord in \code{FD::gowdis}.
#' @param fdis whether to calculate FDis, default is \code{TRUE}
#' @param stand_dij whether to standardize distance matrix to have max value of 1? Default is \code{FALSE}.
#' @export
#' @references Chao, Anne, Chun-Huo Chiu, and Lou Jost. Unifying Species Diversity, Phylogenetic Diversity, Functional Diversity, and Related Similarity and Differentiation Measures Through Hill Numbers. Annual Review of Ecology, Evolution, and Systematics 45, no. 1 (2014): 297–324. <doi:10.1146/annurev-ecolsys-120213-091540>.
#'
#' Chiu, Chun-Huo, and Anne Chao. Distance-Based Functional Diversity Measures and Their Decomposition: A Framework Based on Hill Numbers. PLoS ONE 9, no. 7 (July 7, 2014): e100014. <doi:10.1371/journal.pone.0100014>.
#' @return A matrix, with these information for each site: Q (Rao's Q); D_q (functional hill number,
#'  the effective number of equally abundant and functionally equally distinct species);
#'  MD_q (mean functional diversity per species, the effective sum of pairwise distances between
#'  a fixed species and all other species); FD_q (total functional diversity, the effective total functional
#'  distance between species of the assemblage). See Chiu and Chao 2014 page 4 for more information.
#'  Sites without any species get \code{NA}.
#'
#' @examples
#' dummy = FD::dummy
#' hill_func(comm = dummy$abun, traits = dummy$trait, q = 0)
#' hill_func(comm = dummy$abun, traits = dummy$trait, q = 1)
#' hill_func(comm = dummy$abun, traits = dummy$trait, q = 0.9999)
#' hill_func(comm = dummy$abun, traits = dummy$trait, q = 2)
#' hill_func(comm = dummy$abun, traits = dummy$trait, q = 3)
#'
hill_func <- function(comm, traits, traits_as_is = FALSE, q = 0, base = exp(1), check_data = TRUE,
                      div_by_sp = FALSE, ord = c("podani", "metric"), fdis = TRUE, stand_dij = FALSE) {
  if (!missing(base)) warn_base(base)
  ord <- match.arg(ord)
  comm <- as_comm_matrix(comm)
  if (check_data) {
    if (any(comm < 0))
      stop("Negative value in comm data")

    if (any(colSums(comm) == 0))
      warning("Some species in comm data were not observed in any site,\n delete them...")

    if (any(rowSums(comm) == 0))
      warning("Some sites in comm data do not have any species, return NA for them")

    comm <- comm[, colSums(comm) != 0, drop = FALSE]
  }

  prep <- func_prep(comm, traits, traits_as_is, ord = ord)
  comm <- prep$comm
  dij <- prep$dij
  if(all(is.na(dij[upper.tri(dij)])))
    stop("All pairwise distance is NA, do all species have the same trait values?")

  N <- nrow(comm)
  has_sp <- rowSums(comm) > 0  # empty sites get NA

  if (fdis) {
    # calculate fdis
    FDis <- rep(NA_real_, N)
    if (any(has_sp))
      FDis[has_sp] <- FD::fdisp(d = stats::as.dist(dij), a = comm[has_sp, , drop = FALSE])$FDis
  }

  SR <- rowSums(comm > 0)  # species richness of each site
  if(q == 0) comm[comm > 0] = 1 # so that quadratic entropy Q does not use pi pj
  P <- comm / rowSums(comm)  # relative abun
  P[!has_sp, ] <- 0

  if (stand_dij)
    dij <- dij/max(dij, na.rm = TRUE)

  # Rao's Q for each site: sum_ij dij * pi * pj
  Q <- row_quad(P, dij)
  names(Q) <- rownames(comm)

  # D_q, Chiu & Chao 2014: sums over pairs of species present in the site
  if (q == 0) {
    D_q <- sqrt(row_quad((P > 0) * 1, dij) / Q)
  } else if (q == 1) {
    # exp(-0.5 * sum_ij (dij/Q) * pi*pj * log(pi*pj)) = exp(-sum_i pi*log(pi) * (D p)_i / Q)
    D_q <- exp(-rowSums(xlogx(P) * (P %*% dij)) / Q)
  } else {
    din <- row_quad(pow0(P, q), dij) / Q
    D_q <- din^(1 / (2 * (1 - q)))
    D_q[din == 0] <- 0
  }
  D_q[Q == 0] <- 0
  D_q[!has_sp] <- NA
  Q[!has_sp] <- NA
  names(D_q) <- rownames(comm)
  MD_q <- D_q * Q
  FD_q <- (D_q)^2 * Q

  if (div_by_sp) {
    D_q <- D_q / SR
    MD_q <- MD_q / SR
    FD_q <- FD_q / choose(SR, 2)
  }
  if (fdis) {
    rbind(Q, FDis, D_q, MD_q, FD_q)
  } else {
    rbind(Q, D_q, MD_q, FD_q)
  }
}
