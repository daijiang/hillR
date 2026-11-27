#' @importFrom stats na.omit dist
NULL

#' Taxonomic diversity through Hill Numbers
#'
#' Calculate taxonomic diversity for each site (alpha diversity).
#'
#' @param comm A data frame or matrix of community data (e.g. vegetation data). Sites as rows, species
#'   as columns. Values must be non-negative abundances (or 0/1 for presence/absence); missing values
#'   (\code{NA}) are not allowed.
#' @param q Hill number, \code{q} = 0 (default) to get species richness,
#'   \code{q} = 1 to get the exponential of Shannon entropy, \code{q} = 2 will give inverse Simpson.
#' @param MARGIN default is 1, if sites are columns, set \code{MARGIN} to 2.
#' @param base Deprecated and ignored. Hill numbers do not depend on the base of the logarithm;
#'   previous versions returned incorrect values when \code{base} was not \code{exp(1)}.
#' @export
#' @return A named vector, diversity values for each site in the comm.
#'   Sites without any species get \code{NA} when \code{q > 0} (and 0 when \code{q = 0}).
#' @rdname hill_taxa
#' @references Chao, Anne, Chun-Huo Chiu, and Lou Jost. Unifying Species Diversity, Phylogenetic Diversity, Functional Diversity, and Related Similarity and Differentiation Measures Through Hill Numbers. Annual Review of Ecology, Evolution, and Systematics 45, no. 1 (2014): 297–324. <doi:10.1146/annurev-ecolsys-120213-091540>.
#'
#' Jost, Lou. Entropy and diversity. Oikos 113, no. 2 (2006): 363-375. <doi:10.1111/j.2006.0030-1299.14714.x>.
#' @examples
#' dummy = FD::dummy
#' hill_taxa(comm = dummy$abun, q = 0)
#' # same as: vegan::specnumber(dummy$abun)
#' hill_taxa(comm = dummy$abun, q = 0.999)
#' hill_taxa(comm = dummy$abun, q = 1)
#' # same as: exp(vegan::diversity(x = dummy$abun, index = 'shannon'))
#' hill_taxa(comm = dummy$abun, q = 2)
#' # same as: vegan::diversity(x = dummy$abun, index = 'invsimpson')
#'
hill_taxa <- function(comm, q = 0, MARGIN = 1, base = exp(1)) {
  if (!missing(base)) warn_base(base)
  comm <- drop(as_comm_matrix(comm))
  is_vector <- is.null(dim(comm))
  if (is_vector) {
    comm <- matrix(comm, nrow = 1)
  } else if (MARGIN == 2) {
    comm <- t(comm) # sites as rows from here on
  }
  if (any(comm < 0))
    stop("Negative value in comm data")

  total <- rowSums(comm)
  empty <- total == 0
  if (any(empty) && q != 0)
    warning("Some sites do not have any species, return NA for them")

  if (q == 0) {
    hill <- rowSums(comm > 0) # richness
  } else {
    p <- comm / total # relative abundance
    if (q == 1) {
      hill <- exp(-rowSums(xlogx(p))) # exp(Shannon entropy)
    } else {
      hill <- rowSums(pow0(p, q))^(1 / (1 - q))
    }
    hill[empty] <- NA
  }

  if (is_vector) hill <- unname(hill)
  hill
}
