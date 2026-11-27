#' Phylogenetic diversity of multiple sites
#'
#' Calculate overall phylogenetic diversity and site similarity across multiple sites.
#'
#' @inheritParams hill_phylo
#' @param check_data Whether to check and clean the community data and phylogeny. Default is `TRUE`.
#' If `FALSE`, `comm` must have no empty sites or species, and one column per tip of `tree`.
#' @export
#' @author Chiu & Chao, Daijiang Li
#' @references Chao, Anne, Chun-Huo Chiu, and Lou Jost. Unifying Species Diversity, Phylogenetic Diversity, Functional Diversity, and Related Similarity and Differentiation Measures Through Hill Numbers. Annual Review of Ecology, Evolution, and Systematics 45, no. 1 (2014): 297–324. <doi:10.1146/annurev-ecolsys-120213-091540>.
#' @details
#' \strong{Reference tree.} With \code{check_data = TRUE}, the phylogeny is pruned to the species
#' present in \code{comm}, so gamma, alpha and beta diversity are measured on the tree spanning those
#' species; branches above their most recent common ancestor are not included. This differs from
#' \code{\link{hill_phylo}}, which measures each site on one shared reference tree that includes the
#' branches from its root down to each site's species (unless \code{trim_to_site = TRUE}). With
#' \code{check_data = FALSE}, \code{tree} is used as given.
#' @return A data frame with one row (across all sites) and six columns: q, gamma diversity, alpha diversity,
#' beta diversity, local similarity (similar to Sorensen), and region similarity (similar to Jaccard).
#' @examples
#' comm = dummy = FD::dummy$abun
#' tree = ape::rtree(n = ncol(comm), tip.label = paste0('sp', 1:8))
#' hill_phylo_parti(comm, tree, q = 0)
#' hill_phylo_parti(comm, tree, q = 0.999)
#' hill_phylo_parti(comm, tree, q = 1)
#' hill_phylo_parti(comm, tree, q = 2)
#'
hill_phylo_parti <- function(comm, tree, q = 0, base = exp(1), rel_then_pool = TRUE,
                             show_warning = TRUE, check_data = TRUE) {
  if (!missing(base)) warn_base(base)
  comm <- as_comm_matrix(comm)
  if(check_data){
    if (any(comm < 0))
      stop("Negative value in comm data")

    if (any(colSums(comm) == 0) & show_warning)
      warning("Some species in comm data were not observed in any site,\n delete them...")
    if (any(rowSums(comm) == 0) & show_warning)
      warning("Some sites in comm data do not have any species,\n delete them...")

    comm = comm[rowSums(comm) != 0, colSums(comm) != 0, drop = FALSE]

    comm_sp <- intersect(colnames(comm), tree$tip.label)

    if (!inherits(tree, "phylo"))
      stop("tree must be an object with phylo as class")
    if (length(setdiff(tree$tip.label, comm_sp))) {
      if (show_warning)
        warning("Some species in the phylogeny but not in comm, \n remove them from the phylogeny...")
      tree <- ape::keep.tip(tree, comm_sp)
    }

    if (length(setdiff(colnames(comm), comm_sp))) {
      if (show_warning)
        warning("Some species in the comm but not in the phylogeny, \n remove them from the comm")
      comm <- comm[, comm_sp, drop = FALSE]
    }

    comm <- comm[, tree$tip.label, drop = FALSE]  # resort sp
  }

  if (rel_then_pool) {
    comm <- comm / rowSums(comm)  # relative abun
  }

  pabun <- dat_prep_phylo(comm, tree)  # branches x sites
  plength <- tree$edge.length

  N <- ncol(pabun)
  Tabun <- rowSums(pabun)
  stopifnot(length(Tabun) == length(plength))
  gT <- sum(Tabun * plength)

  if (q == 1) {
    gPD <- exp(-sum(plength * xlogx(Tabun / gT)))
    aPD <- exp(-sum(plength * xlogx(pabun / gT))) / N
    bPD <- gPD / aPD
    phyloCqN <- 1 - log(bPD) / log(N)
    phyloUqN <- phyloCqN
  } else {
    gPD <- sum(plength * pow0(Tabun / gT, q))^(1 / (1 - q))
    aPD <- sum(plength * pow0(pabun / gT, q))^(1 / (1 - q)) / N
    bPD <- gPD / aPD
    phyloCqN <- 1 - (bPD^(1 - q) - 1) / (N^(1 - q) - 1)
    phyloUqN <- 1 - (bPD^(q - 1) - 1) / (N^(q - 1) - 1)
  }

  return(data.frame(q = q, PD_gamma = gPD, PD_alpha = aPD, PD_beta = bPD, local_similarity = phyloCqN,
                    region_similarity = phyloUqN))
}
