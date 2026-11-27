#' Pairwise phylogenetic diversity through Hill numbers
#'
#' Calculate pairwise phylogenetic diversity.
#'
#' @inheritParams hill_phylo
#' @inheritParams hill_taxa_parti_pairwise
#' @param ... Not used, except for the deprecated \code{base} argument.
#' @details
#' \strong{Reference tree.} Each pair of sites is measured on the phylogeny of the species in that
#' pair, as \code{\link{hill_phylo_parti}} does for those two sites: branches above the most recent
#' common ancestor of the pair's species are not included, so different pairs can be measured on
#' different subtrees. This differs from \code{\link{hill_phylo}}, which measures every site on one
#' shared reference tree.
#' @return A data frame (tibble) with results for all pairwise comparisons, or a list of matrices
#'   if \code{output = "matrix"}. Each pair is measured on the phylogeny of the species in that pair,
#'   as in \code{hill_phylo_parti()}. Sites without any species are removed first.
#' @seealso \code{\link{hill_phylo_parti}}
#' @references Chao, Anne, Chun-Huo Chiu, and Lou Jost. Unifying Species Diversity, Phylogenetic Diversity, Functional Diversity, and Related Similarity and Differentiation Measures Through Hill Numbers. Annual Review of Ecology, Evolution, and Systematics 45, no. 1 (2014): 297–324. <doi:10.1146/annurev-ecolsys-120213-091540>.
#' @export
#' @examples
#' \dontrun{
#' comm = dummy = FD::dummy$abun
#' tree = ape::rtree(n = ncol(comm), tip.label = paste0('sp', 1:8))
#' hill_phylo_parti_pairwise(comm, tree, q = 0, show_warning = FALSE)
#' hill_phylo_parti_pairwise(comm, tree, q = 0.999, show_warning = FALSE)
#' hill_phylo_parti_pairwise(comm, tree, q = 1, show_warning = FALSE)
#' hill_phylo_parti_pairwise(comm, tree, q = 2, show_warning = FALSE)
#' }
hill_phylo_parti_pairwise <- function(comm, tree, q = 0, output = c("data.frame", "matrix"),
    pairs = c("unique", "full"), rel_then_pool = TRUE, .progress = TRUE,
    show_warning = TRUE, ...) {
  warn_base_dots(...)
  comm <- as_comm_matrix(comm)
  if (any(comm < 0)) stop("Negative value in comm data")
  if (!inherits(tree, "phylo"))
    stop("tree must be an object with phylo as class")

  if (any(colSums(comm) == 0) & show_warning)
    warning("Some species in comm data were not observed in any site,\n delete them...")
  if (any(rowSums(comm) == 0) & show_warning)
    warning("Some sites in comm data do not have any species,\n delete them...")
  sites <- site_names(comm)
  keep <- rowSums(comm) != 0
  comm <- comm[keep, colSums(comm) != 0, drop = FALSE]
  sites <- sites[keep]

  # clean phylogeny and community data
  sp_drop <- setdiff(tree$tip.label, colnames(comm))
  if (length(sp_drop)) {
    if (show_warning)
      warning("Some species in the phylogeny but not in comm, \n remove them from the phylogeny...",
              immediate. = TRUE)
    tree <- ape::drop.tip(tree, sp_drop)
  }
  if (length(setdiff(colnames(comm), tree$tip.label))) {
    if (show_warning)
      warning("Some species in the comm but not in the phylogeny, \n remove them from the comm",
              immediate. = TRUE)
  }
  comm <- comm[, tree$tip.label, drop = FALSE] # only select species in the tree, in that order
  keep <- rowSums(comm) != 0 # sites whose species are all missing from the tree
  comm <- comm[keep, , drop = FALSE]
  sites <- sites[keep]

  output <- match.arg(output)
  pairs <- match.arg(pairs)
  nsite <- nrow(comm)
  if (nsite < 2) stop("Need at least 2 sites with species for pairwise comparisons")
  if (rel_then_pool) comm <- comm / rowSums(comm) # relative abun

  # Each pair is hill_phylo_parti() with N = 2, which trims the tree to the species
  # of the pair. Trimming removes exactly the branches that carry the whole abundance
  # of both sites (those above the pair's most recent common ancestor), so instead of
  # trimming the tree for every pair we set those branches to zero.
  pabun <- dat_prep_phylo(comm, tree) # branches x sites
  plength <- tree$edge.length
  full <- sweep(pabun, 2, rowSums(comm) * (1 - 1e-8), ">=") # branch carries all of a site

  gamma_pair <- alpha_pair <- beta_pair <- local_simi <- region_simi <- matrix(NA_real_, nsite, nsite)
  progbar <- pairwise_progress(.progress, nsite)
  for (i in seq_len(nsite)) {
    if (!is.null(progbar)) utils::setTxtProgressBar(progbar, i)
    J <- i:nsite
    keep_br <- !(full[, J, drop = FALSE] & full[, i])        # branches x pairs
    Ai <- pabun[, i] * keep_br
    AJ <- pabun[, J, drop = FALSE] * keep_br
    Tab <- Ai + AJ
    gT <- colSums(Tab * plength)
    Tab <- sweep(Tab, 2, gT, "/")
    Ai <- sweep(Ai, 2, gT, "/")
    AJ <- sweep(AJ, 2, gT, "/")
    if (q == 1) {
      gPD <- exp(-colSums(plength * xlogx(Tab)))
      aPD <- exp(-colSums(plength * (xlogx(Ai) + xlogx(AJ)))) / 2
      bPD <- gPD / aPD
      local <- region <- 1 - log(bPD) / log(2)
    } else {
      gPD <- colSums(plength * pow0(Tab, q))^(1 / (1 - q))
      aPD <- colSums(plength * (pow0(Ai, q) + pow0(AJ, q)))^(1 / (1 - q)) / 2
      bPD <- gPD / aPD
      local <- 1 - (bPD^(1 - q) - 1) / (2^(1 - q) - 1)
      region <- 1 - (bPD^(q - 1) - 1) / (2^(q - 1) - 1)
    }
    gamma_pair[i, J] <- gamma_pair[J, i] <- gPD
    alpha_pair[i, J] <- alpha_pair[J, i] <- aPD
    beta_pair[i, J] <- beta_pair[J, i] <- bPD
    local_simi[i, J] <- local_simi[J, i] <- local
    region_simi[i, J] <- region_simi[J, i] <- region
  }
  if (!is.null(progbar)) close(progbar)

  pairwise_output(list(gamma_pair, alpha_pair, beta_pair, local_simi, region_simi),
                  q = q, prefix = "PD", sites = sites, output = output, pairs = pairs)
}
