#' code for hill_phylo and hill_phylo_parti are mostly from Chiu & Chao.
#'
#' @param comm data frame of vegetation data. Sites as rows, species as columns.
#' @param tree a phylogeny with class 'phylo'.
#' @noRd
dat_prep_phylo <- function(comm, tree) {
    if(is.null(tree$edge.length))
        stop("tree must have branch length")
    node_tips <- lapply(tree$edge[, 2], function(nd) geiger::tips(tree, nd))
    n_node = ape::Nnode(tree, internal = FALSE)
    xn = tree$edge[, 2] # put tip and node names there
    xn[xn < min(tree$edge[,1])] = tree$tip.label

    M2 <- matrix(0, nrow = ncol(comm), ncol = n_node - 1, # no root needed
                 dimnames = list(tree$tip.label, xn))
    for (i in 1:ncol(M2)) {
        M2[, i][unlist(node_tips[[i]])] = 1
    }

    t(comm %*% M2)
}

#' Phylogenetic diversity through Hill Numbers
#'
#' Calculate alpha phylogenetic diversity based on Hill numbers
#'
#' @inheritParams hill_taxa
#' @param tree A phylogeny with class 'phylo'.
#' @param return_dt Whether to return the Phylogenetic Hill numbers Dt, default is `FALSE`.
#' @param trim_to_site Whether to measure each site on the subtree spanned by its own species only.
#'   Default is `FALSE`: all sites share the same reference tree (the phylogeny of all species in `comm`),
#'   so branches between the root of that tree and the most recent common ancestor of a site's species
#'   are included. This follows Chao et al. (2010) and makes values comparable across sites.
#'   If `TRUE`, those branches are excluded for each site, so the result for a site is the same as
#'   analyzing that site on its own (i.e., with the phylogeny trimmed to its species);
#'   sites with only one species will then get `NA`.
#' @inheritParams hill_taxa_parti
#' @author Chiu & Chao & Daijiang Li
#' @return A vector of hill number based phylogenetic diversity (`PD(T)`, effective total branch length) for all sites.
#'   If `trim_to_site = TRUE`, sites with only one species get `NA`.
#' @export
#' @references Chao, Anne, Chun-Huo Chiu, and Lou Jost. Unifying Species Diversity, Phylogenetic Diversity, Functional Diversity, and Related Similarity and Differentiation Measures Through Hill Numbers. Annual Review of Ecology, Evolution, and Systematics 45, no. 1 (2014): 297–324. <doi:10.1146/annurev-ecolsys-120213-091540>.
#'
#' Chao, Anne, Chun-Huo Chiu, and Lou Jost. Phylogenetic Diversity Measures Based on Hill Numbers. Philosophical Transactions of the Royal Society B 365, no. 1558 (2010): 3599-3609. <doi:10.1098/rstb.2010.0272>.
#' @examples
#' comm = dummy = FD::dummy$abun
#' tree = ape::rtree(n = ncol(comm), tip.label = paste0('sp', 1:8))
#' hill_phylo(comm, tree, q = 0)
#' hill_phylo(comm, tree, q = 0.999)
#' hill_phylo(comm, tree, q = 1)
#' hill_phylo(comm, tree, q = 2)
#' # each site measured on the subtree of its own species
#' hill_phylo(comm, tree, q = 1, trim_to_site = TRUE)
#'
hill_phylo <- function(comm, tree, q = 0, base = exp(1), rel_then_pool = TRUE,
                       show_warning = TRUE, return_dt = FALSE, trim_to_site = FALSE) {
    if (any(comm < 0))
        stop("Negative value in comm data")
    # if(any(colSums(comm) == 0) & show_warning) warning('Some species in comm data were
    # not observed in any site,\n delete them...') comm = comm[, colSums(comm) != 0]

  # remove species with no observations
   if (any(colSums(comm) == 0) & show_warning)
     warning("Some species in comm data were not observed in any site,\n delete them...")
   if (any(rowSums(comm) == 0) & show_warning)
     warning("Some sites in comm data do not have any species,\n delete them...")

   comm <- comm[rowSums(comm) != 0, colSums(comm) != 0, drop = FALSE]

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
    comm <- as.matrix(comm)

    if(ncol(comm) < 2) stop("The final community data have less than 2 species, which does not make much sense for phylogenetic diversity calculation")

    if(q == 0) comm[comm > 0] = 1

    if (rel_then_pool) {
        comm <- sweep(comm, 1, rowSums(comm, na.rm = TRUE), "/")  # relative abun
    }

    pabun <- dat_prep_phylo(comm, tree)
    plength <- tree$edge.length
    N <- ncol(pabun)
    PD <- D_t <- numeric(N)
    names(PD) <- row.names(comm)
    names(D_t) <- row.names(comm)
    site_total <- rowSums(comm)
    for (i in 1:N) {
        if (trim_to_site) {
          # Branches carrying the whole abundance of a site are ancestral to all of its
          # species, i.e. they lie between the root of the shared tree and the site's most
          # recent common ancestor. Dropping them gives the same result as analyzing the
          # site alone with the phylogeny trimmed to its species. Compare against the
          # site's own total so this also works when rel_then_pool = FALSE.
          stem <- pabun[, i] >= site_total[i] * (1 - 1e-8)
          pabun[stem, i] <- 0
        }

        TT <- sum(pabun[, i] * plength)
        I <- which(pabun[, i] > 0)
        if(length(I) == 0) {
          PD[i] <- NA # only one species and trim_to_site = TRUE
          D_t[i] <- NA
          next()
        }
        D_t[i] <- TT
        if(q == 1){
            PD[i] <- exp(-sum(plength[I] * (pabun[, i][I]/TT) * log(pabun[, i][I]/TT, base)))
        } else {
            PD[i] <- sum(plength[I] * (pabun[, i][I]/TT)^q)^(1/(1 - q))
        }
    }

    if(return_dt){
        D_t = PD/D_t
        return(rbind(D_t, PD))
    } else {
        return(PD)
    }
}

