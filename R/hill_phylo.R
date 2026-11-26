#' code for hill_phylo and hill_phylo_parti are mostly from Chiu & Chao.
#'
#' @param comm data frame of vegetation data. Sites as rows, species as columns.
#' @param tree a phylogeny with class 'phylo'.
#' @noRd
dat_prep_phylo <- function(comm, tree) {
    if(is.null(tree$edge.length))
        stop("tree must have branch length")
    comm <- as.matrix(comm)
    ntip <- length(tree$tip.label)
    if (!is.null(colnames(comm))) comm <- comm[, tree$tip.label, drop = FALSE]
    if (ncol(comm) != ntip)
        stop("comm must have one column for each tip of the tree")
    # abundance below each node: tips first, then accumulate from children to
    # parents in postorder (each child is visited before its parent)
    node_abun <- matrix(0, nrow = ntip + tree$Nnode, ncol = nrow(comm))
    node_abun[seq_len(ntip), ] <- t(comm)
    for (k in ape::reorder.phylo(tree, "postorder", index.only = TRUE)) {
        parent <- tree$edge[k, 1]
        node_abun[parent, ] <- node_abun[parent, ] + node_abun[tree$edge[k, 2], ]
    }
    # one row per branch (in the order of tree$edge), one column per site
    out <- node_abun[tree$edge[, 2], , drop = FALSE]
    colnames(out) <- rownames(comm)
    out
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
#'   Sites without any species get `NA`. If `trim_to_site = TRUE`, sites with only one species also get `NA`.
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
    if (!missing(base)) warn_base(base)
    if (!inherits(tree, "phylo"))
        stop("tree must be an object with phylo as class")
    comm <- as_comm_matrix(comm)
    if (any(comm < 0))
        stop("Negative value in comm data")

    # remove species with no observations; keep empty sites (they get NA)
    if (any(colSums(comm) == 0) & show_warning)
        warning("Some species in comm data were not observed in any site,\n delete them...")
    if (any(rowSums(comm) == 0) & show_warning)
        warning("Some sites in comm data do not have any species, return NA for them")
    comm <- comm[, colSums(comm) != 0, drop = FALSE]

    comm_sp <- intersect(colnames(comm), tree$tip.label)
    if (length(setdiff(tree$tip.label, comm_sp))) {
        if (show_warning)
            warning("Some species in the phylogeny but not in comm, \n remove them from the phylogeny...")
        tree <- ape::keep.tip(tree, comm_sp)
    }
    if (length(setdiff(colnames(comm), comm_sp))) {
        if (show_warning)
            warning("Some species in the comm but not in the phylogeny, \n remove them from the comm")
    }
    comm <- comm[, tree$tip.label, drop = FALSE]  # keep species in the tree, in tip order

    if(ncol(comm) < 2) stop("The final community data have less than 2 species, which does not make much sense for phylogenetic diversity calculation")

    if(q == 0) comm[comm > 0] = 1
    site_total <- rowSums(comm)
    has_sp <- site_total > 0
    if (rel_then_pool) {
        comm[has_sp, ] <- comm[has_sp, , drop = FALSE] / site_total[has_sp]  # relative abun
        site_total[has_sp] <- 1
    }

    pabun <- dat_prep_phylo(comm, tree)  # branches x sites
    plength <- tree$edge.length
    if (trim_to_site) {
        # Branches carrying the whole abundance of a site are ancestral to all of its
        # species, i.e. they lie between the root of the shared tree and the site's most
        # recent common ancestor. Dropping them gives the same result as analyzing the
        # site alone with the phylogeny trimmed to its species. Compare against the
        # site's own total so this also works when rel_then_pool = FALSE.
        stem <- sweep(pabun, 2, site_total * (1 - 1e-8), ">=") & rep(has_sp, each = nrow(pabun))
        pabun[stem] <- 0
    }

    TT <- colSums(pabun * plength)  # D_t: total abundance-weighted branch length
    x <- sweep(pabun, 2, TT, "/")
    if (q == 1) {
        PD <- exp(-colSums(plength * xlogx(x)))
    } else {
        PD <- colSums(plength * pow0(x, q))^(1 / (1 - q))
    }
    # empty sites, and single-species sites when trim_to_site = TRUE
    PD[TT == 0 | !has_sp] <- NA
    names(PD) <- rownames(comm)

    if(return_dt){
        D_t <- PD / TT
        return(rbind(D_t, PD))
    } else {
        return(PD)
    }
}
