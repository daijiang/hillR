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
    node_abun <- node_abundance(comm, tree)
    # one row per branch (in the order of tree$edge), one column per site
    out <- t(node_abun[, tree$edge[, 2], drop = FALSE])
    colnames(out) <- rownames(comm)
    out
}

#' Order in which to add children to parents, level by level
#'
#' Nodes are grouped by height (number of branches to their deepest tip), so all
#' children of a node are complete before it is processed. Within a height,
#' branches are split into passes in which each parent appears at most once, so
#' each pass can be applied to whole blocks of columns at once.
#' @return A list of passes, each with integer vectors `parent` and `child`.
#' @noRd
phylo_passes <- function(tree) {
    edge <- tree$edge
    height <- integer(length(tree$tip.label) + tree$Nnode)
    for (k in ape::reorder.phylo(tree, "postorder", index.only = TRUE)) {
        h <- height[edge[k, 2]] + 1L
        if (h > height[edge[k, 1]]) height[edge[k, 1]] <- h
    }
    parent_height <- height[edge[, 1]]
    passes <- list()
    for (h in sort(unique(parent_height))) {
        e <- which(parent_height == h)
        rank <- stats::ave(e, edge[e, 1], FUN = seq_along) # i-th child of its parent
        for (r in sort(unique(rank))) {
            er <- e[rank == r]
            passes[[length(passes) + 1]] <- list(parent = edge[er, 1], child = edge[er, 2])
        }
    }
    passes
}

#' Abundance below every node of the tree
#'
#' @param comm Numeric matrix, sites as rows and one column per tip, in the order
#'   of `tree$tip.label`.
#' @param passes Output of `phylo_passes(tree)`.
#' @return A matrix with sites as rows and one column per node (tips first, then
#'   internal nodes, numbered as in `tree$edge`).
#' @noRd
node_abundance <- function(comm, tree, passes = phylo_passes(tree)) {
    ntip <- length(tree$tip.label)
    node_abun <- matrix(0, nrow = nrow(comm), ncol = ntip + tree$Nnode)
    node_abun[, seq_len(ntip)] <- comm
    for (p in passes) {
        node_abun[, p$parent] <- node_abun[, p$parent] + node_abun[, p$child]
    }
    node_abun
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
#' @details
#' \strong{Reference tree.} \code{hill_phylo()} measures all sites on one shared reference tree:
#' the phylogeny of all species present in \code{comm} (species in \code{tree} but not in
#' \code{comm} are pruned first). For each site, the branches between the root of that tree and
#' the most recent common ancestor of the site's own species are included, so values are
#' comparable across sites (Chao et al. 2010). This also means that the value for a site depends
#' on which other sites are in \code{comm}, because together they determine the root of the
#' reference tree. Analyzing a site on its own gives a different value, because the tree is then
#' pruned to that site's species. Use \code{trim_to_site = TRUE} to measure each site on the
#' subtree of its own species instead, which gives the same value as analyzing the site on its own.
#'
#' In contrast, \code{\link{hill_phylo_parti}} and \code{\link{hill_phylo_parti_pairwise}} measure
#' each comparison on the phylogeny of the species in the sites being compared (all sites, or the
#' two sites of a pair), without the branches above the most recent common ancestor of those species.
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
    if (min(comm) < 0)
        stop("Negative value in comm data")

    # remove species with no observations; keep empty sites (they get NA)
    sp_total <- colSums(comm)
    if (any(sp_total == 0) & show_warning)
        warning("Some species in comm data were not observed in any site,\n delete them...")
    if (any(rowSums(comm) == 0) & show_warning)
        warning("Some sites in comm data do not have any species, return NA for them")

    comm_sp <- intersect(colnames(comm)[sp_total != 0], tree$tip.label)
    if (length(setdiff(tree$tip.label, comm_sp))) {
        if (show_warning)
            warning("Some species in the phylogeny but not in comm, \n remove them from the phylogeny...")
        tree <- ape::keep.tip(tree, comm_sp)
    }
    if (length(setdiff(colnames(comm)[sp_total != 0], comm_sp))) {
        if (show_warning)
            warning("Some species in the comm but not in the phylogeny, \n remove them from the comm")
    }
    comm <- comm[, tree$tip.label, drop = FALSE]  # keep species in the tree, in tip order

    if(ncol(comm) < 2) stop("The final community data have less than 2 species, which does not make much sense for phylogenetic diversity calculation")

    if(q == 0) comm <- (comm > 0) * 1
    site_total <- rowSums(comm)
    has_sp <- site_total > 0
    if (rel_then_pool) {
        comm <- comm / ifelse(has_sp, site_total, 1)  # relative abun
        site_total[has_sp] <- 1
    }

    # Branch length of the branch leading to each node (0 for the root), so that
    # sums over branches become products with node abundances.
    node_length <- numeric(length(tree$tip.label) + tree$Nnode)
    node_length[tree$edge[, 2]] <- tree$edge.length
    passes <- phylo_passes(tree)

    # For each site, with a = abundance below a branch, L = its length and
    # T = sum(L * a): PD = (sum(L * (a/T)^q))^(1/(1-q)) = (T^-q * sum(L * a^q))^(1/(1-q)),
    # and for q = 1, sum(L * (a/T) * log(a/T)) = sum(L * a * log(a)) / T - log(T).
    # Sites are processed in chunks to limit memory use.
    N <- nrow(comm)
    TT <- PD <- numeric(N)
    has_branch <- logical(N)  # site has abundance on at least one branch
    chunk <- max(1L, floor(getOption("hillR.chunk_cells", 2e7) / length(node_length)))
    for (start in seq(1, N, by = chunk)) {
        idx <- start:min(N, start + chunk - 1)
        a <- node_abundance(comm[idx, , drop = FALSE], tree, passes)  # sites x nodes
        if (trim_to_site) {
            # Branches carrying the whole abundance of a site are ancestral to all of its
            # species, i.e. they lie between the root of the shared tree and the site's most
            # recent common ancestor. Dropping them gives the same result as analyzing the
            # site alone with the phylogeny trimmed to its species. Compare against the
            # site's own total so this also works when rel_then_pool = FALSE.
            a[a >= site_total[idx] * (1 - 1e-8) & has_sp[idx]] <- 0
        }
        T_idx <- drop(a %*% node_length)  # D_t: total abundance-weighted branch length
        TT[idx] <- T_idx
        has_branch[idx] <- drop(a %*% rep(1, ncol(a))) > 0
        if (q == 0) {
            PD[idx] <- drop(sign(a) %*% node_length)  # a >= 0, so sign(a) is 1 where a > 0
        } else {
            nz <- which(a > 0)  # only transform non-zero entries (0 * log(0) = 0, 0^q = 0)
            v <- a[nz]
            if (q == 1) {
                a[nz] <- v * log(v)
                PD[idx] <- exp(-(drop(a %*% node_length) / T_idx - log(T_idx)))
            } else {
                a[nz] <- v^q
                PD[idx] <- (T_idx^(-q) * drop(a %*% node_length))^(1 / (1 - q))
            }
        }
    }
    # NA for empty sites, and single-species sites when trim_to_site = TRUE (no branch
    # left). If all of a site's branches have length 0, PD is 0 for q = 0 (total branch
    # length) but undefined (0/0) for q > 0.
    PD[!has_sp | !has_branch | (q != 0 & TT == 0)] <- NA
    names(PD) <- rownames(comm)

    if(return_dt){
        D_t <- PD / TT
        return(rbind(D_t, PD))
    } else {
        return(PD)
    }
}
