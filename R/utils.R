# Internal helpers shared by the hill_*() functions.

#' Warn that `base` is deprecated
#'
#' Hill numbers do not depend on the base of the logarithm, so `base` has no
#' effect on the results. Warn only when a value other than e is supplied.
#' @noRd
warn_base <- function(base) {
  if (!isTRUE(all.equal(base, exp(1)))) {
    warning("`base` is deprecated and ignored: Hill numbers do not depend on ",
            "the base of the logarithm.", call. = FALSE)
  }
  invisible(NULL)
}

#' Convert community data to a numeric matrix
#'
#' All hill_*() functions start with this, so they treat input the same way:
#' missing or infinite values are an error. A missing abundance is ambiguous
#' (absent? not surveyed?), and silently treating it as 0 could bias results.
#' @noRd
as_comm_matrix <- function(comm) {
  comm <- as.matrix(comm)
  if (is.logical(comm)) storage.mode(comm) <- "double"
  if (!is.numeric(comm)) stop("comm must contain numeric values", call. = FALSE)
  if (anyNA(comm))
    stop("comm contains missing values (NA). Replace them (e.g. with 0 where a species ",
         "is absent) or remove the affected sites or species.", call. = FALSE)
  if (length(comm) && any(is.infinite(range(comm))))
    stop("comm contains infinite values", call. = FALSE)
  comm
}

#' x * log(x), with 0 * log(0) = 0
#' @noRd
xlogx <- function(x) {
  out <- x * log(x)
  out[!is.na(x) & x == 0] <- 0
  out
}

#' x^q, with 0^q = 0 so that absent species never contribute (also for q <= 0)
#' @noRd
pow0 <- function(x, q) {
  out <- x^q
  out[!is.na(x) & x == 0] <- 0
  out
}

#' Row-wise quadratic forms: diag(X %*% D %*% t(Y))
#' @noRd
row_quad <- function(X, D, Y = X) {
  rowSums((X %*% D) * Y)
}

#' Site names, falling back to row numbers when comm has no row names
#' @noRd
site_names <- function(comm) {
  nm <- rownames(comm)
  if (is.null(nm)) nm <- as.character(seq_len(nrow(comm)))
  nm
}

#' Warn about the deprecated `base` if it was passed through `...`
#' @noRd
warn_base_dots <- function(...) {
  dots <- list(...)
  if ("base" %in% names(dots)) warn_base(dots$base)
  invisible(NULL)
}

#' Assemble the output of the hill_*_parti_pairwise() functions
#'
#' @param mats A list of five symmetric n x n matrices (gamma, alpha, beta,
#'   local similarity, region similarity), with values on the diagonal.
#' @param prefix "TD", "FD" or "PD".
#' @noRd
pairwise_output <- function(mats, q, prefix, sites, output, pairs) {
  names(mats) <- c(paste0(prefix, c("_gamma", "_alpha", "_beta")),
                   "local_similarity", "region_similarity")
  n <- length(sites)
  mats <- lapply(mats, function(m) {
    dimnames(m) <- list(sites, sites)
    if (pairs == "unique") m[lower.tri(m, diag = TRUE)] <- NA
    m
  })
  if (output == "matrix") return(c(list(q = q), mats))

  # same row order as expand.grid(site1, site2): site1 varies fastest
  idx <- if (pairs == "unique") which(upper.tri(mats[[1]])) else seq_len(n * n)
  out <- data.frame(q = rep(q, length(idx)),
                    site1 = sites[(idx - 1) %% n + 1],
                    site2 = sites[(idx - 1) %/% n + 1],
                    stringsAsFactors = FALSE)
  for (k in names(mats)) out[[k]] <- mats[[k]][idx]
  tibble::as_tibble(out)
}

#' Set up a progress bar for the pairwise functions
#' @noRd
pairwise_progress <- function(.progress, n) {
  if (!.progress || n < 2) return(NULL)
  utils::txtProgressBar(min = 0, max = n, initial = 0, style = 3)
}
