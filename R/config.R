#' Center and L2-normalize columns of a matrix
#'
#' @param x A numeric matrix.
#' @return A matrix with each column centered (mean = 0) and scaled to unit L2 norm.
#'
center_scale <- function(x) {
    x_centered <- t(t(x) - colMeans(x))
    norms <- sqrt(colSums(x_centered^2))
    norms[norms == 0] <- 1
    t(t(x_centered) / norms)
}

#' Fast Pearson (Spearman) correlation via BLAS crossprod
#'
#' @param x A numeric matrix. Sparse matrices are converted to dense.
#' @param y An optional numeric matrix. If NULL, computes correlations among columns of x.
#' @param method Character string specifying the method: "pearson" (default) or "spearman".
#' @param ... Currently unused.
#'
#' @return A Pearson correlation matrix. NA entries (e.g., zero-variance columns) are kept 
#'   (which never happened in theory). Does not handle missing values.
#'
mycor <- function(x, y = NULL, method = c("pearson", "spearman"), ...) {
    method <- match.arg(method)
    if (inherits(x, "sparseMatrix")) x <- as.matrix(x)
    if (inherits(y, "sparseMatrix")) y <- as.matrix(y)

    if (method == "spearman") x <- apply(x, 2, rank, na.last = "keep")
    x <- center_scale(x)

    if (is.null(y)) {
        obj <- crossprod(x)
    } else {
        if (method == "spearman") y <- apply(y, 2, rank, na.last = "keep")
        y <- center_scale(y)
        obj <- crossprod(x, y)
    }

    # obj[is.na(obj)] <- 0 # keep na if exists
    obj
}

#' Critical index
#'
#' @param n sample size
#' @param Sd standard deviation
#' @param pcc_in pcc inside the group
#' @param pcc_out pcc outside the group
#'
#' @return An integer vector of critical indices.
#'
CI <- function(n, Sd, pcc_in, pcc_out) {
    ci <- sqrt(n) * Sd * pcc_in / pcc_out # the original formula comes when n = 1
    ci[!is.finite(ci)] <- 0
    ci
}

#' to print the process information
#'
#' @param ... parameters of function cat
#' @param quiet not execute function cat
#'
#'
mycat <- function(..., quiet = FALSE) {
    if (!quiet) {
        cat(...)

        # Ensure compatibility with Jupyter Notebook by forcing output flush
        tryCatch(
            flush.console(), 
            error = function(e) {}
        )
    }
}

#' Detect if the operating system is Windows
#'
#' @return Logical. TRUE if Windows, FALSE otherwise.
#' 
is_windows_os <- function() {
    tolower(Sys.info()["sysname"]) == "windows"
}

#' Convert gene pair indices to flat vector index (for as.dist output)
#'
#' @param i integer vector representing the row indices of gene pairs
#' @param j integer vector representing the column indices of gene pairs
#' @param N the total number of genes (dimension of the original square matrix)
#'
#' @return An integer vector of positions in the flat correlation vector.
#'
idx2flat <- function(i, j, N) {
    r <- pmax(i, j)
    c <- pmin(i, j)
    as.integer((c - 1L) * N - (c * (c - 1L)) / 2L + r - c)
}

#' Check if a value is a finite integer
#'
#' @param x the value to check
#' @param positive also checks if x > 0, default FALSE
#'
#' @return Logical. TRUE if x is an integer (and positive if required), FALSE otherwise.
#'
is_integer <- function(x, positive=FALSE) {
    if (is.null(x)) return(FALSE)
    if (is.na(x) || is.logical(x) || is.infinite(x)) return(FALSE)

    (x %% 1 == 0) && (ifelse(positive, x>0, TRUE))
}
