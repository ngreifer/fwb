# Each column stacks vec(X' W_g X) and X' W_g y in cluster code order.
cluster_gram <- function(fit, x, y, w, id, nc) {
  p <- ncol(x)
  # Keep the table no larger than the augmented observations it replaces.
  if (p < 1L || as.double(p) * nc > nrow(x) ||
      length(y) != nrow(x) || !is.null(dim(y)) ||
      !(length(w) %in% c(1L, nrow(x))) ||
      !requireNamespace("XtX", quietly = TRUE)) {
    return(NULL)
  }

  # Older XtX versions or unsupported layouts can still use the QR path.
  tryCatch({
    # Use the fitted basis, including trained transforms and factor contrasts.
    # Without a stored model frame, reuse the matrix from the validation refit.
    z <- if (is.null(fit$model)) XtX::design_matrix(unname(x)) else XtX::design_matrix(fit)
    if (!identical(dim(z), dim(x)) ||
        (!is.null(fit$model) && !identical(colnames(z), colnames(x)))) return(NULL)

    w <- rep_len(w, nrow(x))
    G <- crossprod(z, by = id, weights = w)
    h <- XtX::design_statistic(z, by = id, weights = w * y)
    if (!identical(dim(G), c(p, p, nc)) || !identical(dim(h), c(nc, p)) ||
        !all(is.finite(G)) || !all(is.finite(h))) return(NULL)
    dim(G) <- c(p * p, nc)
    rbind(G, t(h))
  }, error = function(e) NULL)
}

# Normal equations square the condition number. If Cholesky fails or the
# Gram has lost too much precision, let the original pivoted QR handle
# this draw, including its NA and coefficient-order conventions.
cluster_coef <- function(G, u, p) {
  A <- G %*% u
  dim(A) <- c(p, p + 1L)
  j <- seq_len(p)
  R <- tryCatch(chol(A[j, j, drop = FALSE]), error = function(e) NULL)
  if (is.null(R)) return(NULL)
  rc <- rcond(R, triangular = TRUE)
  if (!is.finite(rc) || rc^2 <= sqrt(.Machine$double.eps)) return(NULL)
  b <- backsolve(R, forwardsolve(t(R), A[j, p + 1L]))
  if (all(is.finite(b))) b
}
