# Columns of the result are vec([X,y]' W_g [X,y]) in cluster code order.
# Use the actual fitted matrix to preserve contrasts and transformed terms.
cluster_gram <- function(x, y, w, id, nc) {
  q <- ncol(x) + 1L
  # Keep the table no larger than the augmented observations it replaces.
  if (q < 2L || as.double(q) * nc > nrow(x) ||
      length(y) != nrow(x) || !is.null(dim(y)) ||
      !(length(w) %in% c(1L, nrow(x))) ||
      !requireNamespace("XtX", quietly = TRUE)) {
    return(NULL)
  }

  # Older XtX versions or unsupported layouts can still use the QR path.
  tryCatch({
    z <- XtX::design_matrix(unname(cbind(x, y)))
    G <- crossprod(z, by = id, weights = rep_len(w, nrow(x)))
    if (!identical(dim(G), c(q, q, nc)) || !all(is.finite(G))) return(NULL)
    dim(G) <- c(q * q, nc)
    G
  }, error = function(e) NULL)
}

# Normal equations square the condition number. If Cholesky fails or the
# Gram has lost too much precision, let the original pivoted QR handle
# this draw, including its NA and coefficient-order conventions.
cluster_coef <- function(G, u, p) {
  A <- G %*% u
  dim(A) <- c(p + 1L, p + 1L)
  j <- seq_len(p)
  R <- tryCatch(chol(A[j, j, drop = FALSE]), error = function(e) NULL)
  if (is.null(R)) return(NULL)
  rc <- rcond(R, triangular = TRUE)
  if (!is.finite(rc) || rc^2 <= sqrt(.Machine$double.eps)) return(NULL)
  b <- backsolve(R, forwardsolve(t(R), A[j, p + 1L]))
  if (all(is.finite(b))) b
}
