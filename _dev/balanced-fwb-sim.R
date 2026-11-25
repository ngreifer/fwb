## Monte Carlo error of FWB summaries: standard vs. balanced (RAS/Sinkhorn) vs. recentered.
## Fixed data set; repeat the bootstrap `nrep` times and look at the spread of each summary.

args <- commandArgs(trailingOnly = TRUE)
nrep <- if (length(args) > 0L) as.integer(args[1L]) else 400L
n <- if (length(args) > 1L) as.integer(args[2L]) else 50L
R <- 999L

set.seed(20261119)
x <- rlnorm(n, 0, 1)
ord <- order(x)
xs <- x[ord]

## Statistics as functions of an R x n weight matrix (rows sum to n)
stat_mat <- function(W) {
  m <- drop(W %*% x) / n
  v <- drop(W %*% x^2) / n - m^2
  cw <- matrixStats::rowCumsums(W[, ord, drop = FALSE])
  med <- xs[max.col(cw >= n / 2, ties.method = "first")]
  cbind(mean = m, sd = sqrt(v), median = med)
}

sinkhorn <- function(W, tol = 1e-10, max_iter = 1000L) {
  R <- nrow(W)
  n <- ncol(W)
  for (it in seq_len(max_iter)) {
    W <- W * (R / colSums(W))[col(W)]
    W <- W * (n / rowSums(W))
    if (max(abs(colSums(W) - R)) < tol * R) break
  }
  attr(W, "iter") <- it
  W
}

gen_exp <- function() {
  W <- matrix(rexp(n * R), R, n)
  W / rowMeans(W)
}

gen_mn <- function(balanced = FALSE) {
  i <- if (balanced) sample(rep.int(seq_len(n), R)) else sample.int(n, n * R, replace = TRUE)
  dim(i) <- c(R, n)
  t(apply(i, 1L, tabulate, nbins = n))
}

t0 <- stat_mat(matrix(1, 1L, n))[1L, ]

summ <- function(W, recenter = FALSE) {
  tt <- stat_mat(W)
  ref <- if (recenter) stat_mat(matrix(colMeans(W), 1L))[1L, ] else t0
  z0 <- qnorm(colMeans(sweep(tt, 2L, t0, `<`)))
  bc <- sapply(seq_along(t0), function(j) quantile(tt[, j], pnorm(2 * z0[j] + qnorm(c(.025, .975))), type = 6))
  rbind(bias = colMeans(tt) - ref,
        se = matrixStats::colSds(tt),
        q025 = matrixStats::colQuantiles(tt, probs = .025, type = 6),
        q975 = matrixStats::colQuantiles(tt, probs = .975, type = 6),
        p0 = colMeans(sweep(tt, 2L, t0, `<`)),
        bcL = bc[1L, ], bcU = bc[2L, ])
}

methods <- c("fwb", "fwb_bal", "fwb_rec", "mn", "mn_bal", "mn_rec")
res <- array(NA_real_, c(nrep, length(methods), 7L, 3L),
             dimnames = list(NULL, methods, c("bias", "se", "q025", "q975", "p0", "bcL", "bcU"),
                             c("mean", "sd", "median")))
iters <- integer(nrep)

for (r in seq_len(nrep)) {
  W <- gen_exp()
  Wb <- sinkhorn(W)
  iters[r] <- attr(Wb, "iter")
  res[r, "fwb", , ] <- summ(W)
  res[r, "fwb_bal", , ] <- summ(Wb)
  res[r, "fwb_rec", , ] <- summ(W, recenter = TRUE)
  M <- gen_mn()
  res[r, "mn", , ] <- summ(M)
  res[r, "mn_bal", , ] <- summ(gen_mn(TRUE))
  res[r, "mn_rec", , ] <- summ(M, recenter = TRUE)
}

## "Ideal" (R -> infinity) values from one very long standard run of each scheme
big <- function(gen, k = 200L) {
  tt <- do.call(rbind, lapply(seq_len(k), function(i) stat_mat(gen())))
  z0 <- qnorm(colMeans(sweep(tt, 2L, t0, `<`)))
  bc <- sapply(seq_along(t0), function(j) quantile(tt[, j], pnorm(2 * z0[j] + qnorm(c(.025, .975))), type = 6))
  rbind(bias = colMeans(tt) - t0,
        se = matrixStats::colSds(tt),
        q025 = matrixStats::colQuantiles(tt, probs = .025, type = 6),
        q975 = matrixStats::colQuantiles(tt, probs = .975, type = 6),
        p0 = colMeans(sweep(tt, 2L, t0, `<`)),
        bcL = bc[1L, ], bcU = bc[2L, ])
}
ideal_fwb <- big(gen_exp)
ideal_mn <- big(gen_mn)

saveRDS(list(res = res, iters = iters, ideal_fwb = ideal_fwb, ideal_mn = ideal_mn,
             n = n, R = R, nrep = nrep),
        sprintf("balsim_n%d.rds", n))

## Efficiency (MC variance of standard / MC variance of method), and
## mean deviation from the ideal value in units of the standard method's MC SD
eff <- function(base, m) {
  apply(res[, base, , ], c(2, 3), var) / apply(res[, m, , ], c(2, 3), var)
}
off <- function(base, m, ideal) {
  (apply(res[, m, , ], c(2, 3), mean) - ideal) /
    (apply(res[, base, , ], c(2, 3), sd) / sqrt(nrep))
}

cat(sprintf("n = %d, R = %d, reps = %d; Sinkhorn iterations: median %d, max %d\n\n",
            n, R, nrep, as.integer(median(iters)), max(iters)))
for (m in c("fwb_bal", "fwb_rec")) {
  cat("Efficiency vs fwb:", m, "\n"); print(round(eff("fwb", m), 2))
}
for (m in c("mn_bal", "mn_rec")) {
  cat("Efficiency vs mn:", m, "\n"); print(round(eff("mn", m), 2))
}
cat("\nSystematic offset from ideal, in standard-run MC standard errors (|z| > 3 is suspicious)\n")
for (m in c("fwb", "fwb_bal", "fwb_rec")) {
  cat(m, "\n"); print(round(off("fwb", m, ideal_fwb), 1))
}
for (m in c("mn", "mn_bal")) {
  cat(m, "\n"); print(round(off("mn", m, ideal_mn), 1))
}
