test_that("cluster moments reuse the fitted basis and weight order", {
  skip_if_not_installed("XtX", "0.0.1.6")
  set.seed(178)
  d <- data.frame(x = rnorm(600), y = rnorm(600), w = runif(600),
                  f = factor(sample(letters[1:4], 600, TRUE)))
  id <- sample(rep(1:10, 60))
  m <- lm(y ~ x * f + offset(x/2), d, weights = w,
          contrasts = list(f = "contr.sum"))
  X <- model.matrix(m)
  y <- d$y - m$offset
  G <- fwb:::cluster_gram(m, X, y, d$w, id, 10L)
  expect_equal(dim(G), c(ncol(X) * (ncol(X) + 1), 10))
  for (u in list(rexp(10), sample(0:3, 10, TRUE))) {
    want <- lm.wfit(X, y, d$w * u[id])$coefficients
    expect_equal(fwb:::cluster_coef(G, u, ncol(X)), unname(want), tolerance = 1e-9)
  }
  expect_null(fwb:::cluster_gram(m, X, y, 1, seq_len(nrow(X)), nrow(X)))
})

test_that("a lost factor level uses QR for that draw without redrawing", {
  skip_if_not_installed("XtX", "0.0.1.6")
  set.seed(593)
  id <- rep(1:5, each = 40)
  d <- data.frame(y = rnorm(200), x = rnorm(200), f = factor(id == 1))
  fit <- lm(y ~ f + x, d)
  draws <- rbind(c(0, 2, 1, 1, 1), c(1, 1, 2, 0, 1))
  bf <- fwb:::make.bootfit(fit, id, NULL, FALSE, fwb:::make_gen_weights("multinom"),
                            coef, environment(), w_all = draws)
  G <- environment(bf)$G
  expect_false(is.null(G))
  expect_null(fwb:::cluster_coef(G, draws[1, ], 3L))
  expect_false(is.null(fwb:::cluster_coef(G, draws[2, ], 3L)))
  for (i in 1:2) {
    expected <- lm.wfit(model.matrix(fit), d$y, draws[i, id])$coefficients
    expect_equal(unname(bf(i)), unname(expected), tolerance = 1e-9)
  }
})

test_that("ill-conditioned normal equations fall back to QR", {
  A <- diag(c(1, 1e-12, 1))
  expect_null(fwb:::cluster_coef(matrix(A[1:2, ], 6, 1), 1, 2L))
})

test_that("trained numeric bases work with and without a stored model frame", {
  skip_if_not_installed("XtX", "0.0.1.6")
  set.seed(120)
  d <- data.frame(x = rnorm(300), y = rnorm(300))
  id <- rep(1:6, 50)
  u <- rexp(6)
  for (store in c(TRUE, FALSE)) {
    fit <- lm(y ~ poly(x, 3), d, model = store, x = TRUE)
    X <- model.matrix(fit)
    G <- fwb:::cluster_gram(fit, X, d$y, 1, id, 6L)
    expect_false(is.null(G))
    want <- lm.wfit(X, d$y, u[id])$coefficients
    expect_equal(fwb:::cluster_coef(G, u, ncol(X)), unname(want), tolerance = 1e-9)
  }
})
