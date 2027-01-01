context("test-seqg-vcov")

make_data <- function(n) {
  a <- rnorm(n)
  x <- rnorm(n)
  z <- 0.5 * a + 0.5 * x + rnorm(n)
  m <- 0.8 * a + 0.6 * z + 0.3 * x + rnorm(n)
  y <- 1 + 0.5 * a + m + 0.7 * z + 0.4 * x + rnorm(n) * (0.5 + abs(a))
  data.frame(y, a, x, z, m, w = runif(n, 0.5, 2))
}

## joint sandwich for the two sets of stacked moment conditions
stacked_se <- function(d, w = rep(1, nrow(d))) {
  W <- cbind(1, d$a, d$x, d$z, d$m)
  V <- cbind(1, d$a, d$x)
  first <- lm.wfit(W, d$y, w)
  second <- lm.wfit(V, d$y - d$m * first$coefficients[5], w)
  psi <- cbind(W * w * first$residuals, V * w * second$residuals)
  bread <- matrix(0, 8, 8)
  bread[1:5, 1:5] <- crossprod(W, w * W)
  bread[6:8, 5] <- crossprod(V, w * d$m)
  bread[6:8, 6:8] <- crossprod(V, w * V)
  binv <- solve(bread)
  vc <- binv %*% crossprod(psi) %*% t(binv) * nrow(d) / (nrow(d) - 3)
  sqrt(diag(vc))[6:8]
}

test_that("standard errors account for the estimated first stage", {
  set.seed(1)
  d <- make_data(400)
  fit <- sequential_g(y ~ a + x | z | m, data = d)
  expect_equal(unname(summary(fit)$coefficients[, 2]), stacked_se(d))
  expect_equal(unname(sqrt(diag(vcov(fit)))), stacked_se(d))

  wfit <- sequential_g(y ~ a + x | z | m, data = d, weights = w)
  expect_equal(unname(summary(wfit)$coefficients[, 2]), stacked_se(d, d$w))
})

test_that("summary works with a redundant first-stage covariate", {
  set.seed(2)
  d <- make_data(200)
  d$z2 <- 2 * d$z
  fit <- sequential_g(y ~ a + x | z + z2 | m, data = d)
  expect_equal(unname(summary(fit)$coefficients[, 2]), stacked_se(d))
})
