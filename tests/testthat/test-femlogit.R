test_that("likelihood, gradient and Hessian agree with brute-force enumeration", {
  skip_if_not_installed("numDeriv")
  d <- sim_data(n = 40, t = 4)
  fit <- suppressMessages(femlogit(y ~ x1 + x2, d, "id", baseoutcome = 1))
  expect_true(fit$converged)
  expect_equal(fit$loglik, naive_loglik(coef(fit), d, c("x1", "x2")), tolerance = 1e-10)
  expect_lt(max(abs(numDeriv::grad(naive_loglik, coef(fit), d = d, xvars = c("x1", "x2")))), 1e-5)
  Hn <- numDeriv::hessian(naive_loglik, coef(fit), d = d, xvars = c("x1", "x2"))
  expect_equal(unname(vcov(fit)), solve(-Hn), tolerance = 1e-6)
  # at a point away from the maximum
  ss_fit <- suppressWarnings(suppressMessages(
    femlogit(y ~ x1 + x2, d, "id", baseoutcome = 1, control = list(maxit = 0))))
  expect_equal(ss_fit$loglik, naive_loglik(coef(ss_fit), d, c("x1", "x2")), tolerance = 1e-10)
  expect_equal(unname(ss_fit$gradient),
               numDeriv::grad(naive_loglik, coef(ss_fit), d = d, xvars = c("x1", "x2")),
               tolerance = 1e-6)
})

test_that("two outcomes reproduce the conditional (fixed-effects) logit", {
  skip_if_not_installed("survival")
  d <- sim_data()
  d$yb <- as.integer(d$y == 2)
  fit <- suppressMessages(femlogit(yb ~ x1 + x2, d, "id", baseoutcome = 0))
  suppressPackageStartupMessages(library(survival))
  cl <- clogit(yb ~ x1 + x2 + strata(id), data = d, method = "exact")
  expect_equal(unname(coef(fit)), unname(coef(cl)), tolerance = 1e-6)
  expect_equal(unname(vcov(fit)), unname(vcov(cl)), tolerance = 1e-6)
  expect_equal(fit$loglik, cl$loglik[2], tolerance = 1e-8)
  expect_equal(fit$ll_0, cl$loglik[1], tolerance = 1e-8)
})

test_that("results do not depend on base outcome, row order or outcome coding", {
  d <- sim_data()
  f1 <- suppressMessages(femlogit(y ~ x1 + x2, d, "id", baseoutcome = 1))
  f3 <- suppressMessages(femlogit(y ~ x1 + x2, d[sample(nrow(d)), ], ~id, baseoutcome = 3))
  expect_equal(f1$loglik, f3$loglik, tolerance = 1e-9)
  expect_equal(unname(coef(f1)["2:x1"] - coef(f1)["3:x1"]), unname(coef(f3)["2:x1"]),
               tolerance = 1e-6)
  d$yf <- factor(d$y, labels = c("a", "b c", "d"))
  ff <- suppressMessages(femlogit(yf ~ x1 + x2, d, "id", baseoutcome = "a"))
  expect_equal(unname(coef(ff)), unname(coef(f1)), tolerance = 1e-8)
  expect_equal(names(coef(ff)), c("b_c:x1", "b_c:x2", "d:x1", "d:x2"))
  # default base outcome is the most frequent one
  expect_equal(suppressMessages(femlogit(y ~ x1, d, "id"))$baseout,
               as.integer(names(which.max(table(d$y)))))
})

test_that("groups without variation are dropped and ll_0 is -ln(#permutations)", {
  d <- data.frame(id = rep(1:4, each = 3), y = c(1, 1, 1, 1, 2, 3, 1, 1, 2, 2, 2, 2),
                  x = c(0.3, 1, 2, 0.1, 5, 2, 3, 1, 1.5, 0, 1, 4))
  expect_message(fit <- femlogit(y ~ x, d, "id", baseoutcome = 1), "2 groups \\(6 obs\\) dropped")
  expect_equal(fit$N, 6L)
  expect_equal(fit$N_group, 2L)
  expect_equal(fit$ll_0, -(log(6) + log(3)))
  null <- suppressMessages(femlogit(y ~ 1, d, "id"))
  expect_equal(null$loglik, null$ll_0)
  expect_length(coef(null), 0L)
  expect_output(print(null), "base outcome")
  expect_error(femlogit(y ~ x, d[d$id %in% c(1, 4), ], "id"), "does not vary in any group")
})

test_that("variables without within-group variance or collinear ones are omitted", {
  d <- sim_data()
  d$z <- rep(rnorm(max(d$id)), each = 4)
  d$x3 <- d$x1 + 2 * d$x2 + d$z
  msgs <- testthat::capture_messages(
    fit <- femlogit(y ~ x1 + z + x2 + x3, d, "id", baseoutcome = 1))
  expect_true(any(grepl("z omitted because of no within-group variance", msgs)))
  expect_true(any(grepl("x3 omitted because of collinearity", msgs)))
  expect_setequal(fit$omitted, c("z", "x3"))
  ref <- suppressMessages(femlogit(y ~ x1 + x2, d, "id", baseoutcome = 1))
  expect_equal(unname(coef(fit)), unname(coef(ref)), tolerance = 1e-8)
})

test_that("constraints", {
  d <- sim_data()
  # zero constraints = dropping the variable
  f0 <- suppressMessages(femlogit(y ~ x1 + x2, d, "id", baseoutcome = 1,
                                  constraints = c("2:x2 = 0", "[3]x2 = 0")))
  fr <- suppressMessages(femlogit(y ~ x1, d, "id", baseoutcome = 1))
  expect_equal(unname(coef(f0)[c("2:x1", "3:x1")]), unname(coef(fr)), tolerance = 1e-7)
  expect_equal(unname(coef(f0)[c("2:x2", "3:x2")]), c(0, 0))
  expect_equal(f0$loglik, fr$loglik, tolerance = 1e-9)
  expect_equal(unname(vcov(f0)[c(1, 3), c(1, 3)]), unname(vcov(fr)), tolerance = 1e-7)
  expect_equal(f0$chi2type, "Wald")
  expect_equal(f0$df_m, 2L)
  expect_true(is.na(f0$r2_p))
  # general linear constraint with non-zero right-hand side, string and matrix form
  fs <- suppressMessages(femlogit(y ~ x1 + x2, d, "id", baseoutcome = 1,
                                  constraints = "2 * 2:x1 + 3:x1 = 0.5"))
  expect_equal(unname(2 * coef(fs)["2:x1"] + coef(fs)["3:x1"]), 0.5, tolerance = 1e-10)
  fm <- suppressMessages(femlogit(y ~ x1 + x2, d, "id", baseoutcome = 1,
                                  constraints = rbind(c(2, 0, 1, 0, 0.5))))
  expect_equal(coef(fs), coef(fm), tolerance = 1e-10)
  # first-order condition: the gradient is a multiple of the constraint row
  g <- unname(fs$gradient)
  expect_equal(g[c(2, 4)], c(0, 0), tolerance = 1e-5)
  expect_equal(g[1], 2 * g[3], tolerance = 1e-5)
  full <- suppressMessages(femlogit(y ~ x1 + x2, d, "id", baseoutcome = 1))
  expect_lt(fs$loglik, full$loglik)
  # redundant / conflicting / malformed constraints
  msgs <- testthat::capture_messages(
    femlogit(y ~ x1 + x2, d, "id", baseoutcome = 1,
             constraints = c("2:x2 = 0", "2 * 2:x2 = 0")))
  expect_true(any(grepl("redundant", msgs)))
  expect_error(suppressMessages(femlogit(y ~ x1 + x2, d, "id", baseoutcome = 1,
                                         constraints = c("2:x2 = 0", "2:x2 = 1"))), "conflicts")
  expect_error(suppressMessages(femlogit(y ~ x1 + x2, d, "id", baseoutcome = 1,
                                         constraints = "2:nope = 0")), "cannot interpret")
  expect_error(suppressMessages(femlogit(y ~ x1 + x2, d, "id", baseoutcome = 1,
                                         constraints = "2:x1 * 3:x1 = 0")), "not linear")
})

test_that("robust variance is the sandwich of group scores", {
  d <- sim_data()
  f <- suppressMessages(femlogit(y ~ x1 + x2, d, "id", baseoutcome = 1))
  r <- suppressMessages(femlogit(y ~ x1 + x2, d, "id", baseoutcome = 1, robust = TRUE))
  expect_equal(coef(f), coef(r))
  expect_equal(r$vcov_modelbased, vcov(f))
  N <- f$N_group
  expect_equal(unname(vcov(r)),
               unname(N / (N - 1) * vcov(f) %*% crossprod(f$scores) %*% vcov(f)),
               tolerance = 1e-10)
  expect_equal(r$chi2type, "Wald")
  expect_equal(r$chi2, as.numeric(coef(r) %*% solve(vcov(r), coef(r))), tolerance = 1e-8)
})

test_that("methods work", {
  d <- sim_data()
  d$f <- factor(rep(c("a", "b", "c", "a"), length.out = nrow(d)))
  fit <- suppressMessages(femlogit(y ~ x1 + f, d, "id", baseoutcome = 1, or = TRUE))
  s <- summary(fit)
  expect_equal(colnames(s$coefficients)[1], "Odds Ratio")
  expect_equal(unname(s$coefficients[, 1]), unname(exp(coef(fit))))
  expect_equal(unname(summary(fit, or = FALSE)$coefficients[, 2]), unname(sqrt(diag(vcov(fit)))))
  expect_output(print(fit), "Fixed-effects multinomial logistic regression")
  expect_equal(nobs(fit), fit$N)
  expect_equal(dim(confint(fit)), c(6L, 2L))
  xb <- predict(fit, newdata = d[1:5, ])
  B <- matrix(coef(fit), ncol = 2)
  expect_equal(unname(xb[, 1]),
               as.vector(cbind(d$x1[1:5], d$f[1:5] == "b", d$f[1:5] == "c") %*% B[, 1]))
  expect_s3_class(logLik(fit), "logLik")
})

test_that("shipped example data give stable results", {
  fit <- suppressMessages(femlogit(y ~ x1 + x2, femlogitid, "id"))
  expect_equal(fit$baseout, 0L)
  expect_equal(fit$N, 369L)
  expect_equal(fit$N_group, 66L)
  expect_equal(fit$loglik, -306.12487, tolerance = 1e-7)
  expect_equal(unname(coef(fit)),
               c(0.4431, 0.089134, -0.211025, 0.043417, -0.457091, 0.031466),
               tolerance = 1e-5)
})
