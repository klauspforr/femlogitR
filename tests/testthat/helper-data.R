sim_data <- function(n = 120, t = 4, seed = 42) {
  set.seed(seed)
  d <- data.frame(id = rep(seq_len(n), each = t), x1 = rnorm(n * t), x2 = rnorm(n * t))
  a2 <- rep(rnorm(n), each = t)
  a3 <- rep(rnorm(n), each = t)
  u <- cbind(0, a2 + d$x1 - 0.5 * d$x2, a3 - d$x1 + 0.5 * d$x2) -
    log(-log(matrix(runif(3 * n * t), ncol = 3)))
  d$y <- max.col(u)
  d
}

# Stata data sets of the original examples are not redistributed. Point
# FEMLOGIT_DATA_DIR to a folder holding elections.dta / estatus.dta
# (from https://www.stata-press.com/data/mlmus3/ and .../data/r17/).
ref_data <- function(file) {
  dir <- Sys.getenv("FEMLOGIT_DATA_DIR", "")
  path <- file.path(dir, file)
  testthat::skip_if(dir == "" || !file.exists(path), paste(file, "not available"))
  testthat::skip_if_not_installed("haven")
  path
}

# independent, slow evaluation of the conditional log likelihood:
# enumerate all T! orderings of a group and keep the distinct ones
naive_loglik <- function(b, d, xvars, base = 1L) {
  J <- max(d$y)
  B <- matrix(0, length(xvars), J)
  B[, -base] <- b
  total <- 0
  for (g in split(d, d$id)) {
    if (length(unique(g$y)) == 1L) next
    n <- nrow(g)
    eta <- as.matrix(g[xvars]) %*% B
    idx <- as.matrix(expand.grid(rep(list(seq_len(n)), n)))
    idx <- idx[apply(idx, 1L, function(r) !anyDuplicated(r)), , drop = FALSE]
    perms <- unique(matrix(g$y[idx], ncol = n))
    den <- sum(apply(perms, 1L, function(u) exp(sum(eta[cbind(seq_len(n), u)]))))
    total <- total + sum(eta[cbind(seq_len(n), g$y)]) - log(den)
  }
  total
}
