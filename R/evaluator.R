# Likelihood evaluator.
# Translation of femlogit_eval_gf2() in mata_eval_moptgf2.mata.
#
# For group i with outcome sequence y_i the conditional log likelihood is
#   lnf_i = A_i - ln(B_i),
#   A_i   = sum_t x_it b_{y_it},
#   B_i   = sum over all distinct permutations u of y_i of exp(sum_t x_it b_{u_t}).
# The Mata evaluator loops over groups and permutations at every call. Here
# the row vector Z2 = sum_t 1(u_t = j) x_it of every permutation (which does
# not depend on b) is computed once, so that Z1 = exp(Z2 b) and the sums
# B (scalar), D = sum Z2*Z1 and E = sum Z2'Z2*Z1 are plain matrix operations.

# All distinct permutations of a multiset given by the counts of each outcome
# (the equivalent of Mata's cvpermute()); rows = permutations, values = index
# of the outcome.
.multiset_perms <- function(counts, cache) {
  key <- paste(counts, collapse = ",")
  hit <- cache[[key]]
  if (!is.null(hit)) return(hit)
  if (sum(counts) == 0L) return(matrix(0L, 1L, 0L))
  parts <- lapply(which(counts > 0L), function(j) {
    cc <- counts
    cc[j] <- cc[j] - 1L
    sub <- .multiset_perms(cc, cache)
    cbind(rep.int(j, nrow(sub)), sub, deparse.level = 0)
  })
  res <- do.call(rbind, parts)
  cache[[key]] <- res
  res
}

# C (observed statistics, one row per group) and Z (one row per group and
# permutation) with the group index of every row of Z.
.femlogit_suffstat <- function(yi, X, id, ng, counts, out2eq) {
  M <- ncol(X)
  J <- length(out2eq)
  K <- (J - 1L) * M
  rows <- split(seq_along(id), id)
  cache <- new.env(hash = TRUE, parent = emptyenv())
  C <- matrix(0, ng, K)
  Zl <- vector("list", ng)
  for (i in seq_len(ng)) {
    r <- rows[[i]]
    Xi <- X[r, , drop = FALSE]
    perms <- .multiset_perms(counts[i, ], cache)
    Zi <- matrix(0, nrow(perms), K)
    for (j in seq_len(J)) {
      e <- out2eq[j]
      if (e != 0L && counts[i, j] > 0L) {       # exclude base outcome
        cols <- (e - 1L) * M + seq_len(M)
        C[i, cols] <- colSums(Xi[yi[r] == j, , drop = FALSE])
        Zi[, cols] <- (perms == j) %*% Xi
      }
    }
    Zl[[i]] <- Zi
  }
  np <- vapply(Zl, nrow, 1L)
  list(C = C, Z = do.call(rbind, Zl), grp = rep.int(seq_len(ng), np), ng = ng)
}

# todo = 0: log likelihood; 1: + scores/gradient; 2: + Hessian
.femlogit_eval <- function(b, ss, todo = 2L) {
  eta <- as.vector(ss$Z %*% b)
  mx <- as.vector(tapply(eta, ss$grp, max))        # for a stable ln(sum(exp()))
  z1 <- exp(eta - mx[ss$grp])
  B <- as.vector(rowsum(z1, ss$grp, reorder = FALSE))
  lnf <- as.vector(ss$C %*% b) - (mx + log(B))
  res <- list(ll = sum(lnf), lnf = lnf)
  if (todo > 0L) {
    w <- z1 / B[ss$grp]
    DB <- rowsum(ss$Z * w, ss$grp, reorder = FALSE)   # D / B
    res$S <- ss$C - DB
    res$g <- colSums(res$S)
    if (todo == 2L) {
      # H = sum_i (D'D / B^2 - E / B)
      res$H <- crossprod(DB) - crossprod(ss$Z * sqrt(w))
    }
  }
  res
}

# Slopes of a pooled multinomial logit (with constants) as starting values;
# zeros if that fit fails.
.pooled_mlogit_init <- function(yi, X, ibase, nout, maxit = 25L) {
  M <- ncol(X)
  eq <- seq_len(nout)[-ibase]
  zero <- numeric((nout - 1L) * M)
  X1 <- cbind(X, 1)
  p1 <- M + 1L
  Y <- outer(yi, eq, "==") + 0
  theta <- matrix(0, p1, nout - 1L)
  fit <- tryCatch({
    llold <- -Inf
    for (it in seq_len(maxit)) {
      eta <- X1 %*% theta
      den <- 1 + rowSums(exp(eta))
      P <- exp(eta) / den
      ll <- sum(Y * eta) - sum(log(den))
      g <- as.vector(crossprod(X1, Y - P))
      H <- matrix(0, p1 * (nout - 1L), p1 * (nout - 1L))
      for (j in seq_len(nout - 1L)) for (l in seq_len(j)) {
        w <- if (j == l) P[, j] * (1 - P[, j]) else -P[, j] * P[, l]
        blk <- crossprod(X1, X1 * w)
        H[(j - 1L) * p1 + seq_len(p1), (l - 1L) * p1 + seq_len(p1)] <- blk
        H[(l - 1L) * p1 + seq_len(p1), (j - 1L) * p1 + seq_len(p1)] <- blk
      }
      if (!is.finite(ll) || abs(ll - llold) < 1e-8 * (abs(ll) + 1)) break
      llold <- ll
      theta <- theta + matrix(solve(H, g), p1)
    }
    as.vector(theta[seq_len(M), , drop = FALSE])
  }, error = function(e) zero)
  if (any(!is.finite(fit)) || max(abs(fit)) > 50) zero else fit
}

# Newton-Raphson with step halving (Stata: technique(nr)). In non-concave
# regions the Hessian is modified (default) or, with difficult, a hybrid of
# Newton and steepest-ascent steps is used.
.newton_raphson <- function(fn, par, control, difficult, crit) {
  ev <- fn(par)
  if (!is.finite(ev$ll)) {
    par[] <- 0
    ev <- fn(par)
  }
  ilog <- ev$ll
  say <- function(it, ll, note = "") {
    if (control$trace) cat(sprintf("Iteration %d:   %s = %.5f%s\n", it, crit, ll, note))
  }
  say(0L, ev$ll)
  converged <- FALSE
  it <- 0L
  while (it < control$maxit) {
    dir <- .nr_direction(ev$gc, ev$Hc, difficult)
    step <- 1
    repeat {
      new <- par + step * dir$d
      evn <- fn(new, 0L)
      if (is.finite(evn$ll) && evn$ll >= ev$ll - 1e-12 * abs(ev$ll)) break
      step <- step / 2
      if (step < 1e-10) break
    }
    if (step < 1e-10) {             # no improvement possible
      new <- par
    }
    evn <- fn(new)
    it <- it + 1L
    ilog <- c(ilog, evn$ll)
    dirn <- .nr_direction(evn$gc, evn$Hc, difficult)
    say(it, evn$ll, if (!dir$concave) "  (not concave)" else if (step < 1) "  (backed up)" else "")
    dpar <- max(abs(new - par) / (abs(par) + 1))
    dval <- abs(evn$ll - ev$ll) / (abs(ev$ll) + 1)
    par <- new
    ev <- evn
    if (dirn$concave && dirn$scaled_grad < control$nrtol &&
        (dpar <= control$ptol || dval <= control$vtol)) {
      converged <- TRUE
      break
    }
    if (step < 1e-10) break
  }
  list(par = par, ev = ev, iterations = it, converged = converged, ilog = ilog)
}

.nr_direction <- function(g, H, difficult) {
  R <- suppressWarnings(tryCatch(chol(-H), error = function(e) NULL))
  if (!is.null(R)) {
    d <- backsolve(R, forwardsolve(t(R), g))
    return(list(d = d, concave = TRUE, scaled_grad = sum(g * d)))
  }
  eg <- eigen(-H, symmetric = TRUE)
  tol <- max(abs(eg$values)) * 1e-8
  if (difficult) {
    # hybrid: Newton step in the concave subspace, steepest ascent elsewhere
    good <- eg$values > tol
    gv <- as.vector(crossprod(eg$vectors, g))
    sc <- ifelse(good, 1 / ifelse(good, eg$values, 1), 1 / max(eg$values[good], 1))
    d <- as.vector(eg$vectors %*% (gv * sc))
  } else {
    # modified Marquardt: add a ridge until -H is positive definite
    lam <- max(tol, -min(eg$values) + tol)
    repeat {
      R <- suppressWarnings(tryCatch(chol(-H + diag(lam, length(g))),
                                     error = function(e) NULL))
      if (!is.null(R)) break
      lam <- lam * 10
    }
    d <- backsolve(R, forwardsolve(t(R), g))
  }
  list(d = d, concave = FALSE, scaled_grad = Inf)
}
