# femlogit for R
# Translation of femlogit.ado (version 0.8.3, 16apr2014) and
# mata_eval_moptgf2.mata (version 1.0.0, 16apr2014) by Klaus Pforr.
# Licensed under the GNU Affero General Public License v3.

#' Multinomial logistic regression with fixed effects
#'
#' Fits the multinomial (polytomous) logit model with fixed effects of
#' Chamberlain (1980, p. 231) by conditional maximum likelihood. The
#' unit-specific, alternative-specific constants are removed by conditioning
#' on the observed number of times each outcome was chosen within a group.
#' This is an R translation of the Stata command \code{femlogit}
#' (Pforr 2014).
#'
#' @param formula A model formula \code{depvar ~ indepvars}. The same
#'   independent variables enter every equation. An intercept is never
#'   estimated (it is absorbed by the fixed effects). Unlike the Stata
#'   original, factors and interactions in the formula are expanded as usual.
#'   \code{depvar ~ 1} gives the model without independent variables.
#' @param data A data frame in long format (one row per unit and occasion).
#' @param group The matched-group (panel) identifier: a character vector of
#'   column names of \code{data} or a one-sided formula such as
#'   \code{~ id}. Several variables define groups by their combinations.
#' @param baseoutcome Value (or factor level) of the dependent variable used
#'   as base outcome. Default: the most frequent outcome.
#' @param constraints Optional linear constraints on the coefficients. Either
#'   a character vector of equations in the coefficient names
#'   (\code{"eq:var"}), e.g. \code{"Labour:rldist3 = 0"} or
#'   \code{"Labour:rldist2 = Liberal:rldist3"} (the Stata notation
#'   \code{"[Labour]rldist3 = 0"} is accepted too), or a numeric matrix with
#'   one row per constraint and \code{k + 1} columns \code{[R, r]} meaning
#'   \code{R \%*\% b = r} (like Stata's \code{e(Cns)}).
#' @param robust If \code{TRUE}, use the Huber-White sandwich estimator of the
#'   variance. As in the Stata original this is a heteroskedasticity-robust,
#'   not a panel-robust estimator; the scores are summed within groups.
#' @param difficult If \code{TRUE}, use a "hybrid" step (Newton step in the
#'   concave directions, steepest ascent in the others) in non-concave
#'   regions instead of the default modified Marquardt step.
#' @param or If \code{TRUE}, \code{print} and \code{summary} report odds
#'   ratios by default. This affects the display only.
#' @param control A list of control parameters, see
#'   \code{\link{femlogit_control}}.
#'
#' @details
#' Rows with missing values in any model variable or in \code{group} are
#' dropped. Groups in which the outcome does not vary do not contribute to
#' the conditional likelihood and are dropped. Independent variables without
#' within-group variance, or that are collinear within groups, are omitted.
#'
#' The denominator of the conditional likelihood sums over all distinct
#' permutations of a group's outcome sequence, so computing time and memory
#' grow very quickly with the number of observations per group
#' (\eqn{T_i!/\prod_j k_{ij}!} terms). Groups with more than
#' \code{control$max_perm} permutations stop the estimation.
#'
#' Starting values are the slope coefficients of a pooled multinomial logit,
#' as in the Stata original. The model test is a likelihood-ratio test
#' against the model without independent variables; with constraints or
#' \code{robust = TRUE} it is a Wald test.
#'
#' It is by design impossible to estimate effects on the outcome
#' probabilities, because the fixed effects are not estimated. Only
#' coefficients (log odds ratios) and odds ratios are available.
#'
#' @return An object of class \code{"femlogit"}: a list with, among others,
#' \item{coefficients}{named coefficient vector; names are \code{"eq:var"}.}
#' \item{vcov}{variance-covariance matrix of the estimators.}
#' \item{vcov_modelbased}{model-based variance (only if \code{robust}).}
#' \item{loglik, ll_0}{log likelihood of the model and of the model without
#'   independent variables.}
#' \item{chi2, df_m, p, chi2type}{model test.}
#' \item{r2_p}{McFadden's pseudo R-squared (\code{NA} with constraints).}
#' \item{N, N_group}{observations and groups used.}
#' \item{N_drop, N_group_drop}{observations and groups dropped because the
#'   outcome does not vary within the group.}
#' \item{out, baseout, ibaseout, eqnames}{outcome values, base outcome, its
#'   index, and the equation names.}
#' \item{omitted}{names of omitted independent variables.}
#' \item{gradient, scores, ilog, iterations, converged}{optimization
#'   details.}
#' \item{Cns}{constraint matrix \code{[R, r]}, if constraints were given.}
#'
#' @references
#' Chamberlain, G. (1980). Analysis of covariance with qualitative data.
#' \emph{Review of Economic Studies} 47, 225-238.
#'
#' Pforr, K. (2014). femlogit - Implementation of the multinomial logit model
#' with fixed effects. \emph{The Stata Journal} 14(4), 847-862.
#'
#' @examples
#' set.seed(1)
#' n <- 150; t <- 4
#' d <- data.frame(id = rep(seq_len(n), each = t), x1 = rnorm(n * t),
#'                 x2 = rnorm(n * t))
#' a2 <- rep(rnorm(n), each = t); a3 <- rep(rnorm(n), each = t)
#' u <- cbind(0, a2 + 1 * d$x1 - 0.5 * d$x2, a3 - 1 * d$x1 + 0.5 * d$x2) -
#'   log(-log(matrix(runif(3 * n * t), ncol = 3)))
#' d$y <- max.col(u)
#' fit <- femlogit(y ~ x1 + x2, data = d, group = "id", baseoutcome = 1)
#' summary(fit)
#' summary(fit, or = TRUE)
#'
#' # equal effects of x1 in both equations up to sign
#' femlogit(y ~ x1 + x2, data = d, group = "id", baseoutcome = 1,
#'          constraints = "2:x1 + 3:x1 = 0")
#' @export
femlogit <- function(formula, data, group, baseoutcome = NULL,
                     constraints = NULL, robust = FALSE, difficult = FALSE,
                     or = FALSE, control = femlogit_control()) {
  cl <- match.call()
  control <- do.call(femlogit_control, as.list(control))
  if (missing(group) || is.null(group)) {
    stop("must specify the group (panel) variable", call. = FALSE)
  }
  data <- as.data.frame(data)

  ## ---- variables, missings ------------------------------------------------
  gvars <- if (inherits(group, "formula")) all.vars(group) else as.character(group)
  if (!all(gvars %in% names(data))) {
    stop("group variable(s) not found in data: ",
         paste(setdiff(gvars, names(data)), collapse = ", "), call. = FALSE)
  }
  tt <- stats::terms(formula, data = data)
  if (attr(tt, "response") == 0L) stop("formula needs a dependent variable", call. = FALSE)
  attr(tt, "intercept") <- 1L
  mf <- stats::model.frame(tt, data = data, na.action = stats::na.pass)
  gdat <- data[gvars]
  touse <- stats::complete.cases(mf) & stats::complete.cases(gdat)
  mf <- mf[touse, , drop = FALSE]
  gdat <- gdat[touse, , drop = FALSE]
  if (nrow(mf) == 0L) stop("no observations", call. = FALSE)
  y <- stats::model.response(mf)
  if (is.matrix(y)) stop("the dependent variable must be a single variable", call. = FALSE)
  X <- stats::model.matrix(tt, mf)
  xassign <- attr(X, "assign")
  xcontrasts <- attr(X, "contrasts")
  X <- X[, xassign != 0L, drop = FALSE]
  id <- as.integer(factor(do.call(paste, c(unname(as.list(gdat)), sep = "\r"))))

  ## ---- outcomes and base outcome (following mlogit) -----------------------
  if (is.factor(y)) {
    y <- droplevels(y)
    out <- levels(y)
    yi <- as.integer(y)
  } else {
    out <- sort(unique(y))
    yi <- match(y, out)
  }
  nout <- length(out)
  if (nout < 2L) stop("the dependent variable takes on only one value", call. = FALSE)
  if (is.null(baseoutcome)) {
    ibase <- which.max(tabulate(yi, nout))
  } else {
    ibase <- match(as.character(baseoutcome), as.character(out))
    if (is.na(ibase)) {
      stop("baseoutcome ", baseoutcome, " is not an outcome of the dependent variable",
           call. = FALSE)
    }
  }
  eqlabels <- .strtoname(as.character(out))
  if (anyDuplicated(eqlabels)) eqlabels <- make.unique(eqlabels, sep = "_")
  # out2eq: position of each outcome among the equations (0 = base outcome)
  out2eq <- integer(nout)
  out2eq[-ibase] <- seq_len(nout - 1L)
  eqnames <- eqlabels[-ibase]

  ## ---- ignore groups without variation in the outcome (CheckGroups) -------
  n_orig <- length(yi)
  ng_orig <- length(unique(id))
  varies <- tapply(yi, id, function(v) any(v != v[1L]))
  if (!any(varies)) stop("outcome does not vary in any group", call. = FALSE)
  keep <- unname(varies[as.character(id)])
  notes <- character()
  esample <- touse
  esample[touse] <- keep
  yi <- yi[keep]
  X <- X[keep, , drop = FALSE]
  id <- id[keep]
  ord <- order(id)
  yi <- yi[ord]
  X <- X[ord, , drop = FALSE]
  id <- match(id[ord], unique(id[ord]))
  n <- length(yi)
  ng <- max(id)
  n_drop <- n_orig - n
  ng_drop <- ng_orig - ng
  if (n_drop > 0L) {
    notes <- c(notes, sprintf(
      "%d group%s (%d obs) dropped because of no variation in the outcome.",
      ng_drop, if (ng_drop > 1L) "s" else "", n_drop))
  }

  ## ---- omit variables without within-group variance / collinear -----------
  omitted <- character()
  if (ncol(X) > 0L) {
    Xw <- X - rowsum(X, id, reorder = FALSE)[id, , drop = FALSE] /
      as.vector(tabulate(id, ng))[id]
    scale <- pmax(1, apply(abs(X), 2L, max))
    novar <- apply(abs(Xw), 2L, max) <= 1e-10 * scale
    if (any(novar)) {
      notes <- c(notes, sprintf("%s omitted because of no within-group variance.",
                                colnames(X)[novar]))
      omitted <- c(omitted, colnames(X)[novar])
      X <- X[, !novar, drop = FALSE]
      Xw <- Xw[, !novar, drop = FALSE]
    }
    if (ncol(X) > 0L) {
      qx <- qr(scale(Xw, center = FALSE, scale = sqrt(colSums(Xw^2))), tol = 1e-9)
      if (qx$rank < ncol(X)) {
        coll <- sort(qx$pivot[(qx$rank + 1L):ncol(X)])
        notes <- c(notes, sprintf("%s omitted because of collinearity.",
                                  colnames(X)[coll]))
        omitted <- c(omitted, colnames(X)[coll])
        X <- X[, -coll, drop = FALSE]
      }
    }
  }
  for (nt in notes) message("note: ", nt)
  nindeps <- ncol(X)
  xnames <- colnames(X)

  ## ---- baseline log likelihood: -ln(number of permutations) ---------------
  counts <- matrix(0L, ng, nout)
  cnt <- table(factor(id, levels = seq_len(ng)), factor(yi, levels = seq_len(nout)))
  counts[] <- as.integer(cnt)
  lnperm <- lgamma(rowSums(counts) + 1) - rowSums(lgamma(counts + 1))
  ll0 <- -sum(lnperm)

  res <- list(call = cl, formula = formula, terms = tt,
              xlevels = stats::.getXlevels(tt, mf), contrasts = xcontrasts,
              depvar = deparse(formula[[2L]]), group = gvars,
              out = out, baseout = out[ibase], ibaseout = ibase, k_out = nout,
              outlabels = eqlabels, eqnames = eqnames, xnames = xnames,
              omitted = omitted, N = n, N_group = ng, N_drop = n_drop,
              N_group_drop = ng_drop, ll_0 = ll0, robust = isTRUE(robust),
              or = isTRUE(or), esample = esample, notes = notes,
              title = "Fixed-effects multinomial logistic regression")

  ## ---- model without independent variables --------------------------------
  if (nindeps == 0L) {
    if (control$trace) cat(sprintf("Iteration 0:   log likelihood = %.5f\n", ll0))
    res <- c(res, list(
      coefficients = stats::setNames(numeric(), character()),
      vcov = matrix(0, 0L, 0L), loglik = ll0, df_m = 0L, chi2 = 0, p = NA_real_,
      chi2type = "LR", r2_p = 0, vce = "oim", iterations = 0L, converged = TRUE,
      crittype = if (isTRUE(robust)) "log pseudolikelihood" else "log likelihood"))
    class(res) <- "femlogit"
    return(res)
  }

  ## ---- sufficient statistics for every permutation of y_i -----------------
  if (any(lnperm > log(control$max_perm))) {
    stop(sprintf(paste0(
      "a group has about %.3g distinct permutations of its outcomes ",
      "(limit control$max_perm = %.3g); the conditional likelihood is not ",
      "computable for groups with this many observations"),
      exp(max(lnperm)), control$max_perm), call. = FALSE)
  }
  K <- (nout - 1L) * nindeps
  coefnames <- paste(rep(eqnames, each = nindeps), rep(xnames, nout - 1L), sep = ":")
  ss <- .femlogit_suffstat(yi, X, id, ng, counts, out2eq)

  ## ---- starting values: pooled mlogit without the constants ---------------
  init <- .pooled_mlogit_init(yi, X, ibase, nout)

  ## ---- constraints: b = T b_c + a ----------------------------------------
  cns <- .make_constraints(constraints, coefnames)
  Tm <- cns$T
  a <- cns$a
  constrained <- !is.null(cns$Cns)
  for (nt in cns$notes) message("note: ", nt)

  ## ---- maximize -----------------------------------------------------------
  fn <- function(bc, todo = 2L) {
    b <- if (constrained) as.vector(Tm %*% bc + a) else bc
    ev <- .femlogit_eval(b, ss, todo)
    if (constrained && todo > 0L) {
      ev$gc <- as.vector(crossprod(Tm, ev$g))
      if (todo == 2L) ev$Hc <- crossprod(Tm, ev$H %*% Tm)
    } else if (todo > 0L) {
      ev$gc <- ev$g
      ev$Hc <- ev$H
    }
    ev
  }
  bc0 <- if (constrained) as.vector(crossprod(Tm, init - a)) else init
  crit <- if (isTRUE(robust)) "log pseudolikelihood" else "log likelihood"
  opt <- .newton_raphson(fn, bc0, control, isTRUE(difficult), crit)
  ev <- opt$ev
  b <- if (constrained) as.vector(Tm %*% opt$par + a) else opt$par
  names(b) <- coefnames
  if (!opt$converged) warning("convergence not achieved", call. = FALSE)

  ## ---- variance -----------------------------------------------------------
  Vc <- tryCatch(chol2inv(chol(-ev$Hc)), error = function(e) NULL)
  if (is.null(Vc)) {
    warning("Hessian is not negative definite; variance matrix is not available",
            call. = FALSE)
    Vc <- matrix(NA_real_, length(opt$par), length(opt$par))
  }
  V <- if (constrained) Tm %*% Vc %*% t(Tm) else Vc
  dimnames(V) <- list(coefnames, coefnames)
  V_modelbased <- NULL
  if (isTRUE(robust)) {
    # (N/(N-1)) * (-H)^-1 S'S (-H)^-1, N = number of groups
    Sc <- if (constrained) ev$S %*% Tm else ev$S
    rv <- (ng / (ng - 1)) * (Vc %*% crossprod(Sc) %*% Vc)
    V_modelbased <- V
    V <- if (constrained) Tm %*% rv %*% t(Tm) else rv
    dimnames(V) <- list(coefnames, coefnames)
  }

  ## ---- results ------------------------------------------------------------
  ll <- ev$ll
  df_m <- if (constrained) ncol(Tm) else K
  if (!constrained && !isTRUE(robust)) {
    chi2 <- 2 * (ll - ll0)
    chi2type <- "LR"
  } else {
    chi2 <- if (anyNA(V)) NA_real_ else as.numeric(crossprod(b, .pinv(V) %*% b))
    chi2type <- "Wald"
  }
  scores <- ev$S
  colnames(scores) <- coefnames
  res <- c(res, list(
    coefficients = b, vcov = V, vcov_modelbased = V_modelbased,
    loglik = ll, df_m = df_m, chi2 = chi2,
    p = stats::pchisq(chi2, df_m, lower.tail = FALSE), chi2type = chi2type,
    r2_p = if (constrained) NA_real_ else 1 - ll / ll0,
    k = K, k_eq = nout - 1L, k_eq_model = nout - 1L,
    rank = if (anyNA(V)) NA_integer_ else qr(V)$rank,
    vce = if (isTRUE(robust)) "robust" else "oim", crittype = crit,
    gradient = stats::setNames(ev$g, coefnames), scores = scores,
    iterations = opt$iterations, converged = opt$converged, ilog = opt$ilog,
    Cns = cns$Cns, technique = "nr"))
  class(res) <- "femlogit"
  res
}

#' Control parameters for femlogit
#'
#' @param maxit Maximum number of Newton-Raphson iterations.
#' @param ptol Tolerance for the relative change of the coefficient vector.
#' @param vtol Tolerance for the relative change of the log likelihood.
#' @param nrtol Tolerance for the scaled gradient \eqn{g'(-H)^{-1}g}.
#'   Convergence requires \code{nrtol} and one of \code{ptol} or \code{vtol},
#'   as in Stata's \code{ml}.
#' @param trace If \code{TRUE}, print the iteration log.
#' @param max_perm Largest number of distinct permutations of the outcomes
#'   within one group for which the likelihood is evaluated.
#' @return A list of control parameters.
#' @export
femlogit_control <- function(maxit = 300L, ptol = 1e-6, vtol = 1e-7,
                             nrtol = 1e-5, trace = FALSE, max_perm = 1e6) {
  list(maxit = as.integer(maxit), ptol = ptol, vtol = vtol, nrtol = nrtol,
       trace = isTRUE(trace), max_perm = max_perm)
}

# Stata's strtoname(): characters that are not letters, digits or "_" become "_"
.strtoname <- function(x) {
  x <- gsub("[^A-Za-z0-9_]", "_", x)
  x[x == ""] <- "_"
  x
}

# Moore-Penrose inverse (Mata's pinv())
.pinv <- function(A, tol = sqrt(.Machine$double.eps)) {
  s <- svd(A)
  pos <- s$d > max(tol * s$d[1L], 0)
  if (!any(pos)) return(matrix(0, ncol(A), nrow(A)))
  s$v[, pos, drop = FALSE] %*% (t(s$u[, pos, drop = FALSE]) / s$d[pos])
}
