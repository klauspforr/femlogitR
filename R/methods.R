#' Methods for femlogit objects
#'
#' @param object,x A \code{"femlogit"} object.
#' @param or Report odds ratios (\code{exp(b)}) instead of coefficients.
#'   Standard errors are transformed by the delta method and confidence
#'   limits are the exponentiated limits of the coefficients, as in Stata.
#' @param level Confidence level.
#' @param digits Number of decimal places in the coefficient table.
#' @param newdata Optional data frame for \code{predict}.
#' @param ... Ignored.
#' @return \code{summary} returns an object of class
#'   \code{"summary.femlogit"} whose element \code{coefficients} is the
#'   coefficient table. \code{predict} returns the matrix of linear
#'   predictors \eqn{x b_j} (without the unestimated fixed effects), one
#'   column per equation; predicted probabilities are not available for this
#'   model.
#' @name femlogit-methods
#' @importFrom stats coef vcov logLik nobs predict
NULL

#' @rdname femlogit-methods
#' @export
coef.femlogit <- function(object, ...) object$coefficients

#' @rdname femlogit-methods
#' @export
vcov.femlogit <- function(object, ...) object$vcov

#' @rdname femlogit-methods
#' @export
logLik.femlogit <- function(object, ...) {
  structure(object$loglik, df = object$df_m, nobs = object$N, class = "logLik")
}

#' @rdname femlogit-methods
#' @export
nobs.femlogit <- function(object, ...) object$N

#' @rdname femlogit-methods
#' @export
summary.femlogit <- function(object, or = object$or, level = 0.95, ...) {
  b <- object$coefficients
  se <- sqrt(diag(object$vcov))
  z <- b / se
  p <- 2 * stats::pnorm(-abs(z))
  q <- stats::qnorm(1 - (1 - level) / 2)
  lo <- b - q * se
  hi <- b + q * se
  tab <- if (isTRUE(or)) {
    cbind(exp(b), exp(b) * se, z, p, exp(lo), exp(hi))
  } else {
    cbind(b, se, z, p, lo, hi)
  }
  pct <- format(100 * level)
  dimnames(tab) <- list(names(b), c(if (isTRUE(or)) "Odds Ratio" else "Coef.",
                                    "Std. Err.", "z", "P>|z|",
                                    paste0("[", pct, "% Conf."), "Interval]"))
  out <- unclass(object)[c("call", "title", "depvar", "group", "N", "N_group",
                           "N_drop", "N_group_drop", "loglik", "ll_0", "chi2",
                           "chi2type", "df_m", "p", "r2_p", "crittype", "vce",
                           "outlabels", "ibaseout", "eqnames", "xnames",
                           "omitted", "Cns", "converged")]
  out$coefficients <- tab
  out$or <- isTRUE(or)
  class(out) <- "summary.femlogit"
  out
}

#' @rdname femlogit-methods
#' @export
print.summary.femlogit <- function(x, digits = 4L, ...) {
  ll <- function(v) formatC(v, format = "f", digits = 4)
  cat("\n", x$title, "\n\n", sep = "")
  left <- c(sprintf("Group variable: %s", paste(x$group, collapse = " ")),
            sprintf("%s%s = %s", toupper(substr(x$crittype, 1, 1)),
                    substring(x$crittype, 2), ll(x$loglik)))
  right <- c(sprintf("Number of obs    = %10d", x$N),
             sprintf("Number of groups = %10d", x$N_group),
             sprintf("%-16s = %10.2f", sprintf("%s chi2(%d)", x$chi2type, x$df_m), x$chi2),
             sprintf("Prob > chi2      = %10.4f", x$p),
             if (!is.na(x$r2_p)) sprintf("Pseudo R2        = %10.4f", x$r2_p))
  left <- c(left[1L], rep("", length(right) - 2L), left[2L])
  cat(sprintf("%-42s%s", left, right), sep = "\n")
  if (!is.null(x$Cns)) {
    cat("\nConstraints:\n")
    for (i in seq_len(nrow(x$Cns))) {
      r <- x$Cns[i, ]
      k <- length(r) - 1L
      nz <- which(r[seq_len(k)] != 0)
      cf <- r[nz]
      trm <- paste0(ifelse(abs(cf) == 1, "", paste0(format(abs(cf)), " * ")), names(r)[nz])
      sgn <- ifelse(cf < 0, " - ", " + ")
      sgn[1L] <- if (cf[1L] < 0) "-" else ""
      cat(sprintf(" (%d)  %s = %s\n", i, paste0(sgn, trm, collapse = ""),
                  format(r[k + 1L])))
    }
  }
  if (x$vce == "robust") cat("\nRobust standard errors\n")
  cat("\n")
  tab <- x$coefficients
  M <- length(x$xnames)
  num <- function(v) {
    ifelse(is.na(v), "NA",
           ifelse((abs(v) < 1e-4 & v != 0) | abs(v) >= 1e6,
                  formatC(v, format = "e", digits = max(digits - 1L, 1L)),
                  formatC(v, format = "f", digits = digits)))
  }
  fm <- cbind(num(tab[, 1L]), num(tab[, 2L]),
              formatC(tab[, 3L], digits = 2, format = "f"),
              formatC(tab[, 4L], digits = 3, format = "f"),
              num(tab[, 5L]), num(tab[, 6L]))
  rn <- c(x$depvar, x$outlabels, x$xnames)
  w0 <- max(nchar(rn)) + 2L
  w <- pmax(apply(nchar(fm), 2L, max, 0L), nchar(colnames(tab))) + 2L
  line <- strrep("-", w0 + sum(w) + 3L)
  row <- function(lab, cells) {
    cat(formatC(lab, width = w0), " |", paste0(strrep(" ", pmax(w - nchar(cells), 0L)), cells, collapse = ""),
        "\n", sep = "")
  }
  cat(line, "\n", sep = "")
  row(x$depvar, colnames(tab))
  j <- 0L
  for (i in seq_along(x$outlabels)) {
    cat(line, "\n", sep = "")
    if (i == x$ibaseout) {
      cat(formatC(x$outlabels[i], width = -w0), " |  (base outcome)\n", sep = "")
    } else {
      cat(formatC(x$outlabels[i], width = -w0), " |\n", sep = "")
      for (m in seq_len(M)) {
        k <- j * M + m
        if (isTRUE(tab[k, 2L] == 0)) {
          cat(formatC(x$xnames[m], width = w0), " |",
              strrep(" ", max(w[1L] - nchar(fm[k, 1L]), 0L)), fm[k, 1L],
              "  (constrained)\n", sep = "")
        } else {
          row(x$xnames[m], fm[k, ])
        }
      }
      j <- j + 1L
    }
  }
  cat(line, "\n", sep = "")
  if (x$N_drop > 0L) {
    cat(sprintf("%d group%s (%d obs) dropped because of no variation in the outcome.\n",
                x$N_group_drop, if (x$N_group_drop > 1L) "s" else "", x$N_drop))
  }
  if (length(x$omitted)) cat("Omitted:", paste(x$omitted, collapse = ", "), "\n")
  if (!isTRUE(x$converged)) cat("Warning: convergence not achieved\n")
  invisible(x)
}

#' @rdname femlogit-methods
#' @export
print.femlogit <- function(x, or = x$or, ...) {
  print(summary(x, or = or), ...)
  invisible(x)
}

#' @rdname femlogit-methods
#' @export
predict.femlogit <- function(object, newdata = NULL, ...) {
  if (is.null(newdata)) {
    stop("supply 'newdata'; the estimation data are not stored in the object",
         call. = FALSE)
  }
  tt <- stats::delete.response(object$terms)
  mf <- stats::model.frame(tt, newdata, na.action = stats::na.pass,
                           xlev = object$xlevels)
  X <- stats::model.matrix(tt, mf, contrasts.arg = object$contrasts)
  X <- X[, object$xnames, drop = FALSE]
  B <- matrix(object$coefficients, nrow = length(object$xnames),
              dimnames = list(object$xnames, object$eqnames))
  X %*% B
}
