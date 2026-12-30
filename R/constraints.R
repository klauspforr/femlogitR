# Linear constraints R b = r, reparameterized as b = T b_c + a
# (the role of _makecns / matcproc in femlogit.ado).

.make_constraints <- function(constraints, coefnames) {
  K <- length(coefnames)
  res <- list(T = NULL, a = NULL, Cns = NULL, notes = character())
  if (is.null(constraints) || length(constraints) == 0L) return(res)
  if (is.character(constraints)) {
    Rr <- do.call(rbind, lapply(constraints, .parse_constraint, coefnames = coefnames))
    labels <- constraints
  } else {
    Rr <- as.matrix(constraints)
    if (!is.numeric(Rr) || ncol(Rr) != K + 1L) {
      stop("a constraint matrix needs ", K + 1L,
           " columns: one per coefficient and the right-hand side", call. = FALSE)
    }
    labels <- paste("constraint", seq_len(nrow(Rr)))
  }
  # drop redundant constraints, stop at conflicting ones
  keep <- logical(nrow(Rr))
  for (i in seq_len(nrow(Rr))) {
    cur <- which(keep)
    rk0 <- if (length(cur)) qr(Rr[cur, seq_len(K), drop = FALSE])$rank else 0L
    rk1 <- qr(Rr[c(cur, i), seq_len(K), drop = FALSE])$rank
    if (rk1 > rk0) {
      keep[i] <- TRUE
    } else if (qr(Rr[c(cur, i), , drop = FALSE])$rank > rk0) {
      stop("constraint conflicts with the others: ", labels[i], call. = FALSE)
    } else {
      res$notes <- c(res$notes, paste0("redundant constraint dropped: ", labels[i]))
    }
  }
  if (!any(keep)) {
    res$notes <- c(res$notes,
                   "all constraints are dropped, switched to unconstrained estimation.")
    return(res)
  }
  Rr <- Rr[keep, , drop = FALSE]
  q <- nrow(Rr)
  if (q >= K) stop("the constraints leave no free parameter", call. = FALSE)
  R <- Rr[, seq_len(K), drop = FALSE]
  sv <- svd(R, nu = q, nv = K)
  res$a <- as.vector(sv$v[, seq_len(q), drop = FALSE] %*%
                       (crossprod(sv$u, Rr[, K + 1L]) / sv$d[seq_len(q)]))
  res$T <- sv$v[, (q + 1L):K, drop = FALSE]
  colnames(Rr) <- c(coefnames, "_r")
  res$Cns <- Rr
  res
}

# "lhs = rhs" in the coefficient names -> row [R, r]
.parse_constraint <- function(txt, coefnames) {
  K <- length(coefnames)
  s <- gsub("_b\\[([^]]+)\\]", "\\1", txt)            # _b[eq:var]
  s <- gsub("\\[([^]]+)\\]\\s*", "\\1:", s)           # [eq]var
  sides <- strsplit(s, "==|=")[[1L]]
  if (length(sides) != 2L) {
    stop("constraint must have the form 'expression = expression': ", txt, call. = FALSE)
  }
  expr <- paste0("(", sides[1L], ") - (", sides[2L], ")")
  # protect coefficient names (longest first), then turn them into .b[k]
  for (k in order(nchar(coefnames), decreasing = TRUE)) {
    expr <- gsub(coefnames[k], sprintf("\001%d\002", k), expr, fixed = TRUE)
  }
  expr <- gsub("\001([0-9]+)\002", " .b[\\1] ", expr)
  cl <- tryCatch(parse(text = expr)[[1L]], error = function(e) NULL)
  f <- function(b) {
    tryCatch(as.numeric(eval(cl, list(.b = b), baseenv())), error = function(e) NA_real_)
  }
  f0 <- if (is.null(cl)) NA_real_ else f(numeric(K))
  if (length(f0) != 1L || is.na(f0)) {
    stop("cannot interpret constraint: ", txt, "\n  coefficient names are: ",
         paste(coefnames, collapse = ", "), call. = FALSE)
  }
  R <- vapply(seq_len(K), function(k) f(replace(numeric(K), k, 1)) - f0, 0)
  v <- seq_len(K) / K + 0.37
  if (anyNA(R) || !isTRUE(abs(f(v) - (sum(R * v) + f0)) < 1e-8 * (1 + sum(abs(R))))) {
    stop("constraint is not linear in the coefficients: ", txt, call. = FALSE)
  }
  if (all(R == 0)) {
    stop("constraint does not involve any coefficient: ", txt, "\n  coefficient names are: ",
         paste(coefnames, collapse = ", "), call. = FALSE)
  }
  c(R, -f0)
}
