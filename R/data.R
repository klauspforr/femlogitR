#' Example panel data for femlogit
#'
#' The small artificial long-format data set \code{femlogitid.dta} shipped
#' with the Stata package (listed in \code{femlogit_example1.do}).
#'
#' @format A data frame with 369 rows and 4 variables:
#' \describe{
#'   \item{id}{group (panel) identifier}
#'   \item{y}{outcome with the values 0, 1, 2 and 3}
#'   \item{x1}{binary independent variable}
#'   \item{x2}{integer-valued independent variable}
#' }
#' @source \url{https://github.com/klauspforr/femlogit}
#' @examples
#' head(femlogitid, 11)
#' femlogit(y ~ x1 + x2, data = femlogitid, group = "id")
"femlogitid"
