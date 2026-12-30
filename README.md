# femlogit for R

R translation of the Stata package [femlogit](https://github.com/klauspforr/femlogit)
(version 0.8.3) by Klaus Pforr: multinomial logistic regression with fixed
effects as described by Chamberlain (1980, p. 231), estimated by conditional
maximum likelihood. The implementation is described in Pforr (2013, 2014, 2017).

THIS TRANSLATION WAS DONE WITH CLAUDE FABLE 5.2!

## Installation

```r
install.packages("path/to/femlogit_0.8.3.tar.gz", repos = NULL, type = "source")
```

## Usage

```r
library(femlogit)

fit <- femlogit(y ~ x1 + x2, data = femlogitid, group = "id")
fit                       # coefficients
summary(fit, or = TRUE)   # odds ratios
coef(fit); vcov(fit); confint(fit); logLik(fit)
```

| Stata | R |
|---|---|
| `femlogit y x1 x2, group(id)` | `femlogit(y ~ x1 + x2, data, group = "id")` |
| `baseoutcome(1)` | `baseoutcome = 1` (or a factor level, `"Conservative"`) |
| `constraints(1/3)` with `constraint 1 [Labour]rldist3=0` ... | `constraints = c("[Labour]rldist3 = 0", "Labour:rldist2 = Liberal:rldist3")` or a matrix `[R, r]` |
| `robust` | `robust = TRUE` |
| `difficult` | `difficult = TRUE` |
| `or` | `or = TRUE`, or `summary(fit, or = TRUE)` |
| iteration log | `control = list(trace = TRUE)` |
| `e(b)`, `e(V)`, `e(ll)`, `e(ll_0)`, `e(chi2)`, ... | `coef(fit)`, `vcov(fit)`, `fit$loglik`, `fit$ll_0`, `fit$chi2`, ... |
| `lincom` | compute from `coef(fit)` and `vcov(fit)` |

Coefficients are named `equation:variable`, e.g. `Labour:rldist2`. Equation
names are the outcome values or factor levels, with characters other than
letters, digits and `_` replaced by `_`.

## Differences from the Stata command

* There is no `xtset`; `group` must always be given.
* `if`/`in`: subset the data before the call.
* The model is given as a formula, so factors and interactions work
  (the Stata command has no factor-variable notation).
* Independent variables that are collinear within groups are omitted. The
  Stata command only checks pooled collinearity and within-group variance.
* `robust` together with omitted collinear variables works (a known bug of the
  ado file).
* All distinct permutations of a group's outcomes are enumerated once before
  the optimization instead of at every likelihood evaluation, which makes the
  estimation much faster but needs memory proportional to the number of
  permutations. Groups with more than `control$max_perm` (default 1e6)
  permutations stop the estimation.
* Non-concave regions are handled by a ridge-modified Newton step or, with
  `difficult = TRUE`, a mix of Newton and steepest-ascent steps. These follow
  the idea but not the exact rules of Stata's `ml` optimizer, so iteration
  logs can differ from Stata's when such a region is hit. The maximum is the
  same.
* A redundant constraint is dropped with a note; conflicting constraints are
  an error.
* The pooled multinomial logit (`mlogit`), the random-effects model (`gsem`)
  and the `estout` table in `femlogit_example2.do` and `femlogit_example3.do`
  are other Stata commands and are not translated. The example scripts in
  `inst/examples` contain the data preparation and the `femlogit` models.

As in Stata it is by design impossible to estimate effects on the outcome
probabilities, because the fixed effects are not estimated.

## Validation

No Stata was available for the translation. The results were compared with
published Stata output:

* Pforr (2014), British election data, `femlogit choice rldist2 rldist3
  inflation yr92, group(serialno) const(1/3) b(1)`: observations, dropped
  groups, log likelihood, number of iterations, Wald chi2 and all
  coefficients and standard errors agree to the printed 7 digits.
* StataCorp's `xtmlogit estatus i.hhchild age hhincome i.hhsigno, fe rrr`
  example: log likelihood, LR chi2, all odds ratios and standard errors agree
  to the printed digits.

These two checks are in `tests/testthat/test-stata-reference.R` and run when
`FEMLOGIT_DATA_DIR` points to a folder with `elections.dta` and `estatus.dta`.
Further tests compare with a brute-force evaluation of the likelihood and
with `survival::clogit()` for two outcomes.

## References

Chamberlain, G. (1980). Analysis of covariance with qualitative data. The Review of Economic Studies, 47(1), 225-238. https://doi.org/10.2307/2297110

Pforr, K. (2013). femlogit: Implementation und Anwendung der multinominalen logistischen Regression mit "fixed effects". https://doi.org/10.21241/ssoar.37199

Pforr, K. (2014). Femlogit - implementation of the multinomial logit model with fixed effects. The Stata Journal, 14(4), 847-862. https://doi.org/10.1177/1536867X1401400409

Pforr, K. (2017). Detailed description of the implementation the multinomial logit model with fixed effects (femlogit). https://doi.org/10.21241/ssoar.52315

## License

GNU Affero General Public License v3, as the Stata original. See `LICENSE.md`.
