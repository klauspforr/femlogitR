# Published Stata results. The data are not redistributed with the package;
# see helper-data.R.

test_that("Pforr (2014, Stata Journal 14(4)), British election data, femlogit 0.8.3", {
  el <- as.data.frame(haven::zap_labels(haven::read_dta(ref_data("elections.dta"))))
  el <- el[c("occ", "serialno", "party", "rank", "rldist", "yr92", "inflation")]
  w <- reshape(el, idvar = c("serialno", "occ"), timevar = "party",
               v.names = c("rank", "rldist"), direction = "wide", sep = "")
  w$choice <- NA
  for (j in 1:3) w$choice[which(w[[paste0("rank", j)]] == 1)] <- j
  w$choice <- factor(w$choice, 1:3, c("Conservative", "Labour", "Liberal"))
  w$rldist2 <- w$rldist2 - w$rldist1
  w$rldist3 <- w$rldist3 - w$rldist1
  fit <- suppressMessages(
    femlogit(choice ~ rldist2 + rldist3 + inflation + yr92, data = w,
             group = "serialno", baseoutcome = "Conservative",
             constraints = c("[Labour]rldist3 = 0", "[Liberal]rldist2 = 0",
                             "[Labour]rldist2 = [Liberal]rldist3")))
  expect_equal(c(fit$N_group_drop, fit$N_drop), c(1097L, 1964L))
  expect_equal(fit$N, 494L)
  expect_equal(fit$N_group, 247L)
  expect_equal(round(fit$loglik, 5), -138.19006)
  expect_equal(round(fit$chi2, 2), 45.69)
  expect_equal(fit$df_m, 5L)
  expect_equal(fit$iterations, 4L)
  expect_equal(unname(coef(fit)),
               c(-.0590691, 0, .8354586, .6791261, 0, -.0590691, .5786913, -.2315669),
               tolerance = 1e-6)
  expect_equal(unname(sqrt(diag(vcov(fit)))),
               c(.0145332, 0, .3692285, .2734095, 0, .0145332, .305657, .2188483),
               tolerance = 1e-6)
})

test_that("Stata 17+ xtmlogit, fe: employment status data", {
  es <- as.data.frame(haven::as_factor(haven::read_dta(ref_data("estatus.dta"))))
  fit <- suppressMessages(
    femlogit(estatus ~ hhchild + age + hhincome + hhsigno, data = es,
             group = "id", baseoutcome = "Employed"))
  expect_equal(c(fit$N_group_drop, fit$N_drop), c(80L, 451L))
  expect_equal(fit$N, 4310L)
  expect_equal(fit$N_group, 720L)
  expect_equal(round(fit$loglik, 4), -2154.2057)
  expect_equal(round(fit$chi2, 2), 67.42)
  s <- summary(fit, or = TRUE)$coefficients
  expect_equal(unname(s[, 1]), c(1.784236, .9977834, .9895225, 1.658753,
                                 1.181866, 1.004991, .9717411, 1.11936), tolerance = 1e-6)
  expect_equal(unname(s[, 2]), c(.2237128, .0146507, .0086923, .1654425,
                                 .1933766, .0194887, .0116616, .1454154), tolerance = 1e-5)
})
