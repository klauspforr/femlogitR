# Translation of femlogit_example2.do (version 1.0.0, 11Nov2013)
#
# British election data
#
# from
#
# Rabe-Hesketh, S., & Skrondal, A. (2012). Multilevel and longitudinal modeling
#   using Stata (3. ed, Vol. 2). College Station, Tex: Stata Press, p.680f..
#
# taken from
#
# Heath, A. F., Jowell, R. M., Curtice, J. K., Brand, J. A., & Mitchell, J. C.
#   (1993). British General Election Panel Survey, 1987-1992. Ann Arbor, MI:
#   Inter-university Consortium for Political and Social Research.
#
# Skrondal, A., & Rabe-Hesketh, S. (2003). Multilevel logistic regression for
#   polytomous data and rankings. Psychometrika, 68(2), 267-287.
#   doi:10.1007/BF02294801
#
# Usage: Rscript femlogit_example2.R [path/to/elections.dta]
library(femlogit)

args <- commandArgs(trailingOnly = TRUE)
src <- if (length(args)) args[1] else "https://www.stata-press.com/data/mlmus3/elections.dta"
elections <- as.data.frame(haven::zap_labels(haven::read_dta(src)))
elections <- elections[c("occ", "serialno", "party", "rank", "rldist", "yr87",
                         "yr92", "male", "age", "manual", "inflation")]

# Reshape wide:
# Cases are alternatives within persons within elections
# ->
# Cases are persons within elections
wide <- reshape(elections, idvar = c("serialno", "occ"), timevar = "party",
                v.names = c("rank", "rldist"), direction = "wide", sep = "")

# Dependent variable: Vote for party
wide$choice <- NA
for (j in 1:3) {
  wide$choice[which(wide[[paste0("rank", j)]] == 1)] <- j
}

# Generate relative difference for alternative specific variable rldist
# to basecategory
wide$rldist2 <- wide$rldist2 - wide$rldist1
wide$rldist3 <- wide$rldist3 - wide$rldist1

# Keep relevant variables
wide <- wide[c("choice", "rldist2", "rldist3", "inflation", "yr92", "male",
               "age", "manual", "serialno")]

# Labels
wide$choice <- factor(wide$choice, levels = 1:3,
                      labels = c("Conservative", "Labour", "Liberal"))
# rldist2    Dist(Labour)-Dist(Conservative)
# rldist3    Dist(Liberal)-Dist(Conservative)
# inflation  Perceived inflation
# yr92       1992 election indicator
# male       Male
# age        Age in 10 yr units
# manual     Manual worker
# serialno   Respondent number

# Describe data
str(wide)
table(table(wide$serialno))   # pattern of observations per respondent

# Constraints
cns <- c("[Labour]rldist3 = 0",
         "[Liberal]rldist2 = 0",
         "[Labour]rldist2 = [Liberal]rldist3")

# Model
# femlogit
fe <- femlogit(choice ~ rldist2 + rldist3 + inflation + yr92, data = wide,
               group = "serialno", constraints = cns,
               baseoutcome = "Conservative", control = list(trace = TRUE))
print(fe)

# Odds ratios as in the FEMLOGIT column of table 1 in Pforr (2014)
print(summary(fe, or = TRUE))

# The do-file goes on to fit a pooled multinomial logit with cluster-robust
# standard errors (mlogit) and a random-effects multinomial logit (gsem) and
# to build a LaTeX table with estout. These are other Stata commands, not
# part of femlogit, and are not translated here.
