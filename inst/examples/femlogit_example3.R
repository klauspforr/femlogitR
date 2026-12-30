# Translation of femlogit_example3.do (version 1.0.0, 11Nov2013)
#
# Smoking-birthweight data
#
# from
#
# Rabe-Hesketh, S., & Skrondal, A. (2012). Multilevel and longitudinal modeling
#   using Stata (3. ed, Vol. 2). College Station, Tex: Stata Press, p.61f..
#
# taken from
#
# Abrevaya, J. (2006). Estimating the effect of smoking on birth outcomes using
# a matched panel data approach. Journal of Applied Econometrics, 21(4), 489-519.
#
# More information at http://qed.econ.queensu.ca/jae/datasets/abrevaya001/
#
# Usage: Rscript femlogit_example3.R [path/to/smoking.dta]
library(femlogit)

args <- commandArgs(trailingOnly = TRUE)
src <- if (length(args)) args[1] else "https://www.stata-press.com/data/mlmus3/smoking.dta"
smoking <- as.data.frame(haven::zap_labels(haven::read_dta(src)))
smoking <- smoking[c("momid", "idx", "gestat", "year", "kessner2", "kessner3",
                     "smoke", "novisit", "black", "married", "hsgrad",
                     "somecoll", "collgrad")]

# Generate discrete dependent variable of preterm, term, and postterm birth
# from continuous variable length of gestation (in weeks)
# following WHO-Definition (ICD10, p.151)
# preterm <37w
# term >=37w <42w
# postterm >=42w
smoking$gestage <- NA
smoking$gestage[which(smoking$gestat > 0 & smoking$gestat < 37)] <- 1
smoking$gestage[which(smoking$gestat >= 37 & smoking$gestat < 42)] <- 2
smoking$gestage[which(smoking$gestat >= 42)] <- 3
smoking$gestage <- factor(smoking$gestage, levels = 1:3,
                          labels = c("pre-term", "full term", "post-term"))

# Dummies for year of birth (y1 = first year in the data, ...)
years <- sort(unique(smoking$year))
for (k in seq_along(years)) {
  smoking[[paste0("y", k)]] <- as.integer(smoking$year == years[k])
}

# Kessner1: adequate prenatal care (Kessner index)
smoking$kessner1 <- as.integer(smoking$kessner2 == 0 & smoking$kessner3 == 0)

# Describe data
str(smoking)
table(table(smoking$momid))   # births per mother

# Model
fe <- femlogit(gestage ~ smoke + kessner1 + novisit + y1 + y2 + y3 + y4 + y5 +
                 y6 + y7 + y8, data = smoking, group = "momid",
               baseoutcome = "full term", difficult = TRUE,
               control = list(trace = TRUE))
print(fe)
print(summary(fe, or = TRUE))

# The do-file also fits a pooled multinomial logit with cluster-robust
# standard errors (mlogit) and a random-effects multinomial logit (gsem) and
# builds a LaTeX table with estout. These are other Stata commands, not part
# of femlogit, and are not translated here.
