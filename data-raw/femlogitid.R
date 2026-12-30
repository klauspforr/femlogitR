# Converts the example data shipped with the Stata package (femlogitid.dta)
# into data/femlogitid.rda. Usage: Rscript femlogitid.R path/to/femlogitid.dta
args <- commandArgs(trailingOnly = TRUE)
femlogitid <- as.data.frame(haven::zap_formats(haven::read_dta(args[1])))
femlogitid$id <- as.integer(femlogitid$id)
femlogitid$y <- as.integer(femlogitid$y)
femlogitid$x1 <- as.integer(femlogitid$x1)
femlogitid$x2 <- as.integer(femlogitid$x2)
save(femlogitid, file = args[2], version = 2, compress = "xz")
