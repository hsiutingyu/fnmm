# ============================================================
# Title:  Regenerate bundled datasets for the fnmm package
# File:   make_data.R
# Author: H.-T. Yu
# ============================================================
# Run from the package root:  source("data-raw/make_data.R")
#
# The datasets shipped in data/ are archived as CSV files in this folder so
# that the exact realizations used in the documentation and tutorials are
# reproducible without re-drawing random numbers. This script reads those
# CSVs and writes data/fnmm_sim.rda and data/phq_sim.rda with R-native
# serialization (recommended before building the CRAN tarball).

fnmm_sim <- read.csv("data-raw/fnmm_sim.csv")
phq_sim  <- read.csv("data-raw/phq_sim.csv")

stopifnot(ncol(fnmm_sim) == 9, nrow(fnmm_sim) == 600)
stopifnot(ncol(phq_sim)  == 9, nrow(phq_sim)  == 1200)

if (requireNamespace("usethis", quietly = TRUE)) {
  usethis::use_data(fnmm_sim, overwrite = TRUE)
  usethis::use_data(phq_sim,  overwrite = TRUE)
} else {
  dir.create("data", showWarnings = FALSE)
  save(fnmm_sim, file = "data/fnmm_sim.rda", compress = "xz")
  save(phq_sim,  file = "data/phq_sim.rda",  compress = "xz")
}

# ------------------------------------------------------------
# Reference: the data-generating process (for transparency).
# The CSVs above are the archived realization of this process.
# ------------------------------------------------------------
# library(fnmm)
# set.seed(20260604)
# s1 <- fnmm_simulate(N = 600,  J = 9, pi_L = 0.60,
#        lambda = c(.75,.70,.68,.72,.65,.78,.60,.71,.66),
#        edges = data.frame(i = c(1,2,4,5,7,1,3),
#                           j = c(2,3,5,6,8,9,7),
#                           weight = c(.30,.25,.35,.28,.30,-.20,.22)))
# fnmm_sim <- s1$data
