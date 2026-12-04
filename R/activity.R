# Seasonal activity of every bee and plant species on every sampling date
# (latentweb::fit_activity(), a Poisson-lognormal mixed model per side), on
# all dates and on the held-out design. Every model reads its records and
# activities from the files written here, so this runs first.
#
# Usage:  Rscript R/activity.R
# Output: data/activity/all.rds, data/activity/holdout.rds
#         (train, test, held, activity; see prepare_inputs() in R/data.R)

source("R/data.R")

dir.create("data/activity", showWarnings = FALSE, recursive = TRUE)
for (holdout in c(FALSE, TRUE)) {
  inp <- prepare_inputs(holdout)
  saveRDS(inp, input_file(holdout))
  cat(if (holdout) "Held-out design: " else "All dates: ")
  print(inp$train)
}
