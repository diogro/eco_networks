# Held-out-date scores of the models, in one table.
#
# Every model was refitted without one random sampling date in each site-year
# with at least four (R/model_<n>.R ... holdout), and predicts for each pair
# of those site-years the chance that it is recorded on the held-out date
# (latentweb::score_heldout()). Two scores:
#   - unconditional (summary.csv): every pair of species seen on the other
#     dates, so a model is also judged on whether the species turn up on the
#     held-out date, which none of the models describes;
#   - conditional (summary_conditional.csv, the main score): only pairs whose
#     plant and bee were both netted on the held-out date, each predicted
#     given that.
# "Recorded only" is the recorded network: recorded pairs as the only links,
# with model 3's detection.
# The variants scored by the old scripts (R/variants/holdout_check.R, in
# data/holdout_check/pairs.csv) are added when they are there.
#
# Usage:  Rscript R/holdout_scores.R
# Output (data/holdout/): pairs.csv (one row per pair x model), summary.csv,
#   summary_conditional.csv, counts.txt

suppressPackageStartupMessages(library(dplyr))
source("R/results.R")

out_dir <- "data/holdout"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
labels <- c(model_1 = "Pooled Beta", model_2 = "Metaweb Beta", model_3 = "Metaweb",
            model_4 = "Metaweb + counts", model_5 = "Weighted metaweb",
            model_6 = "Metaweb + counts, allocated")
variants <- c("Abundance", "Metaweb + floral", "Metaweb + pair", "Metaweb + floral + pair",
              "Metaweb + floral + counts", "Metaweb + date", "Recorded only + date")

rows <- function(score, pairs, label) {
  s <- score$pairs
  i <- match(paste(s$network, s$plant, s$pollinator), paste(pairs$site_year, pairs$plant, pairs$pollinator))
  tibble(model = label, site_year = s$network, plant = s$plant, pollinator = s$pollinator,
         n_dates = pairs$n_dates[i], n_detected = pairs$n_detected[i], y = as.integer(s$recorded),
         p_rec = s$p_rec, both_caught = s$both_caught, p_cond = s$p_cond)
}
fitted <- names(labels)[file.exists(file.path(model_dir(names(labels), TRUE), "results.rds"))]
if (!length(fitted)) stop("no held-out fit found in data/model_*_holdout/")
preds <- bind_rows(lapply(fitted, function(m) {
  r <- read_model(m, holdout = TRUE)
  bind_rows(rows(r$score, r$pairs, labels[[m]]),
            if (m == "model_3") rows(r$observed, r$pairs, "Recorded only"))
}))
base <- preds |> filter(model == first(model)) |> select(site_year, plant, pollinator)

old <- "data/holdout_check/pairs.csv"
if (file.exists(old)) {
  v <- read.csv(old) |> filter(model %in% variants) |> select(any_of(names(preds)))
  same <- v |> group_by(model) |>
    summarise(ok = n() == nrow(base) && nrow(anti_join(base, pick(everything()), by = names(base))) == 0)
  if (!all(same$ok)) stop("the variants were scored on other pairs: ", paste(same$model[!same$ok], collapse = ", "))
  preds <- bind_rows(preds, v)
}
preds <- preds |>
  mutate(pair_class = if_else(n_detected > 0, "Recorded before", "Not recorded before"),
         model = factor(model, levels = c("Recorded only", "Recorded only + date", labels[1:2], "Abundance",
                                          "Metaweb", "Metaweb + floral", "Metaweb + pair", "Metaweb + counts",
                                          "Metaweb + floral + pair", "Metaweb + floral + counts",
                                          "Metaweb + date", "Weighted metaweb", "Metaweb + counts, allocated")))
stopifnot(!anyNA(preds$p_rec), !anyNA(preds$model))

auc <- function(p, y) {
  r <- rank(p); n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
summarise_scores <- function(d, p) {
  bind_rows(mutate(d, pair_class = "All pairs"), d) |>
    group_by(model, pair_class) |>
    summarise(pairs = n(), recorded = sum(y), predicted = sum({{ p }}),
              log_score = mean(y * log({{ p }}) + (1 - y) * log1p(-{{ p }})),
              brier = mean((y - {{ p }})^2), auc = auc({{ p }}, y), .groups = "drop")
}
summary_tab <- summarise_scores(preds, p_rec)
summary_cond <- summarise_scores(filter(preds, both_caught), p_cond)

# the held-out dates and their records
inp <- read_inputs(holdout = TRUE)
rec <- inp$test$records
new_species <- sum(!paste(rec$network, rec$plant, rec$pollinator) %in%
                     paste(base$site_year, base$plant, base$pollinator))
b1 <- filter(preds, model == first(model))
counts <- c(held_out_dates = nrow(inp$held), pairs_recorded = nrow(rec), with_new_species = new_species,
            pairs = nrow(b1), pairs_both_caught = sum(b1$both_caught),
            recorded_both_caught = sum(b1$y[b1$both_caught]))

write.csv(preds, file.path(out_dir, "pairs.csv"), row.names = FALSE)
write.csv(summary_tab, file.path(out_dir, "summary.csv"), row.names = FALSE)
write.csv(summary_cond, file.path(out_dir, "summary_conditional.csv"), row.names = FALSE)
writeLines(as.character(counts), file.path(out_dir, "counts.txt"))

if (sys.nframe() == 0L) {
  options(width = 150)
  cat(sprintf("%d held-out dates; %d pairs recorded on them, %d involving a species not seen on the other dates\n",
              counts[["held_out_dates"]], counts[["pairs_recorded"]], new_species))
  cat("\nUnconditional:\n"); print(as.data.frame(summary_tab), digits = 3)
  cat(sprintf("\nGiven that both species were netted on the held-out date (%d pairs, %d recorded):\n",
              counts[["pairs_both_caught"]], counts[["recorded_both_caught"]]))
  print(as.data.frame(summary_cond), digits = 3)
}
