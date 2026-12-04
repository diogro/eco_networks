# Held-out-date score of the penalised abundance model for each penalty c
# (R/variants/reconstruct_penalty.R), as R/variants/holdout_check.R:
#   P(recorded on held-out date) = P(link | other dates) * d + (1 - P(link)) * q,
#   d = 1 - exp(-exp(b0 + b1 za + b2 zb)) averaged over posterior draws of b.
# Run after R/variants/holdout_check.R (uses its pair table for the held-out records
# and activities). c = 0 is the unpenalised abundance model. Scores also
# given that both species were netted on the held-out date (*_cond columns,
# as summary_conditional.csv).
#
# Usage: Rscript R/variants/penalty_scan.R
# Output: data/holdout_check/penalty_scan.csv, penalty_pairs.csv

suppressPackageStartupMessages(library(dplyr))
source("R/variants/holdout.R")   # p_given_caught
set.seed(20261209L)
q <- 1e-4; n_draws <- 400L
base <- read.csv("data/holdout_check/pairs.csv") |> filter(model == "Abundance") |>
  select(site_year, plant, pollinator, n_dates, n_detected, za, zb, y, both_caught)
dirs <- c(`0` = "data/reconstruction_abundance_holdout",
          sapply(Sys.glob("data/reconstruction_penalty_*_holdout"), identity))
names(dirs)[-1] <- sub(".*penalty_(.*)_holdout", "\\1", dirs[-1])
dirs <- dirs[file.exists(file.path(dirs, "pairs.csv"))]
dirs <- dirs[order(as.numeric(names(dirs)))]

auc <- function(p, y) {
  r <- rank(p); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
preds <- bind_rows(lapply(names(dirs), function(c) {
  th <- read.csv(file.path(dirs[c], "theta.csv")) |> filter(kept)
  d <- th |> slice_sample(n = n_draws)
  lam <- outer(base$za, d$b1) + outer(base$zb, d$b2) + matrix(d$b0, nrow(base), nrow(d), byrow = TRUE)
  pr <- read.csv(file.path(dirs[c], "pairs.csv")) |> select(site_year, plant, pollinator, prob)
  base |> left_join(pr, by = c("site_year", "plant", "pollinator")) |>
    mutate(penalty = as.numeric(c), p_det = rowMeans(1 - exp(-exp(lam))),
           p_rec = prob * p_det + (1 - prob) * q,
           b0 = median(th$b0), b1 = median(th$b1), b2 = median(th$b2))
}))
stopifnot(!anyNA(preds$p_rec))
preds$p_cond <- p_given_caught(group_by(preds, penalty))
ls <- function(y, p) mean(y * log(p) + (1 - y) * log1p(-p))
scan <- preds |>
  group_by(penalty) |>
  summarise(b0 = first(b0), b1 = first(b1), b2 = first(b2),
            links_ratio = sum(prob) / sum(n_detected > 0),
            connectance = mean(prob),
            recorded_kept = mean(prob[n_detected > 0]),
            new_actual = sum(y[n_detected == 0]), new_pred = sum(p_rec[n_detected == 0]),
            rep_actual = sum(y[n_detected > 0]), rep_pred = sum(p_rec[n_detected > 0]),
            auc_new = auc(p_rec[n_detected == 0], y[n_detected == 0]),
            log_score = mean(y * log(p_rec) + (1 - y) * log1p(-p_rec)),
            log_score_new = mean((y * log(p_rec) + (1 - y) * log1p(-p_rec))[n_detected == 0]),
            log_score_rep = mean((y * log(p_rec) + (1 - y) * log1p(-p_rec))[n_detected > 0]),
            new_pred_cond = sum(p_cond[both_caught & n_detected == 0]),
            rep_pred_cond = sum(p_cond[both_caught & n_detected > 0]),
            log_score_cond = ls(y[both_caught], p_cond[both_caught]),
            auc_cond = auc(p_cond[both_caught], y[both_caught]),
            .groups = "drop")
write.csv(scan, "data/holdout_check/penalty_scan.csv", row.names = FALSE)
write.csv(select(preds, penalty, site_year, plant, pollinator, n_dates, n_detected, y, prob, p_det, p_rec, both_caught, p_cond),
          "data/holdout_check/penalty_pairs.csv", row.names = FALSE)
options(width = 200)
print(as.data.frame(scan), digits = 3)
