# Held-out-date check of the three reconstructions (R/holdout.R).
#
# Each model was refitted without one random sampling date in every site-year
# with >= 4 dates. For every plant x pollinator pair of those site-years
# (species recorded on the remaining dates), the model predicts the chance
# that the pair is recorded on the held-out date:
#   P(recorded) = P(link | other dates) * P(detected on that date | link)
#                 + (1 - P(link)) * q
#   - pooled Beta: P(detected | link) = (beta + x) / (alpha + beta + n), the
#     posterior mean of 1 - p given x records in n dates, averaged over
#     posterior draws of (alpha, beta);
#   - abundance and metaweb models: 1 - exp(-exp(b0 + b1 za + b2 zb)) with the
#     activities predicted for the held-out date, averaged over draws of b;
#   - metaweb + pair effect: averaged over stored posterior states of P(link),
#     the pair's strength and b (R/reconstruct_metaweb_pair.R);
#   - "recorded only": P(link) = 1 for pairs recorded on the other dates and 0
#     otherwise (the observed network), with the abundance model's detection.
# P(link) and the detection draws are combined as posterior means, ignoring
# their posterior correlation.
#
# Output (data/holdout_check/): pairs.csv (one row per pair x model),
#   summary.csv
# Usage: Rscript R/holdout_check.R

suppressPackageStartupMessages(library(dplyr))
source("R/holdout.R")

lq <- log(1e-4)
n_draws <- 400L
out_dir <- "data/holdout_check"
dir.create(out_dir, showWarnings = FALSE)
set.seed(20261205L)

load("data/spec.Rdata")
h <- holdout_dates(spec)
held <- spec |>
  semi_join(rename(h, SiteYear = SiteYear), by = c("SiteYear", "Date")) |>
  distinct(site_year = SiteYear, plant = PlantGenusSpecies, pollinator = GenusSpecies) |>
  mutate(y = 1L)

# activity on the held-out dates, centred as in the training dyad-dates
act <- function(what) {
  read.csv(file.path("data/abundance_holdout", sprintf("%s_activity.csv", what))) |>
    filter(held_out) |>
    select(site_year, species, activity)
}
dd_train <- readRDS("data/reconstruction_abundance_holdout/dyad_dates.rds")
ma <- mean(log(dd_train$bee_act)); mb <- mean(log(dd_train$plant_act))

base <- read.csv("data/reconstruction_metaweb_holdout/pairs.csv") |>
  filter(site_year %in% h$SiteYear) |>
  select(site_year, plant, pollinator, n_dates, n_detected) |>
  left_join(rename(act("bee"), pollinator = species, bee_act = activity),
            by = c("site_year", "pollinator")) |>
  left_join(rename(act("plant"), plant = species, plant_act = activity),
            by = c("site_year", "plant")) |>
  mutate(za = log(bee_act) - ma, zb = log(plant_act) - mb) |>
  left_join(held, by = c("site_year", "plant", "pollinator")) |>
  mutate(y = coalesce(y, 0L))
stopifnot(!anyNA(base$za), !anyNA(base$zb))

det_abund <- function(theta) {
  th <- theta |> filter(kept) |> slice_sample(n = n_draws)
  lam <- outer(base$za, th$b1) + outer(base$zb, th$b2) +
    matrix(th$b0, nrow(base), nrow(th), byrow = TRUE)
  rowMeans(1 - exp(-exp(lam)))
}
hyper <- read.csv("data/reconstruction_pooled_holdout/hyper.csv") |> filter(kept) |>
  slice_sample(n = n_draws)
det_beta <- rowMeans(outer(base$n_detected, hyper$beta, `+`) /
                       outer(base$n_dates, hyper$alpha + hyper$beta, `+`))
d_ab <- det_abund(read.csv("data/reconstruction_abundance_holdout/theta.csv"))
d_mw <- det_abund(read.csv("data/reconstruction_metaweb_holdout/params.csv"))

prob_of <- function(dir) {
  read.csv(file.path(dir, "pairs.csv")) |>
    select(site_year, plant, pollinator, prob) |>
    right_join(select(base, site_year, plant, pollinator), by = c("site_year", "plant", "pollinator")) |>
    pull(prob)
}
q <- exp(lq)

# pair-effect model: average over stored posterior states, since detection
# depends on each pair's sampled strength
pair_dir <- "data/reconstruction_metaweb_pair_holdout"
pair_rec <- NULL
if (file.exists(file.path(pair_dir, "pairs.csv"))) {
  key <- paste(base$site_year, base$plant, base$pollinator)
  pr <- sapply(list.files(pair_dir, "^chain_[0-9]+[.]rds$", full.names = TRUE), function(f) {
    ch <- readRDS(f)
    i <- match(key, ch$keys); s <- seq_len(ch$store$i)
    stopifnot(!anyNA(i))
    pA <- ch$store$pA[i, s, drop = FALSE]
    th <- ch$store$theta[s, , drop = FALSE]
    lam <- outer(base$za, th[, 2]) + outer(base$zb, th[, 3]) +
      matrix(th[, 1], nrow(base), length(s), byrow = TRUE) + ch$store$eps[ch$mw[i], s, drop = FALSE]
    rowMeans(pA * (1 - exp(-exp(lam))) + (1 - pA) * q)
  })
  pair_rec <- rowMeans(pr)
}

preds <- bind_rows(
  mutate(base, model = "Recorded only", p_pre = NA_real_, p_link = as.numeric(n_detected > 0), p_det = d_ab),
  mutate(base, model = "Pooled Beta", p_link = prob_of("data/reconstruction_pooled_holdout"), p_det = det_beta),
  mutate(base, model = "Abundance", p_link = prob_of("data/reconstruction_abundance_holdout"), p_det = d_ab),
  mutate(base, model = "Metaweb", p_link = prob_of("data/reconstruction_metaweb_holdout"), p_det = d_mw),
  if (!is.null(pair_rec)) mutate(base, model = "Metaweb + pair", p_link = prob_of(pair_dir),
                                 p_det = NA_real_, p_pre = pair_rec)
) |>
  mutate(p_rec = coalesce(p_pre, p_link * p_det + (1 - p_link) * q),
         pair_class = if_else(n_detected > 0, "Recorded before", "Not recorded before"),
         model = factor(model, levels = c("Recorded only", "Pooled Beta", "Abundance", "Metaweb",
                                          "Metaweb + pair")))
stopifnot(!anyNA(preds$p_rec))

auc <- function(p, y) {
  r <- rank(p); n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
summary_tab <- bind_rows(
  preds |> mutate(pair_class = "All pairs"),
  preds
) |>
  group_by(model, pair_class) |>
  summarise(pairs = n(), recorded = sum(y), predicted = sum(p_rec),
            log_score = mean(y * log(p_rec) + (1 - y) * log1p(-p_rec)),
            brier = mean((y - p_rec)^2),
            auc = auc(p_rec, y), .groups = "drop")

# records on the held-out dates involving a species absent from the other dates
new_species <- held |>
  filter(site_year %in% h$SiteYear) |>
  anti_join(select(base, site_year, plant, pollinator), by = c("site_year", "plant", "pollinator")) |>
  nrow()

write.csv(select(preds, model, site_year, plant, pollinator, n_dates, n_detected, za, zb,
                 y, p_link, p_det, p_rec, pair_class),
          file.path(out_dir, "pairs.csv"), row.names = FALSE)
write.csv(summary_tab, file.path(out_dir, "summary.csv"), row.names = FALSE)
writeLines(as.character(c(held_out_dates = nrow(h), pairs_recorded = sum(held$site_year %in% h$SiteYear),
                          with_new_species = new_species)),
           file.path(out_dir, "counts.txt"))

if (sys.nframe() == 0L) {
  options(width = 150)
  cat(sprintf("%d held-out dates; %d pairs recorded on them, %d involving a species not seen on the other dates\n",
              nrow(h), sum(held$site_year %in% h$SiteYear), new_species))
  print(as.data.frame(summary_tab), digits = 3)
}
