# Held-out-date check of the variants (R/variants/holdout.R). The four models
# of the report are scored by R/holdout_scores.R, which adds the rows written
# here to its tables. A model whose fit is missing is skipped.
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
#   - metaweb (model 3): plant activity from visitation alone;
#   - metaweb + floral (variant 3a): as the metaweb model, with the plant
#     activity that uses bloom presence from the floral survey of the held-out
#     date (ECO_FLORAL=1);
#   - metaweb + pair effect: averaged over stored posterior states of P(link),
#     the pair's strength and b (R/variants/reconstruct_metaweb_pair.R); also with
#     bloom presence (ECO_FLORAL=1), and the weighted model fitted to specimen
#     counts (ECO_COUNTS=1, model 4; with bloom, variant 4a), whose detection
#     is 1 - (phi / (phi + lambda))^phi;
#   - metaweb + date effect: the held-out date's effect is unknown, so
#     detection is averaged over delta ~ N(0, omega^2) (Gauss-Hermite) and
#     draws of (b, omega) (R/variants/reconstruct_metaweb_date.R);
#   - metaweb + pooled Beta: as the pooled Beta, with its own (alpha, beta)
#     and link probabilities (R/variants/reconstruct_metaweb_beta.R);
#   - "recorded only": P(link) = 1 for pairs recorded on the other dates and 0
#     otherwise (the observed network), with model 3's detection;
#     "recorded only + date" the same with the date-effect model's detection.
# P(link) and the detection draws are combined as posterior means, ignoring
# their posterior correlation.
#
# Two scores:
#   - unconditional (summary.csv): every pair of species seen on the other
#     dates, so a model is also judged on whether the species themselves turn
#     up on the held-out date, which none of the models describes;
#   - conditional (summary_conditional.csv, the main score): only pairs whose
#     plant and bee were both netted on the held-out date, each predicted
#     given that. Both species are caught if the pair is recorded, or if the
#     bee is recorded with another plant and the plant with another bee, so
#       P(rec | both caught) = p / (p + (1 - p) A B),
#       A = 1 - prod_{other plants i'} (1 - p_i'j),
#       B = 1 - prod_{other bees j'} (1 - p_ij'),
#     treating dyads as independent and using only the pairs of the training
#     species (a species can also be caught with one new to the site-year).
#
# Output (data/holdout_check/): pairs.csv (one row per pair x model),
#   summary.csv, summary_conditional.csv, counts.txt
# Usage: Rscript R/variants/holdout_check.R

suppressPackageStartupMessages(library(dplyr))
source("R/variants/holdout.R")

lq <- log(1e-4)
n_draws <- 400L
out_dir <- "data/holdout_check"
dir.create(out_dir, showWarnings = FALSE)
set.seed(20261205L)

spec <- load_spec(holdout = FALSE)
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

base <- read.csv("data/reconstruction_abundance_holdout/pairs.csv") |>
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

det_abund <- function(theta, za = base$za, zb = base$zb) {
  th <- theta |> filter(kept) |> slice_sample(n = n_draws)
  lam <- outer(za, th$b1) + outer(zb, th$b2) +
    matrix(th$b0, nrow(base), nrow(th), byrow = TRUE)
  rowMeans(1 - exp(-exp(lam)))
}
# fits of the old scripts for models 1, 3 and 4, scored if they are still there
has <- function(dir, f = "pairs.csv") file.exists(file.path(dir, f))
po_dir <- "data/reconstruction_pooled_holdout"
det_beta <- NULL
if (has(po_dir, "hyper.csv")) {
  hyper <- read.csv(file.path(po_dir, "hyper.csv")) |> filter(kept) |> slice_sample(n = n_draws)
  det_beta <- rowMeans(outer(base$n_detected, hyper$beta, `+`) /
                         outer(base$n_dates, hyper$alpha + hyper$beta, `+`))
}
d_ab <- det_abund(read.csv("data/reconstruction_abundance_holdout/theta.csv"))
mw_dir <- "data/reconstruction_metaweb_holdout"
d_mw <- if (has(mw_dir, "params.csv")) det_abund(read.csv(file.path(mw_dir, "params.csv")))

# models with bloom presence from the floral surveys in the plant activity
# (ECO_FLORAL=1): their own activities for the held-out dates, centred on
# their own training dyad-dates
act_fl <- function(what) {
  read.csv(file.path("data/abundance_floral_holdout", sprintf("%s_activity.csv", what))) |>
    filter(held_out) |>
    select(site_year, species, activity)
}
z_floral <- function(dir) {
  dd_fl <- readRDS(file.path(dir, "dyad_dates.rds"))
  z <- base |>
    select(site_year, plant, pollinator) |>
    left_join(rename(act_fl("bee"), pollinator = species, bee_act = activity),
              by = c("site_year", "pollinator")) |>
    left_join(rename(act_fl("plant"), plant = species, plant_act = activity),
              by = c("site_year", "plant")) |>
    mutate(za = log(bee_act) - mean(log(dd_fl$bee_act)),
           zb = log(plant_act) - mean(log(dd_fl$plant_act)))
  stopifnot(!anyNA(z$za), !anyNA(z$zb))
  z
}
fl_dir <- "data/reconstruction_metaweb_floral_holdout"
d_fl <- NULL
if (file.exists(file.path(fl_dir, "params.csv"))) {
  z_fl <- z_floral(fl_dir)
  d_fl <- det_abund(read.csv(file.path(fl_dir, "params.csv")), z_fl$za, z_fl$zb)
}

# date-effect model: detection averaged over the unknown effect of the date
gh_normal <- function(n) {
  J <- matrix(0, n, n)
  off <- sqrt(seq_len(n - 1L))
  J[cbind(seq_len(n - 1L), 2:n)] <- off
  J[cbind(2:n, seq_len(n - 1L))] <- off
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(x = e$values[o], w = e$vectors[1L, o]^2)
}
date_dir <- "data/reconstruction_metaweb_date_holdout"
d_dt <- NULL
if (file.exists(file.path(date_dir, "params.csv"))) {
  gh <- gh_normal(15L)
  th <- read.csv(file.path(date_dir, "params.csv")) |> filter(kept) |> slice_sample(n = n_draws)
  lin <- outer(base$za, th$b1) + outer(base$zb, th$b2) +
    matrix(th$b0, nrow(base), nrow(th), byrow = TRUE)
  d_dt <- Reduce(`+`, lapply(seq_along(gh$x), function(g) {
    gh$w[g] * (1 - exp(-exp(lin + matrix(th$omega * gh$x[g], nrow(base), nrow(th), byrow = TRUE))))
  }))
  d_dt <- rowMeans(d_dt)
}

mb_dir <- "data/reconstruction_metaweb_beta_holdout"
d_mb <- NULL
if (file.exists(file.path(mb_dir, "params.csv"))) {
  hb <- read.csv(file.path(mb_dir, "params.csv")) |> filter(kept) |> slice_sample(n = n_draws)
  d_mb <- rowMeans(outer(base$n_detected, hb$beta, `+`) /
                     outer(base$n_dates, hb$alpha + hb$beta, `+`))
}

prob_of <- function(dir) {
  read.csv(file.path(dir, "pairs.csv")) |>
    select(site_year, plant, pollinator, prob) |>
    right_join(select(base, site_year, plant, pollinator), by = c("site_year", "plant", "pollinator")) |>
    pull(prob)
}
q <- exp(lq)

# pair-effect models: average over stored posterior states, since detection
# depends on each pair's sampled strength. With a fourth stored parameter
# (phi, the count model) detection is negative binomial.
pair_pred <- function(dir, za = base$za, zb = base$zb) {
  if (!file.exists(file.path(dir, "pairs.csv"))) return(NULL)
  key <- paste(base$site_year, base$plant, base$pollinator)
  pr <- sapply(list.files(dir, "^chain_[0-9]+[.]rds$", full.names = TRUE), function(f) {
    ch <- readRDS(f)
    i <- match(key, ch$keys); s <- seq_len(ch$store$i)
    stopifnot(!anyNA(i))
    pA <- ch$store$pA[i, s, drop = FALSE]
    th <- ch$store$theta[s, , drop = FALSE]
    lam <- exp(outer(za, th[, 2]) + outer(zb, th[, 3]) +
                 matrix(th[, 1], nrow(base), length(s), byrow = TRUE) + ch$store$eps[ch$mw[i], s, drop = FALSE])
    det <- if (ncol(th) >= 4L) {
      phi <- matrix(th[, 4], nrow(base), length(s), byrow = TRUE)
      -expm1(-phi * log1p(lam / phi))
    } else -expm1(-lam)
    rowMeans(pA * det + (1 - pA) * q)
  })
  rowMeans(pr)
}
pair_dir <- "data/reconstruction_metaweb_pair_holdout"
pair_rec <- pair_pred(pair_dir)
pf_dir <- "data/reconstruction_metaweb_pair_floral_holdout"
cf_dir <- "data/reconstruction_metaweb_count_floral_holdout"
cn_dir <- "data/reconstruction_metaweb_count_holdout"
cn_rec <- pair_pred(cn_dir)
pf_rec <- if (file.exists(file.path(pf_dir, "pairs.csv"))) with(z_floral(pf_dir), pair_pred(pf_dir, za, zb))
cf_rec <- if (file.exists(file.path(cf_dir, "pairs.csv"))) with(z_floral(cf_dir), pair_pred(cf_dir, za, zb))

preds <- bind_rows(
  if (!is.null(d_mw)) mutate(base, model = "Recorded only", p_pre = NA_real_,
                             p_link = as.numeric(n_detected > 0), p_det = d_mw),
  if (!is.null(det_beta)) mutate(base, model = "Pooled Beta", p_pre = NA_real_,
                                 p_link = prob_of(po_dir), p_det = det_beta),
  mutate(base, model = "Abundance", p_pre = NA_real_,
         p_link = prob_of("data/reconstruction_abundance_holdout"), p_det = d_ab),
  if (!is.null(d_fl)) mutate(base, model = "Metaweb + floral", p_pre = NA_real_,
                             p_link = prob_of(fl_dir), p_det = d_fl),
  if (!is.null(d_mw)) mutate(base, model = "Metaweb", p_pre = NA_real_, p_link = prob_of(mw_dir), p_det = d_mw),
  if (!is.null(pair_rec)) mutate(base, model = "Metaweb + pair", p_link = prob_of(pair_dir),
                                 p_det = NA_real_, p_pre = pair_rec),
  if (!is.null(pf_rec)) mutate(base, model = "Metaweb + floral + pair", p_link = prob_of(pf_dir),
                               p_det = NA_real_, p_pre = pf_rec),
  if (!is.null(cf_rec)) mutate(base, model = "Metaweb + floral + counts", p_link = prob_of(cf_dir),
                               p_det = NA_real_, p_pre = cf_rec),
  if (!is.null(cn_rec)) mutate(base, model = "Metaweb + counts", p_link = prob_of(cn_dir),
                               p_det = NA_real_, p_pre = cn_rec),
  if (!is.null(d_mb)) mutate(base, model = "Metaweb Beta", p_pre = NA_real_,
                             p_link = prob_of(mb_dir), p_det = d_mb),
  if (!is.null(d_dt)) mutate(base, model = "Recorded only + date", p_pre = NA_real_,
                             p_link = as.numeric(n_detected > 0), p_det = d_dt),
  if (!is.null(d_dt)) mutate(base, model = "Metaweb + date", p_pre = NA_real_,
                             p_link = prob_of(date_dir), p_det = d_dt)
) |>
  mutate(p_rec = coalesce(p_pre, p_link * p_det + (1 - p_link) * q),
         pair_class = if_else(n_detected > 0, "Recorded before", "Not recorded before"),
         model = factor(model, levels = c("Recorded only", "Recorded only + date", "Pooled Beta",
                                          "Metaweb Beta", "Abundance", "Metaweb", "Metaweb + floral",
                                          "Metaweb + pair", "Metaweb + counts",
                                          "Metaweb + floral + pair", "Metaweb + floral + counts",
                                          "Metaweb + date")))
stopifnot(!anyNA(preds$p_rec))

# conditional on both species being netted on the held-out date
caught <- filter(held, site_year %in% h$SiteYear)
preds <- preds |>
  mutate(bee_caught = paste(site_year, pollinator) %in% paste(caught$site_year, caught$pollinator),
         plant_caught = paste(site_year, plant) %in% paste(caught$site_year, caught$plant),
         both_caught = bee_caught & plant_caught)
preds$p_cond <- p_given_caught(group_by(preds, model))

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
summary_cond <- bind_rows(
  preds |> mutate(pair_class = "All pairs"),
  preds
) |>
  filter(both_caught) |>
  group_by(model, pair_class) |>
  summarise(pairs = n(), recorded = sum(y), predicted = sum(p_cond),
            log_score = mean(y * log(p_cond) + (1 - y) * log1p(-p_cond)),
            brier = mean((y - p_cond)^2),
            auc = auc(p_cond, y), .groups = "drop")

# records on the held-out dates involving a species absent from the other dates
new_species <- held |>
  filter(site_year %in% h$SiteYear) |>
  anti_join(select(base, site_year, plant, pollinator), by = c("site_year", "plant", "pollinator")) |>
  nrow()

write.csv(select(preds, model, site_year, plant, pollinator, n_dates, n_detected, za, zb,
                 y, p_link, p_det, p_rec, both_caught, p_cond, pair_class),
          file.path(out_dir, "pairs.csv"), row.names = FALSE)
write.csv(summary_tab, file.path(out_dir, "summary.csv"), row.names = FALSE)
write.csv(summary_cond, file.path(out_dir, "summary_conditional.csv"), row.names = FALSE)
b1 <- filter(preds, model == "Abundance")
writeLines(as.character(c(held_out_dates = nrow(h), pairs_recorded = sum(held$site_year %in% h$SiteYear),
                          with_new_species = new_species, pairs = nrow(b1),
                          pairs_both_caught = sum(b1$both_caught),
                          recorded_both_caught = sum(b1$y[b1$both_caught]))),
           file.path(out_dir, "counts.txt"))

if (sys.nframe() == 0L) {
  options(width = 150)
  cat(sprintf("%d held-out dates; %d pairs recorded on them, %d involving a species not seen on the other dates\n",
              nrow(h), sum(held$site_year %in% h$SiteYear), new_species))
  cat("\nUnconditional:\n"); print(as.data.frame(summary_tab), digits = 3)
  cat(sprintf("\nConditional on both species netted on the held-out date (%d pairs, %d recorded):\n",
              sum(b1$both_caught), sum(b1$y[b1$both_caught])))
  print(as.data.frame(summary_cond), digits = 3)
}
