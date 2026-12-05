# Species occupancy: whether a species known in a site-year is netted on a
# sampling date, as a layer beside the latent network models.
#
# The network models predict whether a plant x bee pair is recorded on a
# date and are scored on held-out dates given that both species were netted
# on it (R/holdout_scores.R). Whether a species turns up on the date is not
# modelled. This script adds that layer on the held-out design of
# R/activity.R (one date dropped from each of the 57 site-years with >= 4
# dates). Everything is fitted on the training dates only.
#
#  1. Occupancy. For each species netted on a site-year's training dates,
#     the probability that it is netted (with any partner) on a date, bees
#     and plants separately. Specifications: the activity GLMMs as they are
#     (1 - exp(-activity), and the same with the activity model's lognormal
#     noise), a logistic calibration of the activity, and binomial GLMMs
#     with species seasonal curves and site, species x site and species x
#     site-year effects, with and without the activity; for plants each
#     with and without bloom presence in the date's floral survey (plus a
#     "no survey" term). The fitted ones are fitted to leave-one-date-out
#     rows of the training dates: on each training date, the species netted
#     on the site-year's other training dates, which is what a held-out date
#     looks like. The activity of such a row comes from an activity fit
#     without that date (folds that drop one date of every site-year, the
#     activity model of latentweb::fit_activity() refitted here).
#  2. Unconditional scores. P(pair recorded) = P(recorded | both netted) x
#     P(both netted): the network model's conditional prediction (as in
#     latentweb::score_heldout(), recomputed for all 4,980 pair-dates from
#     its p_rec) times joint presence from the occupancy layer. Joint
#     presence is taken either as independent or with a Plackett odds ratio
#     per pair class (number of other dates the pair was recorded on),
#     estimated on the leave-one-date-out pair rows of the training dates.
#     As a ceiling, the same with presence known (p_cond where both species
#     were netted, 0 elsewhere). The models' own unconditional p_rec implies
#     P(both netted) = p + (1 - p) A B, scored against the layer as well.
#  3. Species not netted on the site-year's other dates. Where the species
#     of those held-out records come from (the site in other years, other
#     sites, new to the study), and how well a simple logistic model of
#     regional seasonal prevalence, presence at the site in other years and
#     (plants) bloom predicts which of them turn up on a held-out date.
#
# Needs data/activity/holdout.rds (R/activity.R) and data/independent/
# (R/variants/independent_abundance.R); for step 2 the held-out fits in
# data/model_<n>_holdout/results.rds, and data/holdout_check/pairs.csv for
# the variants with bloom (3a, 3e, 4a) when it is there. Missing model fits
# are skipped. Does not need latentweb. The out-of-fold activities are
# cached in data/occupancy/activity_oof.rds and refitted when
# data/activity/holdout.rds is newer.
#
# Usage:  Rscript R/occupancy.R          (about 5 minutes, one core)
# Output (data/occupancy/):
#   occupancy_scores.csv        held-out log score, AUC, Brier, expected and
#                               netted species per side x specification
#   occupancy_coefficients.csv  fixed effects and variances of the fits
#   occupancy_predictions.rds   one row per held-out date x known species x
#                               specification: y, p
#   dependence.csv              co-presence on training dates by pair class:
#                               observed, expected if independent, Plackett
#                               odds ratio, per occupancy layer
#   joint_scores.csv            held-out log score of P(both species netted),
#                               occupancy layers against the network models
#   unconditional.csv           all 4,980 held-out pair-dates: log score,
#                               AUC, expected and actual records (all, new,
#                               repeat), own p_rec against occupancy x
#                               conditional, per model and layer
#   unconditional_diff.csv      occupancy x conditional minus own, with
#                               site-year bootstrap intervals
#   pairs.rds                   one row per pair-date x model: y, p_rec,
#                               p_cond, P(both) and the combined predictions
#   new_species.csv             held-out records whose species were not
#                               netted on the other dates, by origin
#   new_species_scores.csv      held-out scores of the candidate model
#   new_species_records.csv     what the candidate model expects of the
#                               records with an unseen species
#   figures/occupancy_scores.pdf, figures/occupancy_unconditional.pdf

suppressPackageStartupMessages({
  library(dplyr)
  library(lme4)
  library(ggplot2)
  library(patchwork)
})
source("R/data.R")
source("R/network_plots.R")
theme_set(theme_report())

out_dir <- "data/occupancy"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create("figures", showWarnings = FALSE)
t_start <- Sys.time()
set.seed(20261205)
sides <- c(bee = "pollinator", plant = "plant")

# ---------------------------------------------------------------------------
# Helpers

key <- function(...) paste(..., sep = "\r")
clip <- function(p) pmin(pmax(p, 1e-9), 1 - 1e-9)
log_score <- function(p, y) { p <- clip(p); mean(ifelse(y == 1, log(p), log1p(-p))) }
auc <- function(p, y) {
  r <- rank(p); n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
scores <- function(p, y) data.frame(n = length(y), observed = sum(y), expected = sum(p),
                                    log_score = log_score(p, y), auc = auc(p, y), brier = mean((y - p)^2))

# Gauss-Hermite nodes and weights for a standard normal
gh_normal <- function(n = 30) {
  J <- matrix(0, n, n)
  J[cbind(1:(n - 1), 2:n)] <- J[cbind(2:n, 1:(n - 1))] <- sqrt(1:(n - 1))
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = e$vectors[1, ]^2)
}
GH <- gh_normal(30)
# P(count > 0) for count ~ Poisson(exp(eta + e)), e ~ N(0, s2)
p_lognormal_poisson <- function(eta, s2) 1 - as.vector(exp(-exp(outer(eta, sqrt(s2) * GH$x, "+"))) %*% GH$w)
# E[plogis(eta + e)], e ~ N(0, s^2)
p_logitnormal <- function(eta, s) as.vector(plogis(outer(eta, s * GH$x, "+")) %*% GH$w)

# Joint probability of two binary events with margins p1, p2 and odds ratio psi
plackett <- function(p1, p2, psi) {
  psi <- rep_len(psi, length(p1))
  s <- 1 + (psi - 1) * (p1 + p2)
  ifelse(abs(psi - 1) < 1e-8, p1 * p2,
         (s - sqrt(pmax(s^2 - 4 * psi * (psi - 1) * p1 * p2, 0))) / (2 * (psi - 1)))
}
cell_prob <- function(p1, p2, p11, y1, y2)
  ifelse(y1 & y2, p11, ifelse(y1, p1 - p11, ifelse(y2, p2 - p11, 1 - p1 - p2 + p11)))
fit_psi <- function(p1, p2, y1, y2) {
  nll <- function(l) -sum(log(pmax(cell_prob(p1, p2, plackett(p1, p2, exp(l)), y1, y2), 1e-12)))
  exp(optimize(nll, c(-6, 8))$minimum)
}

# ---------------------------------------------------------------------------
# Inputs

inp <- read_inputs(holdout = TRUE)
train <- inp$train; test <- inp$test; held <- inp$held
cat(sprintf("Held-out design: %d training dates, %d held-out dates, %d held-out records\n",
            nrow(train$dates), nrow(held), nrow(test$records)))

# bloom presence of a plant on a date: in at least one quadrat of the date's
# floral survey (fl_in), and no survey for the date (fl_none)
add_bloom <- local({
  if (!file.exists("data/independent/site_dates.csv"))
    stop("data/independent/ is missing: run `Rscript R/variants/independent_abundance.R` first")
  sd <- read.csv("data/independent/site_dates.csv") |> select(network = SiteYear, date = Date, syd = syd.veg, has_veg)
  fl <- read.csv("data/independent/floral_cover.csv") |> select(syd, species = plant, quads)
  function(d) d |>
    left_join(sd, by = c("network", "date")) |>
    left_join(fl, by = c("syd", "species")) |>
    mutate(has_veg = coalesce(has_veg, FALSE),
           fl_none = as.integer(!has_veg), fl_in = as.integer(has_veg & coalesce(quads, 0L) > 0)) |>
    select(-syd, -quads, -has_veg)
})

# ---------------------------------------------------------------------------
# Out-of-fold activities of the training dates
#
# The activity model of latentweb::fit_activity() (Poisson-lognormal GLMM of
# the netted counts of every species of a site's pool on every date):
# refitted once per fold, each fold leaving out one training date of every
# site-year with at least two, and predicted on the dates left out.

fit_activity_side <- function(rec, dates, side) {
  sp <- rec[[side]]
  site_of <- dates$site[match(rec$network, dates$network)]
  cnt <- rowsum(rec$n, key(rec$network, rec$date, sp))[, 1]
  pool <- unique(data.frame(site = site_of, species = sp, stringsAsFactors = FALSE))
  d <- merge(dates, pool, by = "site")
  d$count <- unname(cnt[key(d$network, d$date, d$species)])
  d$count[is.na(d$count)] <- 0
  m <- data.frame(count = d$count, species = factor(d$species), network = factor(d$network),
                  sp_site = factor(key(d$species, d$site)), sp_network = factor(key(d$species, d$network)),
                  doy_s = (d$doy - 160) / 30, obs = factor(seq_len(nrow(d))))
  m$doy_s2 <- m$doy_s^2
  fit <- glmer(count ~ doy_s + doy_s2 + (1 + doy_s + doy_s2 | species) + (1 | network) +
                 (1 | sp_site) + (1 | sp_network) + (1 | obs),
               family = poisson, data = m[d$fitted, ], nAGQ = 0,
               control = glmerControl(optimizer = "bobyqa", calc.derivs = FALSE))
  s2 <- as.numeric(VarCorr(fit)$obs)
  keep <- !d$fitted
  eta <- predict(fit, newdata = m[keep, ], type = "link", allow.new.levels = TRUE,
                 re.form = ~ (1 + doy_s + doy_s2 | species) + (1 | network) + (1 | sp_site) + (1 | sp_network))
  data.frame(network = d$network[keep], date = d$date[keep], species = d$species[keep],
             eta = as.numeric(eta), s2 = s2, stringsAsFactors = FALSE)
}

oof_file <- file.path(out_dir, "activity_oof.rds")
if (file.exists(oof_file) && file.mtime(oof_file) > file.mtime(input_file(TRUE))) {
  oof <- readRDS(oof_file)
} else {
  folds <- train$dates |> group_by(network) |>
    mutate(fold = if (n() >= 2) sample.int(n()) else NA_integer_) |> ungroup()
  oof <- bind_rows(lapply(sort(unique(na.omit(folds$fold))), function(j) {
    t0 <- Sys.time()
    dts <- mutate(train$dates, fitted = !key(network, date) %in% with(filter(folds, fold == j), key(network, date)))
    rec <- train$records[key(train$records$network, train$records$date) %in% with(filter(dts, fitted), key(network, date)), ]
    out <- bind_rows(lapply(names(sides), function(s) mutate(fit_activity_side(rec, dts, sides[[s]]), side = s, fold = j)))
    cat(sprintf("activity fold %d: %d dates left out, %.0f s\n", j, sum(!dts$fitted),
                as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    out
  }))
  saveRDS(oof, oof_file)
}

# ---------------------------------------------------------------------------
# 1. Occupancy rows
#
# train: every training date t of a site-year x every species netted on the
#   site-year's other training dates (k_other of m_other dates); y = netted on t.
# test:  every held-out date x every species netted on the training dates.

presence <- function(rec, side) rec |>
  group_by(network, date, species = .data[[side]]) |> summarise(n = sum(n), .groups = "drop")

occ_rows <- function(s) {
  side <- sides[[s]]
  pr <- presence(train$records, side)
  k <- pr |> group_by(network, species) |> summarise(k = n(), spec = sum(n), .groups = "drop")
  nd <- count(train$dates, network, name = "n_train")
  loo <- k |>
    inner_join(train$dates, by = "network", relationship = "many-to-many") |>
    left_join(select(pr, network, date, species, n_t = n), by = c("network", "date", "species")) |>
    mutate(y = as.integer(!is.na(n_t)), k_other = k - y) |>
    filter(k_other > 0) |>
    left_join(nd, by = "network") |>
    mutate(m_other = n_train - 1L, set = "train") |>
    left_join(filter(oof, side == s) |> select(network, date, species, eta, s2), by = c("network", "date", "species"))
  act <- inp$activity[[side]]
  s2_test <- inp$activity$fits[[side]]$s2_obs
  tst <- k |>
    inner_join(held, by = "network") |>
    left_join(presence(test$records, side) |> select(network, date, species, n_t = n),
              by = c("network", "date", "species")) |>
    mutate(y = as.integer(!is.na(n_t)), k_other = k) |>
    left_join(nd, by = "network") |>
    mutate(m_other = n_train, set = "test") |>
    left_join(transmute(act, network, date, species, eta = log(activity) - s2_test / 2, s2 = s2_test),
              by = c("network", "date", "species"))
  d <- bind_rows(loo, tst) |> select(-n_t, -k, -spec, -n_train)
  if (anyNA(d$eta)) stop("activity missing for ", sum(is.na(d$eta)), " ", s, " rows")
  d <- d |> mutate(side = s, doy_s = (doy - 160) / 30, doy_s2 = doy_s^2, la = eta + s2 / 2,
                   site_year = network, sp_site = key(species, site), sp_sy = key(species, network),
                   site_date = key(network, date))
  if (s == "plant") d <- add_bloom(d) else d$fl_in <- d$fl_none <- 0L
  d
}
occ <- lapply(c(bee = "bee", plant = "plant"), occ_rows)
for (s in names(occ)) cat(sprintf("%s rows: %d training (%d netted), %d held-out (%d netted)\n", s,
                                  sum(occ[[s]]$set == "train"), sum(occ[[s]]$y[occ[[s]]$set == "train"]),
                                  sum(occ[[s]]$set == "test"), sum(occ[[s]]$y[occ[[s]]$set == "test"])))

re_terms <- "(1 + doy_s + doy_s2 | species) + (1 | site_year) + (1 | sp_site) + (1 | sp_sy)"
specs <- tibble::tribble(
  ~spec,                      ~label,                                ~type,       ~fixed,                                  ~plant_only,
  "poisson",                  "Activity: 1 - exp(-activity)",        "baseline",  NA,                                      FALSE,
  "lognormal",                "Activity with its lognormal noise",   "baseline",  NA,                                      FALSE,
  "calibrated",               "Calibrated activity",                 "glm",       "la",                                    FALSE,
  "calibrated_bloom",         "Calibrated activity + bloom",         "glm",       "la + fl_in + fl_none",                  TRUE,
  "seasonal",                 "Seasonal GLMM",                       "glmm",      "doy_s + doy_s2",                        FALSE,
  "seasonal_bloom",           "Seasonal GLMM + bloom",               "glmm",      "doy_s + doy_s2 + fl_in + fl_none",      TRUE,
  "seasonal_activity",        "Seasonal GLMM + activity",            "glmm",      "doy_s + doy_s2 + la",                   FALSE,
  "seasonal_activity_bloom",  "Seasonal GLMM + activity + bloom",    "glmm",      "doy_s + doy_s2 + la + fl_in + fl_none", TRUE)

# marginal probability of being netted, the site-date effect integrated out
fit_predict <- function(d, sp) {
  tr <- d[d$set == "train", ]
  if (sp$type == "baseline") {
    p <- if (sp$spec == "poisson") -expm1(-exp(d$la)) else p_lognormal_poisson(d$eta, d$s2[1])
    p[d$set == "train"] <- if (sp$spec == "poisson") -expm1(-exp(tr$la)) else p_lognormal_poisson(tr$eta, tr$s2[1])
    return(list(p = p, coef = NULL))
  }
  f <- as.formula(paste("y ~", sp$fixed, if (sp$type == "glmm") paste("+", re_terms, "+ (1 | site_date)")))
  if (sp$type == "glm") {
    fit <- glm(f, family = binomial, data = tr)
    co <- data.frame(term = names(coef(fit)), estimate = unname(coef(fit)), se = sqrt(diag(vcov(fit))))
    return(list(p = as.numeric(predict(fit, newdata = d, type = "response")), coef = co))
  }
  fit <- glmer(f, family = binomial, data = tr, nAGQ = 1,
               control = glmerControl(optimizer = "bobyqa", calc.derivs = FALSE))
  eta <- predict(fit, newdata = d, re.form = as.formula(paste("~", re_terms)), allow.new.levels = TRUE)
  vc <- as.data.frame(VarCorr(fit))
  s_date <- vc$sdcor[vc$grp == "site_date"]
  fe <- coef(summary(fit))
  co <- bind_rows(data.frame(term = rownames(fe), estimate = fe[, 1], se = fe[, 2]),
                  data.frame(term = paste0("sd(", vc$grp, ":", vc$var1, ifelse(is.na(vc$var2), "", paste0(",", vc$var2)), ")"),
                             estimate = vc$sdcor, se = NA_real_))
  list(p = p_logitnormal(as.numeric(eta), s_date), coef = co)
}

fits <- list(); coefs <- list()
for (s in names(occ)) for (i in seq_len(nrow(specs))) {
  sp <- specs[i, ]
  if (sp$plant_only && s != "plant") next
  t0 <- Sys.time()
  r <- fit_predict(occ[[s]], sp)
  fits[[paste(s, sp$spec)]] <- data.frame(side = s, spec = sp$spec, set = occ[[s]]$set, network = occ[[s]]$network,
                                          date = occ[[s]]$date, species = occ[[s]]$species,
                                          k_other = occ[[s]]$k_other, m_other = occ[[s]]$m_other,
                                          y = occ[[s]]$y, p = r$p, stringsAsFactors = FALSE)
  if (!is.null(r$coef)) coefs[[paste(s, sp$spec)]] <- data.frame(side = s, spec = sp$spec, r$coef)
  cat(sprintf("%-5s %-26s %5.1f s\n", s, sp$spec, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
occ_pred <- bind_rows(fits)
occ_test <- filter(occ_pred, set == "test")
occ_scores <- occ_test |>
  group_by(side, spec) |> group_modify(~ scores(.x$p, .x$y)) |> ungroup() |>
  left_join(select(specs, spec, label), by = "spec") |>
  mutate(spec = factor(spec, levels = specs$spec)) |> arrange(side, spec) |> mutate(spec = as.character(spec))
# also on the training rows (in-sample for the fitted specifications)
occ_scores_train <- filter(occ_pred, set == "train") |>
  group_by(side, spec) |> summarise(train_log_score = log_score(p, y), train_auc = auc(p, y), .groups = "drop")
occ_scores <- left_join(occ_scores, occ_scores_train, by = c("side", "spec"))
write.csv(occ_scores, file.path(out_dir, "occupancy_scores.csv"), row.names = FALSE)
write.csv(bind_rows(coefs), file.path(out_dir, "occupancy_coefficients.csv"), row.names = FALSE)
saveRDS(select(occ_test, -set), file.path(out_dir, "occupancy_predictions.rds"))
cat("\nOccupancy on the held-out dates:\n")
print(as.data.frame(select(occ_scores, side, spec, n, observed, expected, log_score, auc, brier)), digits = 3)

# ---------------------------------------------------------------------------
# 2a. Joint presence of a bee and a plant
#
# Occupancy layers: a specification per side. On the training dates, the
# leave-one-date-out pair rows (bee and plant both known from the other
# dates) give observed co-presence against the product of the margins, and a
# Plackett odds ratio per pair class: recorded on 0, 1 or >= 2 other dates.

layers <- list(
  `Activity, Poisson` = c(bee = "poisson", plant = "poisson"),
  `Activity, lognormal` = c(bee = "lognormal", plant = "lognormal"),
  `Calibrated activity` = c(bee = "calibrated", plant = "calibrated"),
  `Calibrated activity + bloom` = c(bee = "calibrated", plant = "calibrated_bloom"),
  `Seasonal GLMM + activity` = c(bee = "seasonal_activity", plant = "seasonal_activity"),
  `Seasonal GLMM + activity + bloom` = c(bee = "seasonal_activity", plant = "seasonal_activity_bloom"))
pair_class <- function(n_det) factor(pmin(n_det, 2), levels = 0:2, labels = c("0", "1", "2+"))

rec_tr <- distinct(train$records, network, date, plant, pollinator)
ndet_tr <- count(rec_tr, network, plant, pollinator, name = "n_det")
pair_rows <- function(set_name) {
  b <- filter(occ_pred, side == "bee", set == set_name, spec == "poisson") |> select(network, date, pollinator = species, yb = y)
  p <- filter(occ_pred, side == "plant", set == set_name, spec == "poisson") |> select(network, date, plant = species, yp = y)
  d <- inner_join(b, p, by = c("network", "date"), relationship = "many-to-many") |>
    left_join(ndet_tr, by = c("network", "plant", "pollinator")) |>
    mutate(n_det = coalesce(n_det, 0L))
  if (set_name == "train") d <- d |>
    left_join(mutate(rec_tr, rec_t = 1L), by = c("network", "date", "plant", "pollinator")) |>
    mutate(n_det = n_det - coalesce(rec_t, 0L)) |> select(-rec_t)
  mutate(d, class = pair_class(n_det))
}
margins <- function(d, set_name, layer) {
  get <- function(s, sp) filter(occ_pred, side == s, set == set_name, spec == sp) |> select(network, date, species, p)
  d |>
    left_join(rename(get("bee", layer[["bee"]]), pollinator = species, pb = p), by = c("network", "date", "pollinator")) |>
    left_join(rename(get("plant", layer[["plant"]]), plant = species, pp = p), by = c("network", "date", "plant"))
}
pairs_tr <- pair_rows("train")
dep <- bind_rows(lapply(names(layers), function(L) {
  d <- margins(pairs_tr, "train", layers[[L]])
  d |> group_by(class) |>
    summarise(pair_dates = n(), both_observed = sum(yb & yp), both_expected_indep = sum(pb * pp),
              psi = fit_psi(pb, pp, yb, yp), .groups = "drop") |>
    mutate(layer = L, .before = 1)
})) |>
  mutate(ratio_observed_indep = both_observed / both_expected_indep)
write.csv(dep, file.path(out_dir, "dependence.csv"), row.names = FALSE)
cat("\nCo-presence of bee and plant on training dates (leave one date out):\n")
print(as.data.frame(dep), digits = 3)
psi_of <- function(L, class) dep$psi[dep$layer == L][match(class, dep$class[dep$layer == L])]

# ---------------------------------------------------------------------------
# 2b. The network models on all held-out pair-dates

model_labels <- c(model_1 = "1. Pooled Beta", model_2 = "2. Metaweb", model_3 = "3. Metaweb + abundance",
                  model_4 = "4. Interaction rates")
variant_labels <- c(`Metaweb + floral` = "3a. 3 + bloom", `Metaweb + floral + pair` = "3e. 3c + bloom",
                    `Metaweb + floral + counts` = "4a. 4 + bloom")
# the conditional prediction of latentweb::score_heldout(), for every pair-date
add_p_cond <- function(d) {
  l0 <- log1p(-d$p_rec)
  lA <- ave(l0, key(d$network, d$date, d$pollinator), FUN = sum) - l0
  lB <- ave(l0, key(d$network, d$date, d$plant), FUN = sum) - l0
  AB <- -expm1(lA) * -expm1(lB)
  d$p_both_model <- d$p_rec + (1 - d$p_rec) * AB
  d$p_cond <- d$p_rec / d$p_both_model
  d
}
read_scores <- function() {
  out <- list()
  for (m in names(model_labels)) {
    f <- file.path(model_dir(m, TRUE), "results.rds")
    if (!file.exists(f)) { message("skipping ", m, ": ", f, " not found"); next }
    s <- readRDS(f)$score$pairs
    s0 <- s
    s <- add_p_cond(s[c("network", "date", "plant", "pollinator", "p_rec", "recorded", "both_caught")])
    bc <- s0$both_caught
    if (max(abs(s$p_cond[bc] - s0$p_cond[bc])) > 1e-8) stop("p_cond of ", m, " does not match score_heldout()")
    out[[m]] <- mutate(s, model = model_labels[[m]])
  }
  old <- "data/holdout_check/pairs.csv"
  if (length(out) && file.exists(old)) {
    base <- out[[1]]
    v <- read.csv(old) |> filter(model %in% names(variant_labels))
    for (vm in unique(v$model)) {
      x <- filter(v, model == vm)
      i <- match(key(base$network, base$plant, base$pollinator), key(x$site_year, x$plant, x$pollinator))
      if (anyNA(i) || nrow(x) != nrow(base)) { message("skipping ", vm, ": not scored on the same pairs"); next }
      out[[vm]] <- add_p_cond(mutate(base[c("network", "date", "plant", "pollinator", "recorded", "both_caught")],
                                     p_rec = x$p_rec[i])) |> mutate(model = variant_labels[[vm]])
    }
  }
  bind_rows(out)
}
sc <- read_scores()

if (nrow(sc)) {
  pairs_te <- pair_rows("test")
  sc <- sc |>
    left_join(select(pairs_te, network, date, plant, pollinator, yb, yp, n_det, class),
              by = c("network", "date", "plant", "pollinator"))
  if (anyNA(sc$class)) stop("held-out pairs without occupancy rows")
  if (any((sc$yb & sc$yp) != sc$both_caught)) stop("occupancy rows disagree with both_caught")
  sc$y <- as.integer(sc$recorded)
  sc$record_class <- if_else(sc$n_det > 0, "Repeat", "New")
  for (L in names(layers)) {
    m <- margins(sc, "test", layers[[L]])
    sc[[paste0("both_indep|", L)]] <- m$pb * m$pp
    sc[[paste0("both_plackett|", L)]] <- plackett(m$pb, m$pp, psi_of(L, sc$class))
  }
  both_cols <- grep("^both_(indep|plackett)\\|", names(sc), value = TRUE)
  for (b in both_cols) sc[[sub("^both_", "occ_", b)]] <- sc$p_cond * sc[[b]]
  # the ceiling: occupancy known exactly (p_cond on the pairs whose species
  # were both netted, 0 elsewhere)
  sc[["occ_oracle|Both species' presence known"]] <- sc$p_cond * sc$both_caught

  # joint presence on the held-out dates: occupancy layers against the
  # models' own P(both netted) = p + (1 - p) A B
  base1 <- filter(sc, model == first(model))
  joint <- bind_rows(
    bind_rows(lapply(both_cols, function(b) cbind(source = sub("^both_", "", b), scores(base1[[b]], base1$both_caught)))),
    sc |> group_by(source = paste0("model|", model)) |> group_modify(~ scores(.x$p_both_model, .x$both_caught)) |> ungroup()) |>
    tidyr::separate(source, c("dependence", "layer"), sep = "\\|")
  write.csv(joint, file.path(out_dir, "joint_scores.csv"), row.names = FALSE)
  cat("\nP(both species netted) on the 4,980 held-out pair-dates:\n")
  print(as.data.frame(joint), digits = 3)

  # unconditional scores
  pred_cols <- c("p_rec", grep("^occ_", names(sc), value = TRUE))
  one_score <- function(d, col) {
    p <- d[[col]]
    data.frame(pair_dates = nrow(d), records = sum(d$y), expected = sum(p),
               new_records = sum(d$y[d$record_class == "New"]), expected_new = sum(p[d$record_class == "New"]),
               repeat_records = sum(d$y[d$record_class == "Repeat"]), expected_repeat = sum(p[d$record_class == "Repeat"]),
               log_score = log_score(p, d$y), auc = auc(p, d$y),
               log_score_new = log_score(p[d$record_class == "New"], d$y[d$record_class == "New"]),
               log_score_repeat = log_score(p[d$record_class == "Repeat"], d$y[d$record_class == "Repeat"]))
  }
  unc <- bind_rows(lapply(split(sc, sc$model), function(d) bind_rows(lapply(pred_cols, function(col)
    cbind(model = d$model[1], prediction = col, one_score(d, col)))))) |>
    mutate(dependence = case_when(prediction == "p_rec" ~ "own", grepl("indep", prediction) ~ "independent",
                                  grepl("oracle", prediction) ~ "oracle", TRUE ~ "Plackett"),
           layer = if_else(prediction == "p_rec", "Model's own unconditional", sub("^occ_[a-z]+\\|", "", prediction)),
           .after = model) |> select(-prediction)
  write.csv(unc, file.path(out_dir, "unconditional.csv"), row.names = FALSE)

  # paired differences with the model's own prediction, site-year bootstrap
  B <- 2000
  nets <- sort(unique(sc$network))
  boot_idx <- replicate(B, sample(nets, replace = TRUE), simplify = FALSE)
  diffs <- bind_rows(lapply(split(sc, sc$model), function(d) {
    own <- ifelse(d$y == 1, log(clip(d$p_rec)), log1p(-clip(d$p_rec)))
    bind_rows(lapply(setdiff(pred_cols, "p_rec"), function(col) {
      p <- clip(d[[col]])
      dl <- ifelse(d$y == 1, log(p), log1p(-p)) - own
      s <- tapply(dl, d$network, sum)[nets]; n <- tapply(dl, d$network, length)[nets]
      bt <- vapply(boot_idx, function(b) sum(s[b]) / sum(n[b]), 0)
      data.frame(model = d$model[1], dependence = c(indep = "independent", plackett = "Plackett", oracle = "oracle")[[sub("^occ_([a-z]+)\\|.*", "\\1", col)]],
                 layer = sub("^occ_[a-z]+\\|", "", col), diff = mean(dl),
                 lo = unname(quantile(bt, 0.025)), hi = unname(quantile(bt, 0.975)))
    }))
  }))
  write.csv(diffs, file.path(out_dir, "unconditional_diff.csv"), row.names = FALSE)

  keep <- c("model", "network", "date", "plant", "pollinator", "y", "both_caught", "n_det", "record_class",
            "p_rec", "p_both_model", "p_cond", both_cols, grep("^occ_", names(sc), value = TRUE))
  saveRDS(sc[keep], file.path(out_dir, "pairs.rds"))

  cat("\nUnconditional, all held-out pair-dates (PROVISIONAL while the model fits are short runs):\n")
  print(as.data.frame(unc |> filter(dependence %in% c("own", "Plackett", "oracle")) |>
                        select(model, dependence, layer, expected, expected_new, expected_repeat, log_score, auc)),
        digits = 3)
  cat("\nDifference in log score from the model's own (site-year bootstrap 95% interval):\n")
  print(as.data.frame(filter(diffs, dependence == "Plackett")), digits = 3)
} else {
  message("no held-out model fit found: step 2 skipped")
}

# ---------------------------------------------------------------------------
# 3. Species not netted on the site-year's other dates
#
# Candidates on a date of a site-year: every species netted somewhere in the
# training records (other dates excluded from nothing but the date itself)
# that was not netted on the site-year's other dates. Origin: the site in
# other years, other sites only. Predictors: regional seasonal prevalence
# (share of all other training dates within 21 days of the day of year on
# which the species was netted), share of the site's other site-years in
# which it was netted, and for plants bloom presence. Fitted by logistic
# regression to the training dates (leave one date out), scored on the
# held-out dates.

all_dates <- bind_rows(mutate(train$dates, set = "train"), mutate(held, set = "test"))
cand_rows <- function(s) {
  side <- sides[[s]]
  pr <- bind_rows(presence(train$records, side), presence(test$records, side)) |>
    left_join(select(all_dates, network, date, site, set), by = c("network", "date"))
  pr_tr <- filter(pr, set == "train")
  pool <- sort(unique(pr_tr$species))
  n_dates_sp <- table(pr_tr$species)   # training dates on which a species was netted
  # seasonal prevalence over the other training dates, by matrices
  td <- train$dates
  P <- matrix(0L, nrow(td), length(pool), dimnames = list(key(td$network, td$date), pool))
  P[cbind(match(key(pr_tr$network, pr_tr$date), rownames(P)), match(pr_tr$species, pool))] <- 1L
  W <- outer(all_dates$doy, td$doy, function(a, b) abs(a - b) <= 21) * 1
  self <- match(key(all_dates$network, all_dates$date), rownames(P))
  W[cbind(seq_len(nrow(W)), self)[!is.na(self), , drop = FALSE]] <- 0
  prev <- (W %*% P) / rowSums(W)
  # site-years of each site in which a species was netted (training records)
  sy_sp <- distinct(pr_tr, site, network, species)
  n_sy_site <- distinct(all_dates, site, network) |> count(site, name = "n_sy")
  out <- lapply(seq_len(nrow(all_dates)), function(i) {
    dt <- all_dates[i, ]
    own <- pr_tr$species[pr_tr$network == dt$network & pr_tr$date != dt$date]
    only_here <- names(n_dates_sp)[n_dates_sp == 1 & names(n_dates_sp) %in%
                                     pr_tr$species[pr_tr$network == dt$network & pr_tr$date == dt$date]]
    cand <- setdiff(pool, c(own, only_here))
    on_site <- sy_sp |> filter(site == dt$site, network != dt$network, species %in% cand) |> count(species)
    data.frame(network = dt$network, site = dt$site, date = dt$date, doy = dt$doy, set = dt$set,
               species = cand, prev = prev[i, cand], n_other_sy = coalesce(on_site$n[match(cand, on_site$species)], 0L),
               stringsAsFactors = FALSE)
  })
  d <- bind_rows(out) |>
    left_join(n_sy_site, by = "site") |>
    mutate(site_share = if_else(n_sy > 1, n_other_sy / (n_sy - 1), 0),
           origin = if_else(n_other_sy > 0, "Site, other years", "Other sites only"),
           lprev = log(prev + 0.002), side = s) |>
    left_join(select(pr, network, date, species, n), by = c("network", "date", "species")) |>
    mutate(y = as.integer(!is.na(n))) |> select(-n)
  # rows of training dates with no other date in the site-year carry no information
  multi <- count(train$dates, network) |> filter(n >= 2) |> pull(network)
  d <- filter(d, set == "test" | network %in% multi)
  if (s == "plant") add_bloom(d) else mutate(d, fl_in = 0L, fl_none = 0L)
}
cand <- lapply(c(bee = "bee", plant = "plant"), cand_rows)

# origin of the held-out records with an unseen species
rec_te <- test$records
known <- function(side) key(train$records$network, train$records[[side]])
rec_te$new_bee <- !key(rec_te$network, rec_te$pollinator) %in% known("pollinator")
rec_te$new_plant <- !key(rec_te$network, rec_te$plant) %in% known("plant")
origin_of <- function(s, sp_col) {
  c_te <- filter(cand[[s]], set == "test")
  o <- c_te$origin[match(key(rec_te$network, rec_te[[sp_col]]), key(c_te$network, c_te$species))]
  if_else(is.na(o), "New to the study", o)
}
rec_te$bee_origin <- if_else(rec_te$new_bee, origin_of("bee", "pollinator"), "Known")
rec_te$plant_origin <- if_else(rec_te$new_plant, origin_of("plant", "plant"), "Known")
new_tab <- rec_te |> filter(new_bee | new_plant) |>
  count(bee_origin, plant_origin, name = "records") |> arrange(-records)
sp_tab <- bind_rows(
  rec_te |> filter(new_bee) |> distinct(network, species = pollinator, origin = bee_origin) |> mutate(side = "bee"),
  rec_te |> filter(new_plant) |> distinct(network, species = plant, origin = plant_origin) |> mutate(side = "plant")) |>
  count(side, origin, name = "species_dates")
cand_base <- bind_rows(lapply(cand, function(d) filter(d, set == "test"))) |>
  group_by(side, origin) |> summarise(candidates = n(), netted = sum(y), rate = mean(y), .groups = "drop")
write.csv(bind_rows(mutate(new_tab, table = "records by origin of the unseen species"),
                    mutate(sp_tab, table = "unseen species x held-out date"),
                    mutate(cand_base, table = "candidates on held-out dates")),
          file.path(out_dir, "new_species.csv"), row.names = FALSE)
cat(sprintf("\n%d held-out records involve a species not netted on the site-year's other dates:\n",
            sum(rec_te$new_bee | rec_te$new_plant)))
print(as.data.frame(new_tab)); print(as.data.frame(sp_tab)); print(as.data.frame(cand_base), digits = 3)

cand_forms <- list(`Origin only` = y ~ origin,
                   `Seasonal prevalence + site` = y ~ origin + lprev + site_share,
                   `Seasonal prevalence + site + bloom` = y ~ origin + lprev + site_share + fl_in + fl_none)
cand_fit <- list()
cand_scores <- bind_rows(lapply(names(cand), function(s) bind_rows(lapply(names(cand_forms), function(fn) {
  if (grepl("bloom", fn) && s != "plant") return(NULL)
  d <- cand[[s]]
  fit <- glm(cand_forms[[fn]], family = binomial, data = filter(d, set == "train"))
  p <- predict(fit, newdata = d, type = "response")
  cand_fit[[paste(s, fn)]] <<- data.frame(side = s, model = fn, d[c("network", "date", "species", "origin", "set", "y")], p = p)
  te <- d$set == "test"
  top <- data.frame(net = d$network[te], p = p[te], y = d$y[te]) |> group_by(net) |>
    arrange(-p, .by_group = TRUE) |> slice_head(n = 5) |> ungroup()
  cbind(side = s, model = fn, scores(p[te], d$y[te]),
        netted_in_top5 = sum(top$y), coef = paste(sprintf("%s=%.2f", names(coef(fit)), coef(fit)), collapse = "; "))
}))))
write.csv(cand_scores, file.path(out_dir, "new_species_scores.csv"), row.names = FALSE)
cat("\nCandidate (unseen) species on held-out dates:\n")
print(as.data.frame(select(cand_scores, -coef)), digits = 3)

# What the candidate model could do for the records: a pair with an unseen
# species is recorded with P(bee netted) x P(plant netted) x r, r the share of
# such pairs recorded when both are netted on a training date (leave one
# date out), by whether the pair was recorded in other site-years (metaweb).
best_occ <- function(s) filter(occ_pred, side == s, spec == layers[["Calibrated activity + bloom"]][[s]]) |>
  select(network, date, species, set, p)
best_cand <- function(s) filter(bind_rows(cand_fit), side == s,
                                model == if (s == "plant") "Seasonal prevalence + site + bloom" else "Seasonal prevalence + site") |>
  select(network, date, species, set, p)
pres_all <- function(s) bind_rows(best_occ(s) |> mutate(new = FALSE), best_cand(s) |> mutate(new = TRUE))
ext_pairs <- function(set_name) {
  b <- filter(pres_all("bee"), set == set_name) |> select(network, date, pollinator = species, pb = p, new_b = new)
  p <- filter(pres_all("plant"), set == set_name) |> select(network, date, plant = species, pp = p, new_p = new)
  inner_join(b, p, by = c("network", "date"), relationship = "many-to-many") |> filter(new_b | new_p)
}
rec_all <- bind_rows(mutate(train$records, set = "train"), mutate(test$records, set = "test"))
ext_tr <- ext_pairs("train") |>
  left_join(distinct(rec_all, network, date, plant, pollinator) |> mutate(rec = 1L),
            by = c("network", "date", "plant", "pollinator")) |>
  mutate(rec = coalesce(rec, 0L))
# metaweb: pairs recorded on training dates of other site-years
mw_known <- function(d) {
  mw <- distinct(train$records, network, plant, pollinator)
  same <- key(d$plant, d$pollinator)
  cnt <- table(key(mw$plant, mw$pollinator))
  own <- key(d$network, d$plant, d$pollinator) %in% key(mw$network, mw$plant, mw$pollinator)
  as.integer(coalesce(as.integer(cnt[same]), 0L) - own > 0)
}
ext_tr$in_metaweb <- mw_known(ext_tr)
# both netted on the training date: who netted on it
netted_tr <- function(side) key(train$records$network, train$records$date, train$records[[side]])
ext_tr$both <- key(ext_tr$network, ext_tr$date, ext_tr$pollinator) %in% netted_tr("pollinator") &
  key(ext_tr$network, ext_tr$date, ext_tr$plant) %in% netted_tr("plant")
r_link <- ext_tr |> filter(both) |> group_by(in_metaweb) |> summarise(pairs = n(), recorded = sum(rec), r = mean(rec), .groups = "drop")
ext_te <- ext_pairs("test") |>
  left_join(distinct(test$records, network, date, plant, pollinator) |> mutate(rec = 1L),
            by = c("network", "date", "plant", "pollinator")) |>
  mutate(rec = coalesce(rec, 0L), in_metaweb = mw_known(pick(everything())),
         p = pb * pp * r_link$r[match(in_metaweb, r_link$in_metaweb)])
# per pair-date scores are dominated by the many zeros: also the mean log
# probability of the recorded pairs, the gain in log likelihood over one
# constant rate per pair-date, and the share of records among the top 1% of
# pair-dates
ext_scores <- function(p, y) {
  p0 <- mean(y)
  cbind(scores(p, y), mean_log_p_records = mean(log(clip(p[y == 1]))),
        loglik_gain_vs_constant = sum(ifelse(y == 1, log(clip(p)), log1p(-clip(p)))) -
          sum(ifelse(y == 1, log(p0), log1p(-p0))),
        records_in_top1pct = sum(y[rank(-p, ties.method = "first") <= ceiling(0.01 * length(p))]))
}
ext_summary <- bind_rows(
  ext_te |> group_by(in_metaweb) |> group_modify(~ ext_scores(.x$p, .x$rec)) |> ungroup() |> mutate(in_metaweb = as.character(in_metaweb)),
  cbind(in_metaweb = "all", ext_scores(ext_te$p, ext_te$rec))) |>
  left_join(mutate(r_link, in_metaweb = as.character(in_metaweb)) |> rename(train_pairs_both_netted = pairs, train_recorded = recorded),
            by = "in_metaweb")
write.csv(ext_summary, file.path(out_dir, "new_species_records.csv"), row.names = FALSE)
cat(sprintf("\nExtended pool: %d candidate pair-dates with an unseen species on the held-out dates, %d of the %d records with an unseen species among them\n",
            nrow(ext_te), sum(ext_te$rec), sum(rec_te$new_bee | rec_te$new_plant)))
print(as.data.frame(ext_summary), digits = 3)

# ---------------------------------------------------------------------------
# Figures

spec_lab <- setNames(specs$label, specs$spec)
f1d <- occ_scores |> mutate(label = factor(spec_lab[spec], levels = rev(specs$label)),
                            side = c(bee = "Bees", plant = "Plants")[side])
pl <- function(var, xlab) ggplot(f1d, aes(.data[[var]], label, colour = side)) +
  geom_point(size = 2.4) +
  scale_colour_manual(values = unname(pal_link[c("observed", "inferred")])) +
  labs(x = xlab, y = NULL)
p1 <- pl("log_score", "Held-out log score per species-date") + labs(title = "Is a known species netted on a held-out date?")
p2 <- pl("auc", "AUC") + theme(axis.text.y = element_blank()) + guides(colour = "none")
ggsave("figures/occupancy_scores.pdf", p1 + p2 + plot_layout(widths = c(1.4, 1)), width = 10, height = 4)

if (nrow(sc)) {
  main_layers <- c("Activity, lognormal", "Calibrated activity", "Calibrated activity + bloom")
  f2 <- unc |> filter(dependence == "own" | (dependence == "Plackett" & layer %in% main_layers)) |>
    mutate(what = factor(if_else(dependence == "own", "Model's own unconditional", paste("Occupancy x conditional:", layer)),
                         levels = c("Model's own unconditional", paste("Occupancy x conditional:", main_layers))),
           model = factor(model, levels = rev(c(model_labels, variant_labels))))
  cols <- c(ink_2, pal_link[["observed"]], pal_link[["inferred"]], pal_link[["reference"]])
  q1 <- ggplot(f2, aes(log_score, model, colour = what)) + geom_point(size = 2.4) +
    scale_colour_manual(values = cols) + guides(colour = guide_legend(ncol = 1)) +
    labs(x = "Log score per pair-date, all 4,980 held-out pair-dates", y = NULL,
         title = "Unconditional held-out scores", subtitle = "Provisional: short model fits")
  f2b <- bind_rows(transmute(f2, model, what, class = "New records", expected = expected_new, actual = new_records),
                   transmute(f2, model, what, class = "Repeat records", expected = expected_repeat, actual = repeat_records))
  q2 <- ggplot(f2b, aes(expected, model, colour = what)) + geom_point(size = 2.4) +
    geom_vline(aes(xintercept = actual), data = distinct(f2b, class, actual), linetype = 2, colour = ink) +
    facet_wrap(~ class, scales = "free_x") + scale_colour_manual(values = cols) + guides(colour = "none") +
    labs(x = "Expected records (dashed: recorded)", y = NULL) + theme(axis.text.y = element_blank())
  ggsave("figures/occupancy_unconditional.pdf", q1 + q2 + plot_layout(widths = c(1, 1.3)), width = 12, height = 5)
}

cat(sprintf("\nDone in %.1f min\n", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
