# Expected realised links and connectance given the sampling effort, under a
# counts model (model 4 by default, or model 6). Latent binary connectance
# (86% under model 4, 96% under model 6) is decided mostly by the prior: a
# link at the median unrecorded rate would be recorded with probability about
# 9% over three dates. What the records do determine is how many links a
# given effort would reveal, so that is what is reported here.
#
# For each stored posterior draw (links, strength nodes, detection
# parameters; latentweb::posterior_draws()) and each local pair of a
# site-year with T sampling dates:
#   d_t        P(n_t > 0 | link) on date t, from the model's own rate lambda_t:
#              1 - (phi / (phi + lambda_t))^phi with counts (the negative
#              binomial), 1 - exp(-lambda_t) without; the p_record() of the
#              detection module (checked against it on the first draw)
#   own effort P(recorded at least once over the T dates)
#                = pA (1 - prod_t (1 - d_t)) + (1 - pA) (1 - (1 - q)^T),
#              pA the draw's link probability, q = 1e-4 the false-record
#              rate per date (n ~ Poisson(-log(1 - q)) without a link).
#              Summed over the pairs: expected realised links; divided by
#              the pairs (plants x bees recorded): expected realised connectance.
#   predicted  a link A ~ Bernoulli(pA), then a record on each date with
#              probability d_t with a link and q without: the posterior
#              predictive number of realised links.
#   common effort  the same in m dates, m = 1..6 (m = 3 is the median T).
#              m <= T: m dates drawn without replacement from the T dates,
#              averaged over all choose(T, m) subsets (a model-based
#              rarefaction). m > T: the T dates plus m - T dates drawn with
#              replacement from them, so prod over the T dates of (1 - d_t)
#              times (mean_t (1 - d_t))^(m - T). The assumption: an extra date
#              is like a random one of the site-year's own dates (same
#              activities) and records on different dates are independent
#              given the link and the pair strength. At m = T both give the
#              own-effort value.
#   effort curves  connectance against effort, the measure for the paper:
#              the latent links are nearly all there and mostly weak, so a
#              connectance only means something at a stated effort.
#              (a) k = 1..10 times the site-year's own effort: its T dates
#              repeated k times, P(no record | link) = (prod_t (1 - d_t))^k.
#              At k = 1 it is the own-effort value, to set against the
#              recorded connectance. Not comparable between site-years.
#              (b) m = 1..30 dates: the common-effort rule above carried on
#              beyond m = 6. Comparable between site-years.
#              Both assume more dates like the site-year's own: no new part
#              of the season and no new species.
#   strong links   the complement that needs no effort: the share of pairs
#              with a link of at least r expected specimens per date,
#              E[A 1(mean_t lambda_t >= r)].
#   specimens  E[A lambda], averaged over the dates, summed over the pairs:
#              expected specimens per date. Already per unit of effort, so
#              its common-effort analogue is just m times this.
# Everything is fitted on all dates, so the comparison with the recorded
# links is a posterior predictive check on the same dates (in-sample): it
# tests whether the model reproduces how many pairs were recorded, not
# whether unrecorded links exist (a weak link adds almost nothing to the
# expected realised links, whatever its probability), and it is not a
# prediction of new dates (R/holdout_scores.R does that).
#
#   Rscript R/realised_links.R [model] [chains dir] [output dir]
#
# model: a fit with stored draws and rates (model_4, the default, or
# model_6); chains from data/<model>/chain_<k>.rds or `chains dir`.
# Output in figures/ (or `output dir`), suffix _<model> dropped for model_4:
#   realised_links[_<model>].pdf   expected against recorded links per
#                                  site-year, PIT histogram; connectance at own
#                                  and common effort, and the curves m = 1..6
#   realised_links[_<model>].csv   one row per site-year (columns below)
#   realised_links[_<model>]_status.csv  connectance by status, posterior mean
#                                  and 90% interval of the status means
#   realised_links[_<model>]_effort.csv  the effort curves and the strong-link
#                                  curve, by status and pooled over all pairs
#   realised_links[_<model>]_effort_site_years.csv  the same per site-year
# The pdf has a third page with the effort curves.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(latentweb)
})
source("R/results.R")
source("R/network_plots.R")
theme_set(theme_report())
pal_status <- c(assembling = "#257de0", mature = "#f47230", unrestored = "#00b894")
max_draws <- 1000   # thinned to at most this many draws across chains
m_max <- 6; m_ref <- 3
k_mult <- 1:10                      # multiples of the own effort
m_far <- 30                         # dates of the absolute-effort curve
thr <- 10^seq(-3, 0.5, by = 0.25)   # rate thresholds, specimens per date
set.seed(20261205)

args <- commandArgs(trailingOnly = TRUE)
name <- if (length(args) >= 1) args[1] else "model_4"
dir <- if (length(args) >= 2) args[2] else model_dir(name)
out_dir <- if (length(args) >= 3) args[3] else "figures"
out <- function(what = "", ext) {
  file.path(out_dir, paste0("realised_links", if (name != "model_4") paste0("_", name), what, ".", ext))
}

files <- sort(list.files(dir, "^chain_[0-9]+\\.rds$", full.names = TRUE))
if (!length(files)) stop("no chains in ", dir, ": fit ", name, " first")
fit <- do.call(c, lapply(files, readRDS))
if (fit$model$detection$type != "rate") stop(name, " has no rates")
counts <- isTRUE(fit$model$detection$counts)
X <- fit$data; q <- fit$control$q
dd <- X$dd; loc <- X$loc
np <- nrow(loc); K <- X$K
n_pairs <- tabulate(loc$k, K)

# date slot of every pair-date within its site-year (1..T), and T per pair
T_k <- as.integer(tapply(dd$date, loc$k[dd$dyad], function(x) length(unique(x))))
slot <- ave(seq_len(nrow(dd)), loc$k[dd$dyad], FUN = function(i) match(dd$date[i], sort(unique(dd$date[i]))))
T_p <- T_k[loc$k]
idx <- cbind(dd$dyad, slot)
# subsets of m of the T dates, as T x choose(T, m) incidence matrices
inc <- lapply(seq_len(m_max), function(T) lapply(seq_len(T), function(m) {
  cb <- utils::combn(T, m)
  M <- matrix(0, T, ncol(cb)); M[cbind(as.vector(cb), rep(seq_len(ncol(cb)), each = m))] <- 1; M
}))
by_T <- split(seq_len(np), T_p)

p_det <- function(lam, par) if (counts) -expm1(-par[["phi"]] * log1p(lam / par[["phi"]])) else -expm1(-lam)

draws <- do.call(rbind, lapply(seq_along(fit$chains), function(ci) {
  data.frame(chain = ci, j = seq_len(fit$chains[[ci]]$store$i))
}))
if (nrow(draws) > max_draws) draws <- draws[sort(sample(nrow(draws), max_draws)), ]

# p_det() is the detection module's p_record(): check on the first draw
local({
  det <- latentweb:::build_detection(fit$model$detection, X, fit$control)
  s <- fit$chains[[draws$chain[1]]]$store; j <- draws$j[1]
  new <- data.frame(network = loc$network[dd$dyad], date = dd$date, plant = loc$plant[dd$dyad],
                    za = dd$za, zb = dd$zb, stringsAsFactors = FALSE)
  x <- if (is.null(s$node)) 0 else det$nodes$x[s$node[loc$mw[dd$dyad], j]]
  d1 <- posterior_draws(fit, draws$chain[1], j)[[1]]
  stopifnot(isTRUE(all.equal(det$p_record(s$nat[j, ], x, new), p_det(d1$rate, d1$par))))
})

one_draw <- function(d) {
  pA <- d$p_link
  dt <- p_det(d$rate, d$par)
  L <- matrix(0, np, m_max); L[idx] <- log1p(-dt)             # log(1 - d_t), 0 on missing slots
  S <- matrix(0, np, m_max); S[idx] <- 1 - dt
  none_own <- exp(rowSums(L))                                 # P(no record over the T dates | link)
  mean_miss <- rowSums(S) / T_p                               # mean_t (1 - d_t)
  # P(no record in m dates | link), m = 1..m_max
  none <- matrix(NA_real_, np, m_max)
  for (T in names(by_T)) {
    i <- by_T[[T]]; Ti <- as.integer(T)
    for (m in seq_len(m_max)) {
      none[i, m] <- if (m <= Ti) rowMeans(exp(L[i, seq_len(Ti), drop = FALSE] %*% inc[[Ti]][[m]]))
                    else none_own[i] * mean_miss[i]^(m - Ti)
    }
  }
  fp <- outer(rep(1, np), 1 - (1 - q)^seq_len(m_max))
  e_m <- pA * (1 - none) + (1 - pA) * fp
  e_own <- pA * (1 - none_own) + (1 - pA) * (1 - (1 - q)^T_p)
  # posterior predictive at own effort
  A <- runif(np) < pA
  rec <- runif(nrow(dd)) < ifelse(A[dd$dyad], dt, q)
  pred <- tabulate(loc$k[unique(dd$dyad[rec])], K)
  rate_bar <- rowsum(d$rate, dd$dyad)[, 1] / loc$n_dates
  # effort curves: k times the own dates, and m dates up to m_far
  e_k <- pA * (1 - outer(none_own, k_mult, `^`)) + (1 - pA) * (1 - (1 - q)^outer(T_p, k_mult))
  far <- (m_max + 1):m_far
  none_far <- cbind(none, none_own * outer(mean_miss, far, `^`) / mean_miss^T_p)
  e_far <- pA * (1 - none_far) + (1 - pA) * outer(rep(1, np), 1 - (1 - q)^seq_len(m_far))
  strong <- pA * outer(rate_bar, thr, `>=`)
  list(own = rowsum(e_own, loc$k)[, 1], m = rowsum(e_m, loc$k), pred = pred,
       k = rowsum(e_k, loc$k), far = rowsum(e_far, loc$k), strong = rowsum(strong, loc$k),
       latent = rowsum(pA, loc$k)[, 1], specimens = rowsum(pA * rate_bar, loc$k)[, 1])
}
t0 <- Sys.time()
sims <- posterior_draws(fit, draws$chain, draws$j, FUN = one_draw)
own <- sapply(sims, `[[`, "own"); pred <- sapply(sims, `[[`, "pred")
mm <- simplify2array(lapply(sims, `[[`, "m"))               # K x m x draws
kk <- simplify2array(lapply(sims, `[[`, "k"))               # K x multiples x draws
ff <- simplify2array(lapply(sims, `[[`, "far"))             # K x dates x draws
ss <- simplify2array(lapply(sims, `[[`, "strong"))          # K x thresholds x draws
latent <- sapply(sims, `[[`, "latent"); spec_rate <- sapply(sims, `[[`, "specimens")
minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

q_row <- function(m, p) apply(m, 1, quantile, p)
recorded <- tabulate(loc$k[loc$n_detected > 0], K)
tab <- data.frame(site_year = X$networks, n_pairs = n_pairs, n_dates = T_k, recorded = recorded,
                  recorded_conn = recorded / n_pairs,
                  expected = rowMeans(own), exp_lo = q_row(own, 0.05), exp_hi = q_row(own, 0.95),
                  pred_lo = q_row(pred, 0.05), pred_hi = q_row(pred, 0.95),
                  pit = rowMeans(pred < recorded) + 0.5 * rowMeans(pred == recorded),
                  conn_own = rowMeans(own) / n_pairs,
                  conn_own_lo = q_row(own, 0.05) / n_pairs, conn_own_hi = q_row(own, 0.95) / n_pairs)
for (m in seq_len(m_max)) tab[[paste0("links_m", m)]] <- rowMeans(mm[, m, ])
tab$links_m3_lo <- q_row(mm[, m_ref, ], 0.05); tab$links_m3_hi <- q_row(mm[, m_ref, ], 0.95)
tab$conn_m3 <- tab$links_m3 / n_pairs
tab$conn_m3_lo <- tab$links_m3_lo / n_pairs; tab$conn_m3_hi <- tab$links_m3_hi / n_pairs
tab$latent_links <- rowMeans(latent); tab$latent_conn <- tab$latent_links / n_pairs
tab$specimens_per_date <- rowMeans(spec_rate)
tab$specimens_per_date_lo <- q_row(spec_rate, 0.05); tab$specimens_per_date_hi <- q_row(spec_rate, 0.95)
tab <- tab |>
  left_join(site_years() |> select(site_year, site, year, status, ypr), by = "site_year") |>
  mutate(status = factor(status, levels = names(pal_status)),
         inside = recorded >= pred_lo & recorded <= pred_hi)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(tab, out("", "csv"), row.names = FALSE)

# connectance by status: per draw the mean over the status' site-years
st <- as.character(tab$status)
status_mean <- function(v) sapply(split(v, st), mean)
summ <- function(M, what) {
  s <- apply(M / n_pairs, 2, status_mean)
  data.frame(status = rownames(s), what = what, mean = rowMeans(s),
             lo = apply(s, 1, quantile, 0.05), hi = apply(s, 1, quantile, 0.95))
}
rec_st <- status_mean(tab$recorded_conn)
by_status <- rbind(
  data.frame(status = names(rec_st), what = "recorded", mean = rec_st, lo = NA, hi = NA),
  summ(own, "expected, own effort"), summ(pred, "predicted, own effort"),
  do.call(rbind, lapply(seq_len(m_max), function(m) summ(mm[, m, ], sprintf("expected, m = %d", m)))),
  summ(latent, "latent")
)
rownames(by_status) <- NULL
write.csv(by_status, out("_status", "csv"), row.names = FALSE)

# effort curves: per status the mean of the site-years' connectances, and
# pooled over all pairs; posterior mean and 90% interval
curve_tab <- function(A, x, curve) do.call(rbind, lapply(seq_along(x), function(i) {
  M <- A[, i, ]
  s <- rbind(apply(M / n_pairs, 2, status_mean), `all (pooled)` = colSums(M) / sum(n_pairs))
  data.frame(curve = curve, effort = x[i], status = rownames(s), mean = rowMeans(s),
             lo = apply(s, 1, quantile, 0.05), hi = apply(s, 1, quantile, 0.95))
}))
effort <- rbind(curve_tab(kk, k_mult, "times own effort"), curve_tab(ff, seq_len(m_far), "dates"),
                curve_tab(ss, thr, "links of at least this rate"))
rownames(effort) <- NULL
write.csv(effort, out("_effort", "csv"), row.names = FALSE)
sy_tab <- function(A, x, curve) data.frame(curve = curve, effort = rep(x, each = K), site_year = tab$site_year,
                                           status = tab$status, conn = as.vector(apply(A, c(1, 2), mean)) / n_pairs)
effort_sy <- rbind(sy_tab(kk, k_mult, "times own effort"), sy_tab(ff, seq_len(m_far), "dates"),
                   sy_tab(ss, thr, "links of at least this rate"))
write.csv(effort_sy, out("_effort_site_years", "csv"), row.names = FALSE)

# ---- figures ----------------------------------------------------------------
cover <- mean(tab$inside)
note <- sprintf("%s, fitted on all dates; %d + %d iterations per chain, %d posterior draws",
                sub("^model_", "Model ", name), fit$control$warmup, fit$control$iter, nrow(draws))
key <- "Point: posterior mean of the expected realised links. Thick bar: its 90% interval. Thin bar: 90% posterior predictive interval."

p_scatter <- ggplot(tab, aes(recorded, expected, colour = status)) +
  geom_abline(slope = 1, intercept = 0, colour = ink_2, linetype = 2, linewidth = 0.4) +
  geom_linerange(aes(ymin = pred_lo, ymax = pred_hi), linewidth = 0.3, alpha = 0.5) +
  geom_linerange(aes(ymin = exp_lo, ymax = exp_hi), linewidth = 1) +
  geom_point(size = 1.8, stroke = 0) +
  scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = pal_status) +
  labs(x = "Links recorded", y = "Realised links expected over the same dates",
       title = "Expected and recorded links per site-year",
       subtitle = sprintf(paste0("%s.\nRecorded links inside the 90%% predictive interval in %d of %d site-years ",
                                 "(%.0f%%).\n%d recorded in all, %.0f expected."),
                          note, sum(tab$inside), nrow(tab), 100 * cover, sum(tab$recorded), sum(tab$expected)),
       caption = key) +
  theme(plot.caption = element_text(colour = ink_2, hjust = 0))

p_pit <- ggplot(tab, aes(pit)) +
  geom_histogram(breaks = seq(0, 1, 0.1), fill = ramp_blue[4], colour = "white", linewidth = 0.3) +
  geom_hline(yintercept = nrow(tab) / 10, colour = ink_2, linetype = 2, linewidth = 0.4) +
  labs(x = "Share of predicted links below the recorded number", y = "Site-years",
       title = "Where the recorded links fall",
       subtitle = "Flat (dashed) if the predictive\nintervals are right")

# connectance per site-year: recorded, expected at own effort and at m = 3, latent
conn_long <- bind_rows(
  tab |> transmute(site_year, status, ypr, year, what = "recorded", conn = recorded_conn, lo = NA, hi = NA),
  tab |> transmute(site_year, status, ypr, year, what = "expected, own effort", conn = conn_own,
                   lo = conn_own_lo, hi = conn_own_hi),
  tab |> transmute(site_year, status, ypr, year, what = sprintf("expected, m = %d dates", m_ref),
                   conn = conn_m3, lo = conn_m3_lo, hi = conn_m3_hi),
  tab |> transmute(site_year, status, ypr, year, what = "latent", conn = latent_conn, lo = NA, hi = NA)) |>
  mutate(what = factor(what, levels = unique(what)))
p_conn <- ggplot(conn_long, aes(status, conn, colour = status)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, colour = ink_2, fill = NA, linewidth = 0.3) +
  geom_jitter(width = 0.15, height = 0, size = 1.1, alpha = 0.8, stroke = 0) +
  facet_wrap(~ what, nrow = 1) +
  scale_colour_manual(values = pal_status, guide = "none") +
  scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1)) +
  labs(x = NULL, y = "Connectance",
       title = "Connectance per site-year: recorded, realised at own and common effort, latent",
       subtitle = sprintf("Posterior means. Common effort: %d dates drawn from the site-year's own (with replacement beyond its own dates).", m_ref))

asm <- tab |> filter(status == "assembling", !is.na(ypr))
p_ypr <- ggplot(asm, aes(ypr)) +
  geom_linerange(aes(ymin = conn_m3_lo, ymax = conn_m3_hi), colour = pal_status[["assembling"]], linewidth = 0.8) +
  geom_point(aes(y = conn_m3), colour = pal_status[["assembling"]], size = 1.6) +
  geom_point(aes(y = recorded_conn, shape = "recorded"), colour = ink, size = 1.6) +
  scale_shape_manual(values = c(recorded = 4), name = NULL) +
  scale_y_continuous(labels = scales::label_percent()) +
  labs(x = "Years since planting", y = sprintf("Realised connectance, m = %d", m_ref),
       title = "Assembling hedgerows",
       subtitle = sprintf("Point and bar: expected at m = %d\n(90%% interval). ×: recorded.", m_ref))

curves <- do.call(rbind, lapply(seq_len(m_max), function(m) {
  s <- apply(mm[, m, ] / n_pairs, 2, status_mean)
  data.frame(m = m, status = rownames(s), mean = rowMeans(s),
             lo = apply(s, 1, quantile, 0.05), hi = apply(s, 1, quantile, 0.95))
}))
sy_curves <- do.call(rbind, lapply(seq_len(m_max), function(m) {
  data.frame(m = m, site_year = tab$site_year, status = tab$status, conn = tab[[paste0("links_m", m)]] / n_pairs)
}))
p_curve <- ggplot(curves, aes(m, mean, colour = status, fill = status)) +
  geom_line(data = sy_curves, aes(m, conn, group = site_year), linewidth = 0.2, alpha = 0.25) +
  geom_ribbon(aes(ymin = lo, ymax = hi), colour = NA, alpha = 0.25) +
  geom_line(linewidth = 1) +
  geom_vline(xintercept = m_ref, colour = ink_2, linetype = 2, linewidth = 0.3) +
  scale_colour_manual(values = pal_status) + scale_fill_manual(values = pal_status) +
  scale_x_continuous(breaks = seq_len(m_max)) +
  scale_y_continuous(labels = scales::label_percent()) +
  labs(x = "Sampling dates (m)", y = "Expected realised connectance",
       title = "Rarefaction and extrapolation of connectance",
       subtitle = "Thin: each site-year (posterior mean).\nThick and band: status mean, 90% interval.")

# effort curves
pal_all <- c(pal_status, `all (pooled)` = ink)
effort_plot <- function(cv, xlab, title, subtitle) {
  ggplot(filter(effort, curve == cv, status != "all (pooled)"), aes(effort, mean, colour = status, fill = status)) +
    geom_line(data = filter(effort_sy, curve == cv), aes(effort, conn, group = site_year), linewidth = 0.2, alpha = 0.2) +
    geom_ribbon(aes(ymin = lo, ymax = hi), colour = NA, alpha = 0.25) +
    geom_line(linewidth = 1) +
    scale_colour_manual(values = pal_status) + scale_fill_manual(values = pal_status) +
    scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1)) +
    labs(x = xlab, y = "Expected realised connectance", title = title, subtitle = subtitle)
}
rec_pt <- data.frame(status = factor(names(rec_st), levels = names(pal_status)), effort = 1, conn = rec_st)
p_mult <- effort_plot("times own effort", "Sampling effort, times the site-year's own",
                      "Against the effort actually spent",
                      "×: recorded connectance (status mean),\nto set against the curve at 1×\n") +
  geom_point(data = rec_pt, aes(effort, conn, colour = status), inherit.aes = FALSE, shape = 4, size = 3, stroke = 1.1, show.legend = FALSE) +
  scale_x_continuous(breaks = k_mult, labels = paste0(k_mult, "×"))
spd <- median(tab$specimens_per_date)
p_far <- effort_plot("dates", "Sampling dates", "Against a common effort",
                     sprintf("Points: recorded connectance of each\nsite-year at its own dates. Top axis: expected\nspecimens (median site-year, %.0f per date)", spd)) +
  geom_point(data = tab, aes(n_dates, recorded_conn, colour = status), inherit.aes = FALSE, size = 1, alpha = 0.6, stroke = 0, show.legend = FALSE,
             position = position_jitter(width = 0.15, height = 0)) +
  scale_x_continuous(breaks = c(1, 3, 6, 10, 15, 20, 25, 30),
                     sec.axis = sec_axis(~ . * spd, breaks = c(1, 5, 10, 15, 20, 25, 30) * round(spd), name = NULL))
p_strong <- ggplot(filter(effort, curve == "links of at least this rate", status != "all (pooled)"),
                   aes(effort, mean, colour = status, fill = status)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), colour = NA, alpha = 0.25) + geom_line(linewidth = 1) +
  scale_colour_manual(values = pal_status) + scale_fill_manual(values = pal_status) +
  scale_x_log10(labels = scales::label_number(drop0trailing = TRUE)) +
  scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1)) +
  labs(x = "Rate r, expected specimens per date", y = "Pairs with a link of at least r",
       title = "Without an effort: links by strength",
       subtitle = "Share of pairs linked at a rate\nof r or more\n")

cairo_pdf(out("", "pdf"), width = 11, height = 7, onefile = TRUE)
print(p_scatter + p_pit + plot_layout(widths = c(1.6, 1)))
print(p_conn / (p_curve + p_ypr) + plot_layout(heights = c(1, 1.2)))
print(p_mult + p_far + p_strong + plot_layout(guides = "collect") +
        plot_annotation(title = sprintf("Connectance against sampling effort: %s", sub("^model_", "model ", name)),
                        subtitle = "Thick line and band: status mean and 90% interval. Thin lines: site-years. More effort means more dates like the site-year's own.",
                        theme = theme(plot.title = element_text(face = "bold"), plot.subtitle = element_text(colour = ink_2))) &
        theme(legend.position = "bottom"))
dev.off()

message(sprintf(paste0("%s: %d site-years, %d draws (%.1f min); recorded links %d, expected %.0f (90%% %.0f to %.0f), ",
                       "predicted 90%% %.0f to %.0f; %.0f%% inside the 90%% predictive interval (%d above, %d below); ",
                       "latent links %.0f; written to %s/"),
                name, nrow(tab), nrow(draws), minutes, sum(recorded), mean(colSums(own)),
                quantile(colSums(own), 0.05), quantile(colSums(own), 0.95),
                quantile(colSums(pred), 0.05), quantile(colSums(pred), 0.95),
                100 * cover, sum(tab$recorded > tab$pred_hi), sum(tab$recorded < tab$pred_lo),
                mean(colSums(latent)), out_dir))
message("Total links at common effort m = 1..6 (posterior mean): ",
        paste(sprintf("%.0f", rowMeans(apply(mm, c(2, 3), sum))), collapse = ", "))
print(by_status |> mutate(across(c(mean, lo, hi), ~ round(100 * .x, 1))), row.names = FALSE)
