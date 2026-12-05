# Expected against recorded specimens per site-year under a counts model
# (model 4 by default), with posterior errors. For each stored posterior draw
# (links, strength nodes, detection parameters), and each local pair and
# sampling date:
#   expected   E[n] = pA lambda + (1 - pA) q, summed over the pairs and dates
#              of a site-year: the posterior of the expected total
#   predicted  a link A ~ Bernoulli(pA), then n ~ NegBin(lambda, phi) with a
#              link and Poisson(q) without: the posterior predictive total
# lambda is the model's own rate given a link on that date
# (latentweb::posterior_draws()): in model 4
# exp(b0 + b1 za + b2 zb + tau x), x the pair's Gauss-Hermite node, and in
# model 6 the bee's rate times the plant's share of the date.
# Both are fitted on all dates, so they check the fit; they are not
# out-of-sample predictions.
#
#   Rscript R/expected_specimens.R [model] [chains dir] [output dir]
#
# model: the name of a fit with specimen counts (model_4, the default, or
# model_6); its chains are read from data/<model>/chain_<k>.rds, or from
# `chains dir`. Output, in figures/ (or `output dir`):
# expected_specimens[_<model>].pdf (expected against recorded, and where the
# recorded totals fall), expected_specimens[_<model>]_rows.pdf (one row per
# site-year), expected_specimens[_<model>].csv (one row per site-year) and
# expected_specimens[_<model>]_bees.csv (expected / recorded per bee and
# site-year, by the number of specimens recorded). The suffix is dropped for
# model_4.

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
max_draws <- 2000   # thinned to at most this many draws across chains
set.seed(20261204)

args <- commandArgs(trailingOnly = TRUE)
name <- if (length(args) >= 1) args[1] else "model_4"
dir <- if (length(args) >= 2) args[2] else model_dir(name)
out_dir <- if (length(args) >= 3) args[3] else "figures"
out <- function(what = "", ext) {
  file.path(out_dir, paste0("expected_specimens", if (name != "model_4") paste0("_", name), what, ".", ext))
}

files <- sort(list.files(dir, "^chain_[0-9]+\\.rds$", full.names = TRUE))
if (!length(files)) stop("no chains in ", dir, ": fit ", name, " first")
fit <- do.call(c, lapply(files, readRDS))
if (!isTRUE(fit$model$detection$counts)) stop(name, " is not fitted to specimen counts")
X <- fit$data; q <- fit$control$q
dd <- X$dd; loc <- X$loc
k_dd <- loc$k[dd$dyad]                  # site-year of each pair-date
kb_dd <- (loc$k[dd$dyad] - 1L) * X$B + loc$bj[dd$dyad]   # bee and site-year of each pair-date

draws <- do.call(rbind, lapply(seq_along(fit$chains), function(ci) {
  data.frame(chain = ci, j = seq_len(fit$chains[[ci]]$store$i))
}))
if (nrow(draws) > max_draws) draws <- draws[sort(sample(nrow(draws), max_draws)), ]

one_draw <- function(d) {
  lam <- d$rate; pA <- d$p_link
  pa <- pA[dd$dyad]
  A <- (runif(nrow(loc)) < pA)[dd$dyad]
  n <- ifelse(A, rnbinom(nrow(dd), mu = lam, size = d$par[["phi"]]), rpois(nrow(dd), q))
  e <- pa * lam + (1 - pa) * q
  list(site_year = cbind(expected = rowsum(e, k_dd)[, 1], predicted = rowsum(n, k_dd)[, 1]),
       bee = rowsum(e, kb_dd)[, 1])
}
sims <- posterior_draws(fit, draws$chain, draws$j, FUN = one_draw)
expected <- sapply(sims, function(s) s$site_year[, "expected"])
predicted <- sapply(sims, function(s) s$site_year[, "predicted"])

q_row <- function(m, p) apply(m, 1, quantile, p)
recorded <- rowsum(dd$n, k_dd)[, 1]
tab <- data.frame(site_year = X$networks, recorded = recorded,
                  expected = rowMeans(expected),
                  exp_lo = q_row(expected, 0.05), exp_hi = q_row(expected, 0.95),
                  pred_lo = q_row(predicted, 0.05), pred_hi = q_row(predicted, 0.95),
                  # where the recorded total falls in the predictive distribution
                  pit = rowMeans(predicted < recorded) + 0.5 * rowMeans(predicted == recorded)) |>
  left_join(site_years() |> select(site_year, site, year, status, n_dates), by = "site_year") |>
  mutate(status = factor(status, levels = names(pal_status)),
         inside = recorded >= pred_lo & recorded <= pred_hi,
         n_pairs = as.integer(tabulate(loc$k, X$K)))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write.csv(tab, out("", "csv"), row.names = FALSE)

# per bee and site-year: expected / recorded, by the number of specimens recorded
kb <- sort(unique(kb_dd))
bees <- data.frame(site_year = X$networks[(kb - 1L) %/% X$B + 1L], bee = X$bees[(kb - 1L) %% X$B + 1L],
                   recorded = rowsum(dd$n, kb_dd)[, 1],
                   expected = rowMeans(sapply(sims, `[[`, "bee"))) |>
  mutate(class = cut(recorded, c(0, 1, 4, 9, 29, Inf), labels = c("1", "2-4", "5-9", "10-29", "30+")))
bee_classes <- bees |> group_by(class) |>
  summarise(bee_site_years = n(), mean_ratio = mean(expected / recorded), recorded = sum(recorded),
            expected = sum(expected), ratio = expected / recorded, .groups = "drop")
write.csv(bees, out("_bees", "csv"), row.names = FALSE)

cover <- mean(tab$inside)
note <- sprintf("%s, fitted on all dates; %d + %d iterations per chain, %d posterior draws",
                sub("^model_", "Model ", name), fit$control$warmup, fit$control$iter, nrow(draws))
key <- "Point: posterior mean of the expected total. Thick bar: its 90% interval. Thin bar: 90% posterior predictive interval."

p_scatter <- ggplot(tab, aes(recorded, expected, colour = status)) +
  geom_abline(slope = 1, intercept = 0, colour = ink_2, linetype = 2, linewidth = 0.4) +
  geom_linerange(aes(ymin = pred_lo, ymax = pred_hi), linewidth = 0.3, alpha = 0.5) +
  geom_linerange(aes(ymin = exp_lo, ymax = exp_hi), linewidth = 1) +
  geom_point(size = 1.8, stroke = 0) +
  scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = pal_status) +
  labs(x = "Specimens recorded", y = "Specimens expected",
       title = "Expected and recorded specimens per site-year",
       subtitle = sprintf("%s.\nRecorded total inside the 90%% predictive interval in %d of %d site-years (%.0f%%).",
                          note, sum(tab$inside), nrow(tab), 100 * cover),
       caption = key) +
  theme(plot.caption = element_text(colour = ink_2, hjust = 0))

p_pit <- ggplot(tab, aes(pit)) +
  geom_histogram(breaks = seq(0, 1, 0.1), fill = ramp_blue[4], colour = "white", linewidth = 0.3) +
  geom_hline(yintercept = nrow(tab) / 10, colour = ink_2, linetype = 2, linewidth = 0.4) +
  labs(x = "Share of predicted totals below the recorded one", y = "Site-years",
       title = "Where the recorded totals fall",
       subtitle = "Flat (dashed) if the predictive\nintervals are right")

ord <- tab |> arrange(status, expected)
p_rows <- ord |>
  mutate(site_year = factor(site_year, levels = ord$site_year)) |>
  ggplot(aes(y = site_year)) +
  geom_linerange(aes(xmin = pred_lo, xmax = pred_hi), colour = ink_2, linewidth = 0.3) +
  geom_linerange(aes(xmin = exp_lo, xmax = exp_hi, colour = status), linewidth = 1.2) +
  geom_point(aes(x = expected, colour = status), size = 1.4) +
  geom_point(aes(x = recorded, shape = "recorded"), colour = ink, size = 1.6) +
  scale_shape_manual(values = c(recorded = 4), name = NULL) +
  scale_colour_manual(values = pal_status, guide = "none") +
  scale_x_log10() +
  facet_grid(status ~ ., scales = "free_y", space = "free_y") +
  labs(x = "Specimens (log scale)", y = NULL,
       title = "Expected and recorded specimens, every site-year",
       subtitle = paste0(note, ".\nColoured: expected (point and 90% interval). Grey: 90% predictive interval. ×: recorded.")) +
  theme(axis.text.y = element_text(size = 5.5), panel.grid.major.y = element_blank(),
        strip.text.y = element_text(angle = 0))

cairo_pdf(out("", "pdf"), width = 11, height = 7, onefile = TRUE)
print(p_scatter + p_pit + plot_layout(widths = c(1.6, 1)))
dev.off()
cairo_pdf(out("_rows", "pdf"), width = 8.5, height = 17)
print(p_rows)
dev.off()
ratio <- log(tab$expected / tab$recorded)
message(sprintf(paste0("%s: %d site-years, %d draws; %.0f%% inside the 90%% predictive interval ",
                       "(%d above it, %d below); expected / recorded %.2f to %.2f (median %.2f); ",
                       "r(log expected / recorded, log pairs) = %.2f, with log recorded %.2f; written to %s/"),
                name, nrow(tab), nrow(draws), 100 * cover, sum(tab$recorded > tab$pred_hi),
                sum(tab$recorded < tab$pred_lo), min(exp(ratio)), max(exp(ratio)), exp(median(ratio)),
                cor(ratio, log(tab$n_pairs)), cor(ratio, log(tab$recorded)), out_dir))
message("Per bee and site-year, by specimens recorded (ratio = expected / recorded, summed):")
print(as.data.frame(bee_classes), digits = 3, row.names = FALSE)
