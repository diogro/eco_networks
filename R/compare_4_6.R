# Model 4 against model 6 (allocated rates), side by side: parameters, pair
# rates and link probabilities, the specimen and realised-link checks,
# connectance and held-out scores.
#
#   Rscript R/compare_4_6.R
#
# Needs the fits of both models and the outputs of R/expected_specimens.R,
# R/realised_links.R (for model_4 and model_6) and R/holdout_scores.R.
# Output: figures/model_4_vs_6.pdf and figures/model_4_vs_6.csv.

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(patchwork) })
source("R/results.R"); source("R/network_plots.R"); theme_set(theme_report())
pal <- c(`Model 4` = "#7a3e00", `Model 6` = "#6a4ce2")
f4 <- read_model("model_4"); f6 <- read_model("model_6")
key <- c("site_year", "plant", "pollinator")
pr <- inner_join(select(f4$pairs, all_of(key), n_detected, prob4 = prob, rate4 = rate),
                 select(f6$pairs, all_of(key), prob6 = prob, rate6 = rate), by = key) |>
  mutate(recorded = if_else(n_detected > 0, "Recorded", "Not recorded"))
both <- function(a, b) bind_rows(mutate(a, model = "Model 4"), mutate(b, model = "Model 6"))
es <- both(read.csv("figures/expected_specimens.csv"), read.csv("figures/expected_specimens_model_6.csv"))
rl <- both(read.csv("figures/realised_links.csv"), read.csv("figures/realised_links_model_6.csv"))
par <- both(filter(f4$params, kept), filter(f6$params, kept))

# ---- parameters ----
p_par <- par |> select(model, b1, b2, tau, phi, r1, mu, sigma) |>
  pivot_longer(-model) |> mutate(name = factor(name, levels = c("b1", "b2", "tau", "phi", "r1", "mu", "sigma"))) |>
  ggplot(aes(value, fill = model, colour = model)) +
  geom_density(alpha = 0.35, linewidth = 0.4) + facet_wrap(~name, scales = "free", nrow = 1) +
  scale_fill_manual(values = pal) + scale_colour_manual(values = pal) +
  labs(x = NULL, y = NULL, title = "Posterior of the parameters",
       subtitle = "b1, b2: bee and plant activity. tau: pair strengths. phi: count dispersion. r1, mu, sigma: co-occurrence layer") +
  theme(axis.text.y = element_blank(), axis.text.x = element_text(size = 7))

# ---- pairs ----
p_rate <- ggplot(pr, aes(pmax(rate4, 1e-4), pmax(rate6, 1e-4), colour = recorded)) +
  geom_abline(colour = ink_2, linetype = 2, linewidth = 0.4) +
  geom_point(size = 0.5, alpha = 0.25, stroke = 0) + scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = c(Recorded = pal_link[["observed"]], `Not recorded` = pal_link[["inferred"]])) +
  guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  labs(x = "Model 4", y = "Model 6", title = "Pair rates (specimens per date)",
       subtitle = sprintf("r of log rates = %.2f", cor(log(pr$rate4), log(pr$rate6))))
p_prob <- pr |> filter(n_detected == 0) |> ggplot(aes(prob4, prob6)) +
  geom_bin2d(bins = 40) + geom_abline(colour = ink_2, linetype = 2, linewidth = 0.4) +
  scale_fill_gradientn(colours = ramp_blue[-1], trans = "log10", name = "Pairs") +
  labs(x = "Model 4", y = "Model 6", title = "Link probability, unrecorded pairs",
       subtitle = sprintf("mean %.2f in model 4, %.2f in model 6", mean(pr$prob4[pr$n_detected == 0]),
                          mean(pr$prob6[pr$n_detected == 0]))) +
  theme(legend.position = "right", legend.title = element_text(size = 8))

# ---- checks ----
ratio_plot <- function(d, y, title, ylab) ggplot(d, aes(n_pairs, {{ y }}, colour = model)) +
  geom_hline(yintercept = 1, colour = ink_2, linetype = 2, linewidth = 0.4) +
  geom_point(size = 1.1, alpha = 0.6, stroke = 0) + geom_smooth(method = "lm", se = FALSE, linewidth = 0.7, formula = y ~ x) +
  scale_x_log10() + scale_y_log10() + scale_colour_manual(values = pal) +
  labs(x = "Pairs in the site-year", y = ylab, title = title)
p_spec <- ratio_plot(es, expected / recorded, "Specimens per site-year", "Expected / recorded")
p_link <- ratio_plot(rl, expected / recorded, "Realised links, own effort", "Expected / recorded")
conn <- inner_join(select(filter(rl, model == "Model 4"), site_year, status, m3_4 = conn_m3, lat_4 = latent_conn),
                   select(filter(rl, model == "Model 6"), site_year, m3_6 = conn_m3, lat_6 = latent_conn), by = "site_year")
conn_plot <- function(x, y, title) ggplot(conn, aes({{ x }}, {{ y }})) +
  geom_abline(colour = ink_2, linetype = 2, linewidth = 0.4) + geom_point(size = 1.2, alpha = 0.6, stroke = 0, colour = ink) +
  scale_x_continuous(labels = scales::percent) + scale_y_continuous(labels = scales::percent) +
  labs(x = "Model 4", y = "Model 6", title = title)
p_lat <- conn_plot(lat_4, lat_6, "Latent connectance") +
  labs(subtitle = sprintf("r = %.2f", cor(conn$lat_4, conn$lat_6)))
p_m3 <- conn_plot(m3_4, m3_6, "Realised connectance, 3 dates") +
  labs(subtitle = sprintf("r = %.2f", cor(conn$m3_4, conn$m3_6)))

cairo_pdf("figures/model_4_vs_6.pdf", width = 13, height = 11)
print(p_par / (p_rate + p_prob) / (p_spec + p_link + p_lat + p_m3 + plot_layout(nrow = 1, guides = "collect")) +
        plot_layout(heights = c(0.7, 1.2, 1)) +
        plot_annotation(title = "Model 4 and model 6 (allocated rates), full-length fits",
                        theme = theme(plot.title = element_text(face = "bold", size = 14))))
invisible(dev.off())

# ---- table ----
ho <- read.csv("data/holdout/summary_conditional.csv"); hu <- read.csv("data/holdout/summary.csv")
lab <- c(`Model 4` = "Metaweb + counts", `Model 6` = "Metaweb + counts, allocated")
g <- function(t, m, cls, what) t[[what]][t$model == lab[[m]] & t$pair_class == cls]
rhat <- function(x, chain) { n <- length(x) / length(unique(chain)); W <- mean(tapply(x, chain, var))
  sqrt(((n - 1) / n * W + var(tapply(x, chain, mean))) / W) }
row <- function(m, f) {
  p <- filter(par, model == m); e <- filter(es, model == m); r <- filter(rl, model == m); n <- f$networks
  md <- function(v) sprintf("%.2f", median(p[[v]]))
  c(b0 = md("b0"), b1 = md("b1"), b2 = md("b2"), tau = md("tau"), phi = md("phi"),
    `r1 (R-hat)` = sprintf("%.2f (%.2f)", median(p$r1), rhat(p$r1, p$chain)),
    `sigma (R-hat)` = sprintf("%.2f (%.2f)", median(p$sigma), rhat(p$sigma, p$chain)),
    `Held-out log score given species` = sprintf("%.3f", g(ho, m, "All pairs", "log_score")),
    `Held-out AUC given species` = sprintf("%.3f", g(ho, m, "All pairs", "auc")),
    `New records predicted (78)` = sprintf("%.0f", g(ho, m, "Not recorded before", "predicted")),
    `Repeat records predicted (214)` = sprintf("%.0f", g(ho, m, "Recorded before", "predicted")),
    `Unconditional log score` = sprintf("%.4f", g(hu, m, "All pairs", "log_score")),
    `Specimens expected (9,971 recorded)` = sprintf("%.0f", sum(e$expected)),
    `Site-year totals in 90% predictive interval` = sprintf("%.0f%%", 100 * mean(e$inside)),
    `Expected / recorded specimens, range` = sprintf("%.2f-%.2f", min(e$expected / e$recorded), max(e$expected / e$recorded)),
    `r(log exp/rec specimens, log pairs)` = sprintf("%.2f", cor(log(e$expected / e$recorded), log(e$n_pairs))),
    `Realised links expected (2,742 recorded)` = sprintf("%.0f", sum(r$expected)),
    `Site-year links in 90% predictive interval` = sprintf("%.0f%%", 100 * mean(r$inside)),
    `Realised connectance, 3 dates (pooled)` = sprintf("%.1f%%", 100 * sum(r$links_m3) / sum(r$n_pairs)),
    `Latent connectance (pooled)` = sprintf("%.1f%%", 100 * sum(n$links_expected) / sum(n$n_pairs)),
    `Pairs differing > 0.2 in link probability between chains` = sprintf("%.0f%%", 100 * mean(f$pairs$prob_chain_range > 0.2)),
    `Median chain range of pair rates` = sprintf("%.4f", median(f$pairs$rate_chain_range)),
    `Minutes per chain` = sprintf("%.0f", mean(f$minutes)))
}
tab <- data.frame(Quantity = names(row("Model 4", f4)), `Model 4` = row("Model 4", f4), `Model 6` = row("Model 6", f6),
                  check.names = FALSE, row.names = NULL)
write.csv(tab, "figures/model_4_vs_6.csv", row.names = FALSE)
print(tab, right = FALSE, row.names = FALSE)
