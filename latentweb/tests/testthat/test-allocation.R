d <- sim()
v <- visits(d, "net", "date", "plant", "bee", site = "site", count = "n")
h <- hold_out_dates(v)
act <- suppressWarnings(suppressMessages(fit_activity(h$train, dates = v$dates)))
ctl <- list(refresh = 0, init_sweeps = 50L, store_every = 5L, q = 1e-4, prior_sd = 2)

test_that("a pollinator's rate is shared among the plants of each date", {
  X <- latent_data(h$train, act)
  rate_of <- function(alloc, nat, x = 0) {
    det <- build_detection(detect_rate(TRUE, TRUE, allocation = alloc), X, ctl)
    new <- data.frame(network = X$loc$network[X$dd$dyad], date = X$dd$date, plant = X$loc$plant[X$dd$dyad],
                      pollinator = X$loc$pollinator[X$dd$dyad], za = X$dd$za, zb = X$dd$zb)
    list(rate = det$rate(nat, x, new), new = new)
  }
  nat <- c(b0 = 0.3, b1 = 0.7, b2 = 1.3, tau = 0.8, phi = 0.5)
  s <- rate_of("share", nat)
  # over all the plants of a network on a date, a pollinator's rates sum to exp(b0 + b1 za)
  tot <- tapply(s$rate, paste(s$new$network, s$new$date, s$new$pollinator), sum)
  za <- tapply(s$new$za, paste(s$new$network, s$new$date, s$new$pollinator), unique)
  expect_equal(unname(tot), unname(exp(0.3 + 0.7 * za)))
  # dilution: g = 0 is the rate without allocation, g = 1 the share with b0 shifted
  none <- rate_of("none", nat)$rate
  expect_equal(rate_of("dilution", c(nat, g = 0))$rate, none)
  r1 <- rate_of("dilution", c(nat, g = 1))$rate / s$rate
  expect_equal(r1, rep(r1[1], length(r1)))
  # without allocation the rate is the model's formula, and the pair strength multiplies it
  expect_equal(none, exp(0.3 + 0.7 * X$dd$za + 1.3 * X$dd$zb))
  expect_equal(rate_of("share", nat, x = 0.5)$rate, s$rate * exp(0.8 * 0.5))
  expect_error(detect_rate(allocation = "plants"))
  expect_null(detect_rate(TRUE, TRUE)$allocation)    # unchanged without an allocation
})

test_that("allocation models fit, summarise and predict", {
  skip_on_cran()
  for (alloc in c("share", "dilution")) {
    m <- latent_model(detect_rate(pair_strength = TRUE, counts = TRUE, allocation = alloc), "overlap")
    fit <- fit_latent(h$train, m, activity = act, chains = 2, warmup = 40, iter = 20, cores = 1, control = ctl)
    nm <- c("b0", "b1", "b2", if (alloc == "dilution") "g", "tau", "phi")
    expect_equal(colnames(fit$chains[[1]]$trace)[seq_along(nm)], nm)
    ll <- local_links(fit)
    expect_true(all(ll$prob >= 0 & ll$prob <= 1) && all(ll$rate >= 0))
    expect_true(all(ll$prob[ll$n_detected > 0] > 0.9))
    s <- score_heldout(fit, h$test, act)
    expect_true(all(s$pairs$p_rec > 0 & s$pairs$p_rec < 1))
    expect_true(is.finite(s$summary$log_score_given_species))
    # stored draws carry the model's own rate on every fitted pair-date
    dr <- posterior_draws(fit, chain = c(1, 2), draw = c(1, 4))
    expect_length(dr, 2L)
    expect_length(dr[[2]]$rate, nrow(fit$data$dd))
    expect_true(all(dr[[2]]$rate > 0) && all(dr[[2]]$p_link >= 0 & dr[[2]]$p_link <= 1))
  }
  # the stored draws of a model without allocation give its formula
  m4 <- fit_latent(h$train, latent_model(), activity = act, chains = 1, warmup = 20, iter = 10, control = ctl)
  dr <- posterior_draws(m4, FUN = function(d) d)[[2]]
  X <- m4$data; gh <- gh_normal(m4$model$detection$nodes)
  x <- gh$x[m4$chains[[1]]$store$node[X$loc$mw[X$dd$dyad], 2]]
  p <- dr$par
  expect_equal(dr$rate, exp(p[["b0"]] + p[["b1"]] * X$dd$za + p[["b2"]] * X$dd$zb + p[["tau"]] * x))
  expect_length(posterior_draws(m4), m4$chains[[1]]$store$i)
})
