# a small simulated study: 6 networks on 2 sites, 5 dates each
sim <- function(seed = 1) {
  set.seed(seed)
  P <- 6; B <- 7
  M <- matrix(runif(P * B) < 0.4, P, B)
  rows <- list()
  for (k in 1:6) for (t in 1:5) for (i in 1:P) for (j in 1:B) {
    n <- if (M[i, j]) rnbinom(1, size = 0.6, mu = 0.6) else 0L
    if (n > 0) rows[[length(rows) + 1L]] <- data.frame(
      net = paste0("s", (k - 1) %% 2 + 1, ".", 2000 + (k + 1) %/% 2), site = paste0("s", (k - 1) %% 2 + 1),
      date = sprintf("%d-06-%02d", 2000 + (k + 1) %/% 2, 5 * t), plant = paste0("P", i), bee = paste0("B", j), n = n)
  }
  do.call(rbind, rows)
}
d <- sim()
v <- visits(d, "net", "date", "plant", "bee", site = "site", count = "n")

test_that("visits and held-out dates", {
  expect_s3_class(v, "visits")
  expect_equal(sum(v$records$n), sum(d$n))
  h <- hold_out_dates(v)
  expect_equal(nrow(h$held), length(unique(v$dates$network)))
  expect_equal(nrow(h$train$dates) + nrow(h$test$dates), nrow(v$dates))
  expect_identical(hold_out_dates(v)$held, h$held)
})

test_that("models 2 to 5 fit, summarise and predict", {
  skip_on_cran()
  h <- hold_out_dates(v)
  act <- suppressWarnings(suppressMessages(fit_activity(h$train, dates = v$dates)))
  expect_true(all(act$plant$activity > 0))
  ctl <- list(refresh = 0, init_sweeps = 50L, store_every = 5L)
  for (m in list(model_2(), model_3(), model_5(), model_4())) {
    fit <- fit_latent(h$train, m, activity = act, chains = 2, warmup = 40, iter = 20, cores = 1, control = ctl)
    ll <- local_links(fit)
    expect_true(all(ll$prob >= 0 & ll$prob <= 1))
    expect_true(all(ll$prob[ll$n_detected > 0] > 0.9))          # a recorded pair is a link
    expect_equal(nrow(metaweb_links(fit)), fit$data$P * fit$data$B)
    expect_equal(sum(network_summary(fit)$links_expected), sum(ll$prob))
    s <- score_heldout(fit, h$test, act)
    expect_true(all(s$pairs$p_rec > 0 & s$pairs$p_rec < 1))
    expect_true(is.finite(s$summary$log_score))
  }
  expect_true("rate" %in% names(ll) && "strength" %in% names(metaweb_links(fit)))
  one <- fit_latent(h$train, model_4(), activity = act, chain_ids = 3, warmup = 40, iter = 20, control = ctl)
  expect_length(c(fit, one)$chains, 3L)
  expect_error(fit_latent(h$train, model_3()), "activity")
  expect_error(fit_latent(h$train, model_1()), "not in the sampler")
})
