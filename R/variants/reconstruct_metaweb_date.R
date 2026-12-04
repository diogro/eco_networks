# The metaweb model of R/variants/reconstruct_metaweb.R plus a site x date effect on
# detection: catches vary from one sampling date to the next (weather,
# flowering on the day, netting conditions) in ways the seasonal activity
# curves cannot capture.
#
# Model, as R/variants/reconstruct_metaweb.R except detection:
#   a local link of plant i and bee j in site-year k is recorded on date t
#   with d_kijt = 1 - exp(-lambda_kijt),
#     log lambda_kijt = b0 + b1 z(log bee activity) + b2 z(log plant
#                       visitation) + delta_kt,
#   delta_kt ~ N(0, omega^2), shared by every pair sampled on that date.
#   omega ~ half-N(0, 1); other priors as before.
#   On a date the model has not seen (R/variants/holdout_check.R), delta is unknown
#   and detection is averaged over N(0, omega^2). Since detection is concave
#   in log lambda, that average is lower than detection at delta = 0.
#
# Sampler (blocked Gibbs), per iteration:
#   a. metaweb M | theta, delta, rho, local links integrated out (as model 3);
#   b. local links A | M;
#   c. (b0, b1, b2) | A, delta: random-walk Metropolis, one at a time;
#      delta_kt | A, theta: independent random-walk Metropolis per site-date;
#      a joint move b0 + c, delta - c (likelihood unchanged) against the
#      b0-delta ridge; log omega | delta: random-walk Metropolis;
#   d. density (r1, u_k, mu, sigma) | A, M as before.
#
# Usage:
#   Rscript R/variants/reconstruct_metaweb_date.R chain <k>
#   Rscript R/variants/reconstruct_metaweb_date.R combine
# Output (data/reconstruction_metaweb_date/, or ..._holdout with
#   ECO_HOLDOUT=1): chain_<k>.rds, pairs.csv, networks.csv, metaweb.csv,
#   params.csv, date_effects.csv

source("R/variants/reconstruct_metaweb.R")   # MW, mweb, logaddexp, metaweb_edges, combine_metaweb

mdate <- modifyList(mweb, list(
  init_log_omega = log(0.3),
  omega_prior_sd = 1,
  init_sd = c(b0 = 0.02, b1 = 0.02, b2 = 0.02, delta = 0.2, shift = 0.05, log_omega = 0.05,
              r1 = 0.05, u = 0.2, log_sigma = 0.1),
  seed = 20261207L,
  out_dir = out_path("data/reconstruction_metaweb_date")
))

det_loglik <- function(lin, det) ifelse(det == 1L, log(-expm1(-exp(lin))), -exp(lin))

run_date_chain <- function(k, opts = mdate, X = MW) {
  t0 <- Sys.time()
  set.seed(opts$seed + k)
  loc <- X$loc; dd <- X$dd; P <- X$P; B <- X$B; K <- X$K
  sd_key <- paste(dd$site_year, dd$Date)
  sdates <- unique(sd_key)
  dd_s <- match(sd_key, sdates); S_n <- length(sdates)

  theta <- opts$init_theta; delta <- rep(0, S_n); log_omega <- opts$init_log_omega
  r1 <- opts$init_r1; mu <- opts$init_mu; log_sigma <- opts$init_log_sigma
  u <- rep(mu, K)
  sd <- opts$init_sd
  acc <- setNames(numeric(length(sd)), names(sd)); n_acc <- 0L

  local_terms <- function(theta, delta, u, r1) {
    lin <- theta[1] + theta[2] * dd$za + theta[3] * dd$zb + delta[dd_s]
    l1 <- rowsum(det_loglik(lin, dd$det), dd$dyad)[, 1]
    eta <- u[loc$k] + r1 * loc$lov
    list(a = plogis(eta, log.p = TRUE) + l1 - loc$l0, b = plogis(-eta, log.p = TRUE))
  }
  dens_loglik <- function(A, S, u, r1) {
    eta <- u[loc$k[S]] + r1 * loc$lov[S]
    ifelse(A[S], plogis(eta, log.p = TRUE), plogis(-eta, log.p = TRUE))
  }

  lt <- local_terms(theta, delta, u, r1)
  st <- llr_block_state(X$g, X$cp_dyads, rowsum(logaddexp(lt$a, lt$b), loc$mw)[, 1],
                        llr_default = 0, type = "type", nested = TRUE)
  st <- reconstruct_network(st, nsamples = 1L, burnin = opts$init_sweeps, thin = 1L)$state

  n_iter <- opts$burnin_iter + opts$sample_iter
  trace <- data.frame(iter = seq_len(n_iter), b0 = NA_real_, b1 = NA_real_, b2 = NA_real_,
                      omega = NA_real_, r1 = NA_real_, mu = NA_real_, sigma = NA_real_,
                      metaweb_links = NA_integer_, metaweb_links_cooccurring = NA_integer_,
                      local_links = NA_integer_)
  sum_pA <- numeric(nrow(loc)); sum_M <- numeric(P * B); sum_u <- numeric(K)
  sum_delta <- numeric(S_n); sum_delta2 <- numeric(S_n); n_rec <- 0L

  for (it in seq_len(n_iter)) {
    record <- it > opts$burnin_iter

    # a. metaweb | theta, delta, rho (local links integrated out)
    lt <- local_terms(theta, delta, u, r1)
    st <- set_dyad_llr(st, rowsum(logaddexp(lt$a, lt$b), loc$mw)[, 1])
    st <- reconstruct_network(st, nsamples = 1L, burnin = 0L, thin = opts$sweeps,
                              init_sbm = FALSE)$state
    M_full <- logical(P * B); M_full[metaweb_edges(st, P, B)] <- TRUE
    M <- M_full[loc$full]

    # b. local links | metaweb
    pA <- ifelse(M, plogis(lt$a - lt$b), 0)
    A <- runif(nrow(loc)) < pA

    # c. detection | local links
    sel <- A[dd$dyad]
    za <- dd$za[sel]; zb <- dd$zb[sel]; det <- dd$det[sel]; s <- dd_s[sel]
    omega <- exp(log_omega)
    lp_b <- function(th) sum(det_loglik(th[1] + th[2] * za + th[3] * zb + delta[s], det)) +
      sum(dnorm(th, 0, opts$prior_sd, log = TRUE))
    lp <- lp_b(theta); a_b <- numeric(3); a_d <- 0
    for (r in seq_len(opts$h_steps)) {
      for (p in 1:3) {
        th1 <- theta; th1[p] <- th1[p] + rnorm(1, 0, sd[p])
        lp1 <- lp_b(th1)
        if (log(runif(1)) < lp1 - lp) { theta <- th1; lp <- lp1; a_b[p] <- a_b[p] + 1 }
      }
      # delta per site-date
      base <- theta[1] + theta[2] * za + theta[3] * zb
      d_new <- delta + rnorm(S_n, 0, sd["delta"])
      dl <- numeric(S_n)
      rs <- rowsum(det_loglik(base + d_new[s], det) - det_loglik(base + delta[s], det), s)
      dl[as.integer(rownames(rs))] <- rs[, 1]
      dl <- dl + dnorm(d_new, 0, omega, log = TRUE) - dnorm(delta, 0, omega, log = TRUE)
      a <- log(runif(S_n)) < dl
      delta[a] <- d_new[a]; a_d <- a_d + mean(a)
      lp <- lp_b(theta)
    }
    a_b <- a_b / opts$h_steps; a_d <- a_d / opts$h_steps

    # joint shift along the b0-delta ridge (likelihood unchanged)
    c_sh <- rnorm(1, 0, sd["shift"])
    l_sh <- dnorm(theta[1] + c_sh, 0, opts$prior_sd, log = TRUE) - dnorm(theta[1], 0, opts$prior_sd, log = TRUE) +
      sum(dnorm(delta - c_sh, 0, omega, log = TRUE) - dnorm(delta, 0, omega, log = TRUE))
    a_sh <- log(runif(1)) < l_sh
    if (a_sh) { theta[1] <- theta[1] + c_sh; delta <- delta - c_sh }

    lp_o <- function(lo) sum(dnorm(delta, 0, exp(lo), log = TRUE)) +
      dnorm(exp(lo), 0, opts$omega_prior_sd, log = TRUE) + lo
    lo_new <- log_omega + rnorm(1, 0, sd["log_omega"])
    a_o <- log(runif(1)) < lp_o(lo_new) - lp_o(log_omega)
    if (a_o) log_omega <- lo_new

    # d. density and co-occurrence | local links, metaweb
    S <- which(M)
    ll <- sum(dens_loglik(A, S, u, r1)) + dnorm(r1, 0, opts$prior_sd, log = TRUE)
    r1_new <- r1 + rnorm(1, 0, sd["r1"])
    ll_new <- sum(dens_loglik(A, S, u, r1_new)) + dnorm(r1_new, 0, opts$prior_sd, log = TRUE)
    a_r1 <- log(runif(1)) < ll_new - ll
    if (a_r1) r1 <- r1_new

    sigma <- exp(log_sigma)
    u_new <- u + rnorm(K, 0, sd["u"])
    lk <- rowsum(dens_loglik(A, S, u, r1), loc$k[S])
    lk_new <- rowsum(dens_loglik(A, S, u_new, r1), loc$k[S])
    d_ll <- numeric(K); kk <- as.integer(rownames(lk)); d_ll[kk] <- lk_new[, 1] - lk[, 1]
    d_ll <- d_ll + dnorm(u_new, mu, sigma, log = TRUE) - dnorm(u, mu, sigma, log = TRUE)
    a_u <- log(runif(K)) < d_ll
    u[a_u] <- u_new[a_u]

    prec <- K / sigma^2 + 1 / opts$prior_sd^2
    mu <- rnorm(1, (sum(u) / sigma^2) / prec, sqrt(1 / prec))

    ls_new <- log_sigma + rnorm(1, 0, sd["log_sigma"])
    lp_s <- function(ls) sum(dnorm(u, mu, exp(ls), log = TRUE)) + dnorm(exp(ls), 0, 1, log = TRUE) + ls
    a_s <- log(runif(1)) < lp_s(ls_new) - lp_s(log_sigma)
    if (a_s) log_sigma <- ls_new

    acc <- acc + c(a_b, a_d, a_sh, a_o, a_r1, mean(a_u), a_s); n_acc <- n_acc + 1L
    if (!record && it %% 200L == 0L) {          # adapt towards 35% acceptance
      sd <- sd * exp(acc / n_acc - 0.35)
      acc[] <- 0; n_acc <- 0L
    }

    trace[it, -1L] <- list(theta[1], theta[2], theta[3], exp(log_omega), r1, mu, exp(log_sigma),
                           sum(M_full), sum(M_full[X$cp$full]), sum(A))
    if (record) {
      sum_pA <- sum_pA + pA; sum_M <- sum_M + M_full; sum_u <- sum_u + u
      sum_delta <- sum_delta + delta; sum_delta2 <- sum_delta2 + delta^2
      n_rec <- n_rec + 1L
    }
    if (it %% 1000L == 0L) {
      message(sprintf("chain %d iter %d/%d: b=(%.2f %.2f %.2f) omega=%.2f r1=%.2f mu=%.2f sigma=%.2f metaweb=%d/%d local=%d (%.1f min)",
                      k, it, n_iter, theta[1], theta[2], theta[3], exp(log_omega), r1, mu,
                      exp(log_sigma), sum(M_full[X$cp$full]), sum(M_full), sum(A),
                      as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    }
  }
  list(trace = trace, prob_local = sum_pA / n_rec, prob_metaweb = sum_M / n_rec,
       u = sum_u / n_rec, delta = sum_delta / n_rec,
       delta_sd = sqrt(pmax(sum_delta2 / n_rec - (sum_delta / n_rec)^2, 0)),
       site_dates = sdates, sd = sd, opts = opts)
}

combine_date <- function(opts = mdate, X = MW) {
  out <- combine_metaweb(opts, X)
  chains <- lapply(file.path(opts$out_dir, sprintf("chain_%d.rds", seq_len(opts$nchains))), readRDS)
  sk <- chains[[1]]$site_dates
  dm <- sapply(chains, `[[`, "delta")
  ds <- sapply(chains, `[[`, "delta_sd")
  rec <- X$dd |> group_by(key = paste(site_year, Date)) |>
    summarise(site_year = first(site_year), Date = first(Date), records = sum(det),
              .groups = "drop")
  de <- tibble(key = sk, delta = rowMeans(dm),
               delta_sd = sqrt(rowMeans(ds^2) + apply(dm, 1L, var) * (ncol(dm) - 1) / ncol(dm)),
               delta_chain_range = apply(dm, 1L, function(x) diff(range(x)))) |>
    left_join(rec, by = "key") |>
    select(site_year, Date, records, delta, delta_sd, delta_chain_range)
  write.csv(de, file.path(opts$out_dir, "date_effects.csv"), row.names = FALSE)
  out$date_effects <- de
  invisible(out)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  dir.create(mdate$out_dir, showWarnings = FALSE, recursive = TRUE)
  if (length(args) >= 2L && args[1L] == "chain") {
    k <- as.integer(args[2L])
    saveRDS(run_date_chain(k), file.path(mdate$out_dir, sprintf("chain_%d.rds", k)))
  } else if (length(args) >= 1L && args[1L] == "combine") {
    out <- combine_date()
    print(out$params |> filter(kept) |> group_by(chain) |>
            summarise(across(c(b0, b1, b2, omega, r1, mu, sigma, metaweb_links_cooccurring,
                               local_links), median)))
    print(summary(select(out$networks, links_observed, links_expected,
                         links_expected_chain_sd, max_prob_chain_range)))
    print(summary(select(out$date_effects, delta, delta_sd, delta_chain_range)))
  } else {
    stop("usage: Rscript R/variants/reconstruct_metaweb_date.R chain <k> | combine")
  }
}
