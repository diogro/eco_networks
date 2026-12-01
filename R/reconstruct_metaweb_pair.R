# The metaweb model of R/reconstruct_metaweb.R plus a pair-level interaction
# strength: species pairs differ in how often they interact beyond what
# their activities imply.
#
# Model, as R/reconstruct_metaweb.R except detection:
#   a local link of plant i and bee j in site-year k is recorded on date t
#   with d_kijt = 1 - exp(-lambda_kijt),
#     log lambda_kijt = b0 + b1 z(log bee activity) + b2 z(log plant
#                       visitation) + tau * eta_ij,
#   eta_ij the pair's interaction strength, shared by every site-year where
#   both species occur. eta_ij has a discrete standard-normal prior on
#   `n_nodes` Gauss-Hermite nodes (weights as prior probabilities), so it can
#   be summed out exactly. tau ~ half-N(0, 2^2); other priors as before.
#
# Sampler (blocked Gibbs), per iteration:
#   a. metaweb M | theta, tau, rho: local links and eta summed out,
#      llr_ij = log sum_g w_g prod_k (rho e^{l1_kg - l0_k} + 1 - rho);
#   b. eta | M (summed over local links), then local links A | eta, M;
#   c. (b0, b1, b2, log tau) | A, eta: random-walk Metropolis, one at a time;
#   d. density (r1, u_k, mu, sigma) | A, M as before.
#   Local link probabilities are Rao-Blackwellised over eta and A. Every
#   `store_every` kept iterations the state is stored (P(A = 1 | eta), eta,
#   theta) for predictions on held-out dates (R/holdout_check.R).
#
# Usage:
#   Rscript R/reconstruct_metaweb_pair.R chain <k>
#   Rscript R/reconstruct_metaweb_pair.R combine
# Output (data/reconstruction_metaweb_pair/, or ..._holdout with
#   ECO_HOLDOUT=1): chain_<k>.rds, pairs.csv, networks.csv, metaweb.csv,
#   params.csv

source("R/reconstruct_metaweb.R")   # MW, mweb, logaddexp, metaweb_edges, combine_metaweb

mpair <- modifyList(mweb, list(
  init_theta = c(b0 = -2, b1 = 0.5, b2 = 0.5),
  init_log_tau = 0,
  tau_prior_sd = 2,
  n_nodes = 15L,
  store_every = 20L,
  init_sd = c(b0 = 0.02, b1 = 0.02, b2 = 0.02, log_tau = 0.02,
              r1 = 0.05, u = 0.2, log_sigma = 0.1),
  seed = 20261206L,
  out_dir = out_path("data/reconstruction_metaweb_pair")
))

# Gauss-Hermite nodes and weights for a standard normal (Golub-Welsch)
gh_normal <- function(n) {
  J <- matrix(0, n, n)
  off <- sqrt(seq_len(n - 1L))
  J[cbind(seq_len(n - 1L), 2:n)] <- off
  J[cbind(2:n, seq_len(n - 1L))] <- off
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(x = e$values[o], w = e$vectors[1L, o]^2)
}

row_lse <- function(m) {
  mx <- apply(m, 1L, max)
  mx + log(rowSums(exp(m - mx)))
}

det_loglik <- function(lin, det) ifelse(det == 1L, log(-expm1(-exp(lin))), -exp(lin))

run_pair_chain <- function(k, opts = mpair, X = MW) {
  t0 <- Sys.time()
  set.seed(opts$seed + k)
  loc <- X$loc; dd <- X$dd; P <- X$P; B <- X$B; K <- X$K
  n_loc <- nrow(loc); n_mw <- nrow(X$cp)
  gh <- gh_normal(opts$n_nodes); lw <- log(gh$w); G <- length(gh$x)
  dd_mw <- loc$mw[dd$dyad]

  theta <- opts$init_theta; log_tau <- opts$init_log_tau
  r1 <- opts$init_r1; mu <- opts$init_mu; log_sigma <- opts$init_log_sigma
  u <- rep(mu, K)
  sd <- opts$init_sd
  acc <- setNames(numeric(length(sd)), names(sd)); n_acc <- 0L

  # l1 per local pair and node, l0 per local pair
  local_nodes <- function(theta, tau, u, r1) {
    base <- theta[1] + theta[2] * dd$za + theta[3] * dd$zb
    L1 <- rowsum(sapply(gh$x, function(x) det_loglik(base + tau * x, dd$det)), dd$dyad)
    eta <- u[loc$k] + r1 * loc$lov
    a <- plogis(eta, log.p = TRUE) + L1 - loc$l0       # n_loc x G
    b <- plogis(-eta, log.p = TRUE)                    # n_loc
    S <- rowsum(logaddexp(a, b), loc$mw)               # n_mw x G
    Lg <- sweep(S, 2L, lw, `+`)
    list(a = a, b = b, Lg = Lg, llr = row_lse(Lg))
  }
  dens_loglik <- function(A, S, u, r1) {
    eta <- u[loc$k[S]] + r1 * loc$lov[S]
    ifelse(A[S], plogis(eta, log.p = TRUE), plogis(-eta, log.p = TRUE))
  }
  det_logpost <- function(par, rows_lin, rows_eta, rows_det) {
    # par: b0, b1, b2, log_tau
    tau <- exp(par[4])
    sum(det_loglik(par[1] + par[2] * rows_lin$za + par[3] * rows_lin$zb + tau * rows_eta, rows_det)) +
      sum(dnorm(par[1:3], 0, opts$prior_sd, log = TRUE)) +
      dnorm(tau, 0, opts$tau_prior_sd, log = TRUE) + par[4]
  }

  ln <- local_nodes(theta, exp(log_tau), u, r1)
  st <- llr_block_state(X$g, X$cp_dyads, ln$llr, llr_default = 0, type = "type", nested = TRUE)
  st <- reconstruct_network(st, nsamples = 1L, burnin = opts$init_sweeps, thin = 1L)$state

  n_iter <- opts$burnin_iter + opts$sample_iter
  trace <- data.frame(iter = seq_len(n_iter), b0 = NA_real_, b1 = NA_real_, b2 = NA_real_,
                      tau = NA_real_, r1 = NA_real_, mu = NA_real_, sigma = NA_real_,
                      metaweb_links = NA_integer_, metaweb_links_cooccurring = NA_integer_,
                      local_links = NA_integer_)
  sum_pA <- numeric(n_loc); sum_M <- numeric(P * B); sum_u <- numeric(K); n_rec <- 0L
  n_store <- opts$sample_iter %/% opts$store_every
  store <- list(pA = matrix(NA_real_, n_loc, n_store), eps = matrix(NA_real_, n_mw, n_store),
                theta = matrix(NA_real_, n_store, 3L), i = 0L)

  for (it in seq_len(n_iter)) {
    record <- it > opts$burnin_iter
    tau <- exp(log_tau)

    # a. metaweb
    ln <- local_nodes(theta, tau, u, r1)
    st <- set_dyad_llr(st, ln$llr)
    st <- reconstruct_network(st, nsamples = 1L, burnin = 0L, thin = opts$sweeps,
                              init_sbm = FALSE)$state
    M_full <- logical(P * B); M_full[metaweb_edges(st, P, B)] <- TRUE
    M_mw <- M_full[X$cp$full]
    M <- M_mw[loc$mw]

    # b. pair strength, then local links
    Pg <- exp(ln$Lg - ln$llr)                           # P(node | data, M = 1)
    Pg[!M_mw, ] <- matrix(gh$w, sum(!M_mw), G, byrow = TRUE)
    cum <- Pg %*% upper.tri(diag(G), diag = TRUE)
    g <- pmin(rowSums(cum < runif(n_mw) * cum[, G]) + 1L, G)
    eps <- tau * gh$x[g]
    pA_g <- plogis(ln$a[cbind(seq_len(n_loc), g[loc$mw])] - ln$b) * M
    A <- runif(n_loc) < pA_g

    # c. detection and pair-strength sd
    sel <- A[dd$dyad]
    rows_lin <- dd[sel, c("za", "zb")]; rows_det <- dd$det[sel]
    rows_eta <- gh$x[g[dd_mw[sel]]]
    par <- c(theta, log_tau)
    lp <- det_logpost(par, rows_lin, rows_eta, rows_det)
    a_det <- numeric(4)
    for (r in seq_len(opts$h_steps)) {
      for (p in 1:4) {
        p1 <- par; p1[p] <- p1[p] + rnorm(1, 0, sd[p])
        lp1 <- det_logpost(p1, rows_lin, rows_eta, rows_det)
        if (log(runif(1)) < lp1 - lp) { par <- p1; lp <- lp1; a_det[p] <- a_det[p] + 1 }
      }
    }
    theta <- setNames(par[1:3], names(opts$init_theta)); log_tau <- par[4]
    a_det <- a_det / opts$h_steps

    # d. density and co-occurrence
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

    acc <- acc + c(a_det, a_r1, mean(a_u), a_s); n_acc <- n_acc + 1L
    if (!record && it %% 200L == 0L) {
      sd <- sd * exp(acc / n_acc - 0.35)
      acc[] <- 0; n_acc <- 0L
    }

    trace[it, -1L] <- list(theta[1], theta[2], theta[3], exp(log_tau), r1, mu, exp(log_sigma),
                           sum(M_full), sum(M_mw), sum(A))
    if (record) {
      pA_rb <- rowSums(Pg[loc$mw, , drop = FALSE] * plogis(ln$a - ln$b)) * M
      sum_pA <- sum_pA + pA_rb; sum_M <- sum_M + M_full; sum_u <- sum_u + u
      n_rec <- n_rec + 1L
      if ((it - opts$burnin_iter) %% opts$store_every == 0L) {
        store$i <- store$i + 1L
        store$pA[, store$i] <- pA_g; store$eps[, store$i] <- eps
        store$theta[store$i, ] <- theta
      }
    }
    if (it %% 1000L == 0L) {
      message(sprintf("chain %d iter %d/%d: b=(%.2f %.2f %.2f) tau=%.2f r1=%.2f mu=%.2f sigma=%.2f metaweb=%d/%d local=%d (%.1f min)",
                      k, it, n_iter, theta[1], theta[2], theta[3], exp(log_tau), r1, mu,
                      exp(log_sigma), sum(M_mw), sum(M_full), sum(A),
                      as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    }
  }
  list(trace = trace, prob_local = sum_pA / n_rec, prob_metaweb = sum_M / n_rec,
       u = sum_u / n_rec, sd = sd, opts = opts, store = store,
       keys = paste(loc$site_year, loc$plant, loc$pollinator), mw = loc$mw)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  dir.create(mpair$out_dir, showWarnings = FALSE, recursive = TRUE)
  if (length(args) >= 2L && args[1L] == "chain") {
    k <- as.integer(args[2L])
    saveRDS(run_pair_chain(k), file.path(mpair$out_dir, sprintf("chain_%d.rds", k)))
  } else if (length(args) >= 1L && args[1L] == "combine") {
    out <- combine_metaweb(mpair)
    print(out$params |> filter(kept) |> group_by(chain) |>
            summarise(across(c(b0, b1, b2, tau, r1, mu, sigma, metaweb_links_cooccurring,
                               local_links), median)))
    print(summary(select(out$networks, links_observed, links_expected,
                         links_expected_chain_sd, max_prob_chain_range)))
  } else {
    stop("usage: Rscript R/reconstruct_metaweb_pair.R chain <k> | combine")
  }
}
