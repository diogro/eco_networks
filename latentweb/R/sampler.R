# One chain of the metaweb sampler (blocked Gibbs). Per iteration:
#   a. metaweb M | parameters: local links and pair strengths summed out, one
#      log-likelihood ratio per metaweb pair, `sweeps` sweeps of the nested
#      block model (rgraphtool's latent Poisson state with a binary
#      measurement). With metaweb weights the measurement is the table of
#      log-likelihoods of each pair at w = 0..w_max, local links summed out,
#      and the sweeps sample the weights, which are the pair strengths;
#   b. pair strength (node) | M, then local links A | node, M;
#   c. detection parameters | A, nodes: one-at-a-time random-walk Metropolis;
#   d. co-occurrence (r1, u_k, mu, sigma) | A, M.
# Proposal sds adapt towards 35% acceptance during warm-up, then stay fixed.
# Link probabilities, rates and strengths are Rao-Blackwellised.
run_chain <- function(chain, X, model, ctl) {
  t0 <- Sys.time()
  set.seed(ctl$seed + chain)
  loc <- X$loc; P <- X$P; B <- X$B; K <- X$K
  n_loc <- nrow(loc); n_mw <- nrow(X$cp)
  det <- build_detection(model$detection, X, ctl)
  gh <- det$nodes; lw <- log(gh$w); G <- length(gh$x)
  overlap <- model$cooccurrence == "overlap"
  if (overlap && is.null(loc$lov)) stop("co-occurrence from overlap needs activities: pass `activity` to fit_latent()")
  lov <- if (overlap) loc$lov else numeric(n_loc)
  weighted <- !is.null(det$mult)
  mw_weights <- isTRUE(model$detection$weights)
  if (mw_weights) lw <- numeric(G)             # the block model is the prior of the weights
  mw_dyads <- cbind(X$cp$pi, P + X$cp$bj)
  # the measurement of the metaweb pairs: dyads that co-occur nowhere carry no data
  measure <- function(ln) {
    if (mw_weights) list(table = cbind(0, ln$Lg)) else list(llr = ln$llr)
  }

  par <- det$init; npar <- length(par)
  r1 <- if (overlap) 1 else 0; mu <- 0; log_sigma <- 0; u <- rep(mu, K)
  sd <- c(det$sd, if (overlap) c(r1 = 0.05), u = 0.2, log_sigma = 0.1)
  acc <- 0 * sd; n_acc <- 0L

  local_nodes <- function(par, u, r1) {
    eta <- u[loc$k] + r1 * lov
    a <- stats::plogis(eta, log.p = TRUE) + det$link(par) - det$l0     # local pairs x nodes
    b <- stats::plogis(-eta, log.p = TRUE)
    Lg <- sweep(rowsum(logaddexp(a, b), loc$mw), 2L, lw, `+`)          # metaweb pairs x nodes
    list(a = a, b = b, Lg = Lg, llr = row_lse(Lg))
  }
  dens_loglik <- function(A, S, u, r1) {
    eta <- u[loc$k[S]] + r1 * lov[S]
    ifelse(A[S], stats::plogis(eta, log.p = TRUE), stats::plogis(-eta, log.p = TRUE))
  }

  g <- rgraphtool::bipartite_graph(X$inc, weight_mode = "binary")
  ln <- local_nodes(par, u, r1)
  m0 <- if (mw_weights) rgraphtool::dyad_measurement("table", mw_dyads, table = cbind(0, ln$Lg)) else
    rgraphtool::dyad_measurement("binary", mw_dyads, llr = ln$llr, default = 0)
  st <- rgraphtool::latent_poisson_block_state(g, m0, type = "type", nested = TRUE)
  st <- rgraphtool::reconstruct_network(st, nsamples = 1L, burnin = ctl$init_sweeps, thin = 1L)$state

  n_iter <- ctl$warmup + ctl$iter
  nat <- det$natural(par)
  cols <- c(names(nat), if (overlap) "r1", "mu", "sigma", if (mw_weights) c("mean_weight", "max_weight"),
            "metaweb_links", "metaweb_links_cooccurring", "local_links")
  trace <- matrix(NA_real_, n_iter, length(cols), dimnames = list(NULL, cols))
  sum_pA <- numeric(n_loc); sum_M <- numeric(P * B); sum_u <- numeric(K); n_rec <- 0L
  sum_rate <- numeric(n_loc); sum_str <- numeric(n_mw)
  n_store <- if (ctl$store_every > 0L) ctl$iter %/% ctl$store_every else 0L
  store <- list(pA = matrix(NA_real_, n_loc, n_store), node = matrix(NA_integer_, n_mw, n_store),
                nat = matrix(NA_real_, n_store, length(nat), dimnames = list(NULL, names(nat))), i = 0L)

  for (it in seq_len(n_iter)) {
    record <- it > ctl$warmup
    par0 <- par

    # a. metaweb
    ln <- local_nodes(par, u, r1)
    st <- do.call(rgraphtool::set_dyad_measurement, c(list(st), measure(ln)))
    st <- rgraphtool::reconstruct_network(st, nsamples = 1L, burnin = 0L, thin = ctl$sweeps,
                                          init_sbm = FALSE)$state
    W_full <- metaweb_weights(st, P, B)
    M_full <- W_full > 0L
    M_mw <- M_full[X$cp$full]
    M <- M_mw[loc$mw]

    # b. pair strength, then local links
    if (mw_weights) {
      # the weight is the node. P(w | w > 0, data, the other weights) for the summaries
      node <- pmax(W_full[X$cp$full], 1L)
      Pg <- if (record) {
        pw <- rgraphtool::edge_multiplicity_probabilities(st, mw_dyads, w_max = G)
        pw[, -1L, drop = FALSE] / pmax(1 - pw[, 1L], .Machine$double.xmin)
      } else NULL
    } else Pg <- exp(ln$Lg - ln$llr)                    # P(node | data, M = 1)
    if (record && weighted) sum_str <- sum_str + drop(Pg %*% det$mult(par0))
    if (mw_weights) {
    } else if (G > 1L) {
      Pd <- Pg
      if (any(!M_mw)) Pd[!M_mw, ] <- matrix(gh$w, sum(!M_mw), G, byrow = TRUE)
      cum <- Pd %*% upper.tri(diag(G), diag = TRUE)
      node <- pmin(rowSums(cum < stats::runif(n_mw) * cum[, G]) + 1L, G)
    } else node <- rep(1L, n_mw)
    pA_g <- stats::plogis(ln$a[cbind(seq_len(n_loc), node[loc$mw])] - ln$b) * M
    A <- stats::runif(n_loc) < pA_g

    # c. detection
    lpf <- det$conditional(A, gh$x[node])
    lp <- lpf(par); a_det <- numeric(npar)
    for (r in seq_len(ctl$h_steps)) for (p in seq_len(npar)) {
      p1 <- par; p1[p] <- p1[p] + stats::rnorm(1, 0, sd[p])
      lp1 <- lpf(p1)
      if (log(stats::runif(1)) < lp1 - lp) { par <- p1; lp <- lp1; a_det[p] <- a_det[p] + 1 }
    }
    a_det <- a_det / ctl$h_steps

    # d. co-occurrence: overlap slope, network densities and their distribution
    S <- which(M); a_r1 <- NULL
    if (overlap) {
      r1_new <- r1 + stats::rnorm(1, 0, sd[["r1"]])
      d <- sum(dens_loglik(A, S, u, r1_new)) - sum(dens_loglik(A, S, u, r1)) +
        stats::dnorm(r1_new, 0, ctl$prior_sd, log = TRUE) - stats::dnorm(r1, 0, ctl$prior_sd, log = TRUE)
      a_r1 <- log(stats::runif(1)) < d
      if (a_r1) r1 <- r1_new
    }
    sigma <- exp(log_sigma)
    u_new <- u + stats::rnorm(K, 0, sd[["u"]])
    lk <- rowsum(dens_loglik(A, S, u, r1), loc$k[S])
    lk_new <- rowsum(dens_loglik(A, S, u_new, r1), loc$k[S])
    d_ll <- numeric(K); kk <- as.integer(rownames(lk)); d_ll[kk] <- lk_new[, 1] - lk[, 1]
    d_ll <- d_ll + stats::dnorm(u_new, mu, sigma, log = TRUE) - stats::dnorm(u, mu, sigma, log = TRUE)
    a_u <- log(stats::runif(K)) < d_ll
    u[a_u] <- u_new[a_u]
    prec <- K / sigma^2 + 1 / ctl$prior_sd^2
    mu <- stats::rnorm(1, (sum(u) / sigma^2) / prec, sqrt(1 / prec))
    ls_new <- log_sigma + stats::rnorm(1, 0, sd[["log_sigma"]])
    lp_s <- function(ls) sum(stats::dnorm(u, mu, exp(ls), log = TRUE)) + stats::dnorm(exp(ls), 0, 1, log = TRUE) + ls
    a_s <- log(stats::runif(1)) < lp_s(ls_new) - lp_s(log_sigma)
    if (a_s) log_sigma <- ls_new

    acc <- acc + c(a_det, a_r1, mean(a_u), a_s); n_acc <- n_acc + 1L
    if (!record && it %% ctl$adapt_every == 0L) {
      sd <- sd * exp(acc / n_acc - 0.35)
      acc[] <- 0; n_acc <- 0L
    }

    nat <- det$natural(par)
    trace[it, ] <- c(nat, if (overlap) r1, mu, exp(log_sigma),
                     # weights of the pairs that co-occur somewhere: the others have no data and no cap
                     if (mw_weights) c(mean(W_full[X$cp$full][M_mw]), max(W_full[X$cp$full])),
                     sum(M_full), sum(M_mw), sum(A))
    if (record) {
      PgA <- Pg[loc$mw, , drop = FALSE] * stats::plogis(ln$a - ln$b)   # P(node, A = 1 | M = 1, data)
      sum_pA <- sum_pA + pmin(rowSums(PgA), 1) * M; sum_M <- sum_M + M_full; sum_u <- sum_u + u
      if (weighted) sum_rate <- sum_rate + drop(PgA %*% det$mult(par0)) * M * det$rate_base(par0)
      n_rec <- n_rec + 1L
      if (n_store > 0L && (it - ctl$warmup) %% ctl$store_every == 0L) {
        store$i <- store$i + 1L
        store$pA[, store$i] <- pA_g; store$node[, store$i] <- node; store$nat[store$i, ] <- nat
      }
    }
    if (ctl$refresh > 0L && it %% ctl$refresh == 0L) {
      message(sprintf("chain %d iter %d/%d: %s | metaweb %d/%d, local %d (%.1f min)", chain, it, n_iter,
                      paste(sprintf("%s=%.2f", cols[seq_len(length(cols) - 3L)], trace[it, seq_len(length(cols) - 3L)]),
                            collapse = " "),
                      sum(M_mw), sum(M_full), sum(A), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    }
  }
  list(chain = chain, trace = trace, prob_local = sum_pA / n_rec, prob_metaweb = sum_M / n_rec,
       u = sum_u / n_rec, rate_local = if (weighted) sum_rate / n_rec,
       strength_metaweb = if (weighted) sum_str / n_rec, store = store, sd = sd,
       minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
}
