# A detection module is what the sampler needs to know about how links are
# recorded. build_detection() returns a list with
#   init, sd       unconstrained parameters and their initial proposal sds
#   nodes          Gauss-Hermite nodes (x, w) of the pair strength (one node, 0, without).
#                  With metaweb weights, x = log(1..w_max) and the block model
#                  is the prior, so w is flat
#   l0             log P(records | no link), per local pair
#   link(par)      log P(records | link, node), local pairs x nodes
#   conditional(A, x_mw)  the log posterior of par given the local links A
#                  and the node value of every metaweb pair, as a function
#   natural(par)   named parameters on their natural scale (the trace)
#   mult(par)      rate multiplier of each node (NULL without a rate)
#   rate_base(par) activity-only rate per local pair, mean over its dates
#   p_record(nat, x, new)  P(record on a new date | link), for prediction
build_detection <- function(det, X, ctl) {
  if (det$type == "beta") build_beta(X, ctl) else build_rate(det, X, ctl)
}

det_loglik <- function(lin, det) ifelse(det == 1L, log(-expm1(-exp(lin))), -exp(lin))
# negative binomial log-likelihood of n at log mean `lin`, shape phi, without
# the -lgamma(n + 1) term (the same without a link); lg = lgamma(n + phi) - lgamma(phi)
count_loglik <- function(lin, n, phi, lg) n * lin + phi * log(phi) - (n + phi) * logaddexp(log(phi), lin) + lg
# no link: n ~ Poisson(-log(1 - q)), so that P(n = 0) = 1 - q
count_loglik_nolink <- function(n, lq) { q1 <- -log1p(-exp(lq)); n * log(q1) - q1 }

build_rate <- function(det, X, ctl) {
  dd <- X$dd; loc <- X$loc; lq <- log(ctl$q)
  if (is.null(dd$za)) stop("this detection model needs activities: pass `activity` to fit_latent()")
  counts <- det$counts; ps <- det$pair_strength; wt <- isTRUE(det$weights)
  gh <- if (wt) list(x = log(seq_len(det$w_max)), w = rep(1, det$w_max)) else gh_normal(det$nodes)
  nm <- c("b0", "b1", "b2", if (ps) "log_tau", if (counts) "log_phi")
  # with metaweb weights the node is log w and enters the rate with slope one
  unpack <- function(par) list(b = par[1:3], tau = if (ps) exp(par[["log_tau"]]) else if (wt) 1 else 0,
                               phi = if (counts) exp(par[["log_phi"]]) else NA_real_)
  row_ll <- function(lin, n, det, phi) {
    if (counts) count_loglik(lin, n, phi, lgamma(n + phi) - lgamma(phi)) else det_loglik(lin, det)
  }
  list(
    init = c(b0 = -2, b1 = 0.5, b2 = 0.5, log_tau = 0, log_phi = 0)[nm],
    sd = c(b0 = 0.02, b1 = 0.02, b2 = 0.02, log_tau = 0.02, log_phi = 0.05)[nm],
    nodes = gh,
    l0 = rowsum(if (counts) count_loglik_nolink(dd$n, lq) else ifelse(dd$det == 1L, lq, log1p(-exp(lq))),
                dd$dyad)[, 1],
    link = function(par) {
      p <- unpack(par)
      base <- p$b[1] + p$b[2] * dd$za + p$b[3] * dd$zb
      rowsum(do.call(cbind, lapply(gh$x, function(x) row_ll(base + p$tau * x, dd$n, dd$det, p$phi))), dd$dyad)
    },
    conditional = function(A, x_mw) {
      sel <- A[dd$dyad]
      za <- dd$za[sel]; zb <- dd$zb[sel]; n <- dd$n[sel]; dt <- dd$det[sel]
      xe <- x_mw[loc$mw[dd$dyad[sel]]]
      function(par) {
        p <- unpack(par)
        sum(row_ll(p$b[1] + p$b[2] * za + p$b[3] * zb + p$tau * xe, n, dt, p$phi)) +
          sum(stats::dnorm(p$b, 0, ctl$prior_sd, log = TRUE)) +
          (if (ps) stats::dnorm(p$tau, 0, ctl$prior_sd, log = TRUE) + par[["log_tau"]] else 0) +
          (if (counts) stats::dnorm(par[["log_phi"]], 0, ctl$prior_sd, log = TRUE) else 0)
      }
    },
    natural = function(par) {
      p <- unpack(par)
      c(b0 = p$b[[1]], b1 = p$b[[2]], b2 = p$b[[3]], if (ps) c(tau = p$tau), if (counts) c(phi = p$phi))
    },
    mult = function(par) exp(unpack(par)$tau * gh$x),
    rate_base = function(par) {
      b <- par[1:3]
      rowsum(exp(b[1] + b[2] * dd$za + b[3] * dd$zb), dd$dyad)[, 1] / loc$n_dates
    },
    p_record = function(nat, x, new) {
      lam <- exp(nat[["b0"]] + nat[["b1"]] * new$za + nat[["b2"]] * new$zb +
                   (if (ps) nat[["tau"]] * x else if (wt) x else 0))
      if (counts) -expm1(-nat[["phi"]] * log1p(lam / nat[["phi"]])) else -expm1(-lam)
    }
  )
}

build_beta <- function(X, ctl) {
  loc <- X$loc
  n <- loc$n_dates; x <- loc$n_detected
  lch <- lchoose(n, x)
  ab <- function(par) { m <- stats::plogis(par[[1]]); k <- exp(par[[2]]); c(alpha = m * k, beta = (1 - m) * k) }
  list(
    init = c(logit_mean = 0, log_conc = log(2)), sd = c(logit_mean = 0.1, log_conc = 0.1),
    nodes = gh_normal(1L),
    l0 = stats::dbinom(x, n, ctl$q, log = TRUE),
    link = function(par) {
      p <- ab(par)
      matrix(lch + lbeta(n - x + p[1], x + p[2]) - lbeta(p[1], p[2]), ncol = 1L)
    },
    conditional = function(A, x_mw) {
      a <- (n - x)[A]; b <- x[A]
      function(par) {      # prior (alpha + beta)^(-5/2), on (logit mean, log concentration)
        p <- ab(par); m <- stats::plogis(par[[1]])
        sum(lbeta(a + p[1], b + p[2])) - length(a) * lbeta(p[1], p[2]) - 0.5 * par[[2]] + log(m) + log1p(-m)
      }
    },
    natural = ab, mult = NULL, rate_base = NULL,
    # posterior mean of the pair's recording probability given its (n, x)
    p_record = function(nat, x_node, new) (new$x + nat[["beta"]]) / (new$n + nat[["alpha"]] + nat[["beta"]])
  )
}
