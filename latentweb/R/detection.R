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
#   rate(nat, x, new)  rate given a link on the rows of `new` (network, date,
#                  plant, za, zb), node value x (NULL without a rate)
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
  alloc <- allocation_of(det); dil <- alloc == "dilution"
  gh <- if (wt) list(x = log(seq_len(det$w_max)), w = rep(1, det$w_max)) else gh_normal(det$nodes)
  nm <- c("b0", "b1", "b2", if (dil) "g", if (ps) "log_tau", if (counts) "log_phi")
  # with metaweb weights the node is log w and enters the rate with slope one
  unpack <- function(par) list(b = par[1:3], g = if (dil) par[["g"]] else 1,
                               tau = if (ps) exp(par[["log_tau"]]) else if (wt) 1 else 0,
                               phi = if (counts) exp(par[["log_phi"]]) else NA_real_)
  row_ll <- function(lin, n, det, phi) {
    if (counts) count_loglik(lin, n, phi, lgamma(n + phi) - lgamma(phi)) else det_loglik(lin, det)
  }
  # log lambda without the pair strength, on the rows of `d` (za, zb and, with
  # an allocation, its site-dates `sdt`); `ctr` the centre of the dilution term
  offset <- allocation_offset(alloc)
  sdt_fit <- if (alloc != "none") site_dates(loc$network[dd$dyad], dd$date, loc$plant[dd$dyad])
  ctr <- if (dil) local({ b2_last <- NA_real_; m <- NA_real_
    function(b2) {      # mean log denominator over the fitted pair-dates, at b2
      if (!identical(b2, b2_last)) { m <<- mean(log_denominator(b2, dd$zb, sdt_fit)); b2_last <<- b2 }
      m
    }
  })
  lin_base <- function(b, g, d, sdt) {
    l <- b[[1]] + b[[2]] * d$za + b[[3]] * d$zb
    if (alloc == "none") l else l + offset(b[[3]], g, d$zb, sdt, if (dil) ctr(b[[3]]))
  }
  # the same on the fitted pair-dates, kept for the last (b2, g)
  fit_base <- local({ key_last <- NULL; off <- NULL
    function(b, g) {
      if (alloc == "none") return(b[[1]] + b[[2]] * dd$za + b[[3]] * dd$zb)
      k <- c(b[[3]], g)
      if (!identical(k, key_last)) {
        off <<- offset(b[[3]], g, dd$zb, sdt_fit, if (dil) ctr(b[[3]]))
        key_last <<- k
      }
      b[[1]] + b[[2]] * dd$za + b[[3]] * dd$zb + off
    }
  })
  sdt_new <- local({ last <- NULL; s <- NULL
    function(new) {     # site-dates of the rows of `new`, for the last `new` seen
      k <- list(new$network, new$date, new$plant)
      if (!identical(k, last)) { s <<- site_dates(new$network, new$date, new$plant); last <<- k }
      s
    }
  })
  rate <- function(nat, x, new) {
    b <- c(nat[["b0"]], nat[["b1"]], nat[["b2"]])
    exp(lin_base(b, if (dil) nat[["g"]] else 1, new, if (alloc != "none") sdt_new(new)) +
          (if (ps) nat[["tau"]] * x else if (wt) x else 0))
  }
  list(
    init = c(b0 = -2, b1 = 0.5, b2 = 0.5, g = 0.5, log_tau = 0, log_phi = 0)[nm],
    sd = c(b0 = 0.02, b1 = 0.02, b2 = 0.02, g = 0.02, log_tau = 0.02, log_phi = 0.05)[nm],
    nodes = gh,
    l0 = rowsum(if (counts) count_loglik_nolink(dd$n, lq) else ifelse(dd$det == 1L, lq, log1p(-exp(lq))),
                dd$dyad)[, 1],
    link = function(par) {
      p <- unpack(par)
      base <- fit_base(p$b, p$g)
      rowsum(do.call(cbind, lapply(gh$x, function(x) row_ll(base + p$tau * x, dd$n, dd$det, p$phi))), dd$dyad)
    },
    conditional = function(A, x_mw) {
      sel <- A[dd$dyad]
      za <- dd$za[sel]; zb <- dd$zb[sel]; n <- dd$n[sel]; dt <- dd$det[sel]
      xe <- x_mw[loc$mw[dd$dyad[sel]]]
      function(par) {
        p <- unpack(par)
        lb <- if (alloc == "none") p$b[1] + p$b[2] * za + p$b[3] * zb else fit_base(p$b, p$g)[sel]
        sum(row_ll(lb + p$tau * xe, n, dt, p$phi)) +
          sum(stats::dnorm(p$b, 0, ctl$prior_sd, log = TRUE)) +
          (if (dil) stats::dnorm(p$g, 0, ctl$prior_sd, log = TRUE) else 0) +
          (if (ps) stats::dnorm(p$tau, 0, ctl$prior_sd, log = TRUE) + par[["log_tau"]] else 0) +
          (if (counts) stats::dnorm(par[["log_phi"]], 0, ctl$prior_sd, log = TRUE) else 0)
      }
    },
    natural = function(par) {
      p <- unpack(par)
      c(b0 = p$b[[1]], b1 = p$b[[2]], b2 = p$b[[3]], if (dil) c(g = p$g), if (ps) c(tau = p$tau),
        if (counts) c(phi = p$phi))
    },
    mult = function(par) exp(unpack(par)$tau * gh$x),
    rate_base = function(par) {
      p <- unpack(par)
      rowsum(exp(fit_base(p$b, p$g)), dd$dyad)[, 1] / loc$n_dates
    },
    rate = rate,
    p_record = function(nat, x, new) {
      lam <- rate(nat, x, new)
      if (counts) -expm1(-nat[["phi"]] * log1p(lam / nat[["phi"]])) else -expm1(-lam)
    }
  )
}

# ---- Allocation of a pollinator's rate among the plants of a site-date ------
# Every plant of the network is available on every date, weighted by its
# activity: the share of plant i on site-date (k, t) is
#   s_kit = a_it^b2 / sum_i' a_i't^b2 = exp(b2 zb_it - D_kt(b2)),
# D_kt(b2) = log sum_i' exp(b2 zb_i't), the sum over the plants of network k.
# "share":    log lambda = b0 + b1 za + log s_kit (+ tau eta), so a pollinator's
#             rates over all the plants sum to exp(b0 + b1 za) (times the mean
#             of exp(tau eta), exp(tau^2 / 2), a priori), whatever the number of plants.
# "dilution": log lambda = b0 + b1 za + b2 zb - g (D_kt(b2) - mean D) (+ tau eta):
#             g = 0 is the rate without allocation, g = 1 the share (b0 shifted).
allocation_of <- function(det) if (is.null(det$allocation)) "none" else det$allocation

allocation_offset <- function(alloc) {
  switch(alloc,
         none = NULL,
         share = function(b2, g, zb, sdt, ctr) -log_denominator(b2, zb, sdt),
         dilution = function(b2, g, zb, sdt, ctr) -g * (log_denominator(b2, zb, sdt) - ctr))
}

# site-date of every row (kt) and the rows that hold each plant of a site-date
# once (u); rows of the same network, date and plant have the same activity
site_dates <- function(network, date, plant) {
  kd <- key(network, date)
  list(kt = match(kd, unique(kd)), u = which(!duplicated(key(kd, plant))))
}

# D_kt(b2) = log sum over the plants of the site-date of exp(b2 zb), on every row
log_denominator <- function(b2, zb, sdt) {
  y <- b2 * zb[sdt$u]; m <- max(y)
  unname(log(rowsum(exp(y - m), sdt$kt[sdt$u])[, 1]) + m)[sdt$kt]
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
    natural = ab, mult = NULL, rate_base = NULL, rate = NULL,
    # posterior mean of the pair's recording probability given its (n, x)
    p_record = function(nat, x_node, new) (new$x + nat[["beta"]]) / (new$n + nat[["alpha"]] + nat[["beta"]])
  )
}
