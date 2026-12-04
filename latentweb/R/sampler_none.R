# One chain of the sampler without a metaweb (`sharing = "none"`): every
# network has its own nested block model, and the networks share only the
# detection parameters. Per iteration:
#   a. latent links A_k | parameters, for every network: one log-likelihood
#      ratio per local pair, `sweeps` sweeps of the network's block model
#      (rgraphtool's llr_block_state(), a simple graph. The latent Poisson
#      state of the metaweb is not used here: with a measurement that only
#      says link or no link, the multiplicities of its links grow without
#      bound in networks of a few species);
#   b. detection parameters | A: one-at-a-time random-walk Metropolis.
# The block model is the whole prior of a link, so there is no co-occurrence
# term and no pair strength. Link probabilities are averages of the sampled
# links.
#
# The states of the networks live in `.pool`, in this process or, with
# `control$workers > 1`, spread over forked workers that keep them between
# iterations.
.pool <- new.env(parent = emptyenv())

# X_k: for each network of the group, its incidence matrix and the positions
# of its local pairs (plant varies fastest, as in latent_data())
pool_init <- function(nets, llr, seed, init_sweeps) {
  set.seed(seed)
  .pool$nets <- lapply(seq_along(nets), function(i) {
    inc <- nets[[i]]$inc
    P <- nrow(inc); B <- ncol(inc)
    dyads <- cbind(rep(seq_len(P), B), P + rep(seq_len(B), each = P))
    g <- rgraphtool::bipartite_graph(inc, weight_mode = "binary")
    st <- rgraphtool::llr_block_state(g, dyads, llr[[i]], llr_default = 0, type = "type", nested = TRUE)
    st <- rgraphtool::reconstruct_network(st, nsamples = 1L, burnin = init_sweeps, thin = 1L)$state
    list(state = st, P = P, B = B)
  })
  TRUE
}

# new measurement, `sweeps` sweeps, and the links of every local pair
pool_step <- function(llr, sweeps) {
  lapply(seq_along(.pool$nets), function(i) {
    w <- .pool$nets[[i]]
    st <- rgraphtool::set_dyad_llr(w$state, llr[[i]])
    st <- rgraphtool::reconstruct_network(st, nsamples = 1L, burnin = 0L, thin = sweeps,
                                          init_sbm = FALSE)$state
    .pool$nets[[i]]$state <- st
    le <- st$latent_edges[st$latent_weights > 0L, , drop = FALSE]
    A <- logical(w$P * w$B)
    A[(pmax(le[, 1L], le[, 2L]) - w$P - 1L) * w$P + pmin(le[, 1L], le[, 2L])] <- TRUE
    A
  })
}

run_chain_none <- function(chain, X, model, ctl) {
  t0 <- Sys.time()
  set.seed(ctl$seed + chain)
  loc <- X$loc; K <- X$K; n_loc <- nrow(loc)
  det <- build_detection(model$detection, X, ctl)
  if (length(det$nodes$x) > 1L) stop("pair strengths and metaweb weights need `sharing = \"metaweb\"`")
  x0 <- numeric(nrow(X$cp))                      # no pair strength: every node is 0
  rows <- split(seq_len(n_loc), loc$k)           # local pairs of each network
  nets <- lapply(rows, function(r) {
    pl <- unique(loc$plant[r]); be <- unique(loc$pollinator[r])
    inc <- matrix(as.numeric(loc$n_detected[r] > 0), length(pl), length(be), dimnames = list(pl, be))
    list(inc = inc)
  })
  llr_of <- function(par) drop(det$link(par)) - det$l0

  # big networks first, dealt round-robin over the workers
  nw <- max(1L, min(as.integer(ctl$workers), K))
  grp <- split(order(-lengths(rows)), rep_len(seq_len(nw), K))
  cl <- NULL
  if (nw > 1L) {
    cl <- parallel::makeForkCluster(nw)
    on.exit(parallel::stopCluster(cl), add = TRUE)
  }
  each_group <- function(fun, llr, ...) {
    args <- lapply(grp, function(g) lapply(rows[g], function(r) llr[r]))
    if (is.null(cl)) list(fun(args[[1L]], ...)) else parallel::clusterMap(cl, fun, args, MoreArgs = list(...))
  }

  par <- det$init; npar <- length(par)
  sd <- det$sd; acc <- 0 * sd; n_acc <- 0L
  llr <- llr_of(par)
  if (is.null(cl)) pool_init(nets[grp[[1L]]], lapply(rows[grp[[1L]]], function(r) llr[r]),
                             ctl$seed + 1000L * chain + 1L, ctl$init_sweeps) else
    parallel::clusterMap(cl, pool_init, lapply(grp, function(g) nets[g]),
                         lapply(grp, function(g) lapply(rows[g], function(r) llr[r])),
                         ctl$seed + 1000L * chain + seq_len(nw), MoreArgs = list(init_sweeps = ctl$init_sweeps))
  pos <- unlist(lapply(grp, function(g) unlist(rows[g], use.names = FALSE)), use.names = FALSE)

  n_iter <- ctl$warmup + ctl$iter
  nat <- det$natural(par)
  cols <- c(names(nat), "local_links")
  trace <- matrix(NA_real_, n_iter, length(cols), dimnames = list(NULL, cols))
  sum_A <- numeric(n_loc); n_rec <- 0L
  n_store <- if (ctl$store_every > 0L) ctl$iter %/% ctl$store_every else 0L
  store <- list(pA = matrix(NA_real_, n_loc, n_store), node = NULL,
                nat = matrix(NA_real_, n_store, length(nat), dimnames = list(NULL, names(nat))), i = 0L)

  for (it in seq_len(n_iter)) {
    record <- it > ctl$warmup

    # a. latent links of every network
    A <- logical(n_loc)
    A[pos] <- unlist(each_group(pool_step, llr_of(par), sweeps = ctl$sweeps), use.names = FALSE)

    # b. detection
    lpf <- det$conditional(A, x0)
    lp <- lpf(par); a_det <- numeric(npar)
    for (r in seq_len(ctl$h_steps)) for (p in seq_len(npar)) {
      p1 <- par; p1[p] <- p1[p] + stats::rnorm(1, 0, sd[p])
      lp1 <- lpf(p1)
      if (log(stats::runif(1)) < lp1 - lp) { par <- p1; lp <- lp1; a_det[p] <- a_det[p] + 1 }
    }
    acc <- acc + a_det / ctl$h_steps; n_acc <- n_acc + 1L
    if (!record && it %% ctl$adapt_every == 0L) {
      sd <- sd * exp(acc / n_acc - 0.35)
      acc[] <- 0; n_acc <- 0L
    }

    nat <- det$natural(par)
    trace[it, ] <- c(nat, sum(A))
    if (record) {
      sum_A <- sum_A + A; n_rec <- n_rec + 1L
      if (n_store > 0L && (it - ctl$warmup) %% ctl$store_every == 0L) {
        store$i <- store$i + 1L
        store$pA[, store$i] <- A; store$nat[store$i, ] <- nat
      }
    }
    if (ctl$refresh > 0L && it %% ctl$refresh == 0L) {
      message(sprintf("chain %d iter %d/%d: %s | local %d (%.1f min)", chain, it, n_iter,
                      paste(sprintf("%s=%.2f", names(nat), nat), collapse = " "), sum(A),
                      as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    }
  }
  list(chain = chain, trace = trace, prob_local = sum_A / n_rec, store = store, sd = sd,
       minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
}
