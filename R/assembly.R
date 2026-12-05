# The assembly analyses of Palumbo Gaiarsa et al. 2025 (Ecology, e70119) on
# the recorded networks and on posterior draws of the weighted latent
# networks of models 4 and 6.
#
# The paper compares pairs of site-years and asks how their dissimilarity
# changes with time: within a site (pairs of years of the same site, against
# the years between them, by status) and between treatments (assembling
# against mature or unrestored site-years of the same year, against the year
# of assembly, 2006 = 1). Its three dissimilarities, and what stands for them
# here:
#   composition  Chao index (vegan) of the bee abundances: specimens per year
#                within a site, mean specimens per date between treatments.
#                Recorded: Chao of the specimens per site-year in both cases
#                (the baseline; the paper's published slopes are reproduced
#                with counts, not with means per date, and Chao's correction
#                needs integer counts) and Bray-Curtis of the
#                specimens per date. Latent: Bray-Curtis of each bee's
#                expected specimens per date, sum_i E[A lambda_ij]. (Chao's
#                unseen-species correction needs integer counts.)
#   structure    the cost of aligning the two networks (muritz, Bramon Mora et
#                al. 2018) on species roles, the roles being weighted motif
#                profiles (pymfinder). Here: roles are bmotif node positions
#                (motifs of up to 5 nodes, weighted by the mean link weight
#                of each motif, normalised within each motif size), the
#                dissimilarity of two species is (1 - r) / 2, r the Pearson
#                correlation of [own role, strength-weighted mean role of the
#                partners], and the alignment is the optimal one-to-one
#                assignment of plants to plants and bees to bees (Hungarian
#                algorithm, clue) instead of muritz's simulated annealing; the
#                cost is the mean over the aligned pairs. Recorded: the
#                recorded links weighted by specimens per date. Latent: motifs
#                need a binary network, and the latent one is decided by the
#                prior, so the topology is a network realised at common effort
#                (m = 3 dates drawn from the site-year's own, R/realised_links.R;
#                links drawn from the posterior, then records per date) and the
#                weights are the latent rates lambda (mean over dates) of its links.
#                This is not muritz: on the recorded networks it does not give
#                the paper's direction of effect (assembling-mature +0.29
#                against the published -0.17), and its costs (0.05 to 0.3) are
#                well below the paper's (0.25 to 0.75). Read it as a different
#                metric of structure, not a reproduction.
#   roles        for the 15 bees the paper follows, (1 - r) / 2 between the own
#                role of the same bee in the two site-years (no partner term,
#                no network-state element).
# Added, not in the paper:
#   interactions Bray-Curtis between the two networks' pair weights (pairs of
#                species, absent pairs 0): recorded specimens per date, latent
#                E[A lambda]. A weighted network dissimilarity that needs no
#                binary network.
#   network level  per site-year: realised connectance at m = 3 dates
#                (expected, R/realised_links.R), interaction evenness (Shannon
#                evenness of the pair weights over all plant x bee pairs) and
#                weighted connectance (linkage density LD_q of Bersier et al.
#                2002 over the number of species), against status and, in
#                assembling sites, years since planting (lmer, site random effect).
#
# Latent weights: per draw E[A lambda_bar | draw] = pA * lambda_bar, pA the
# draw's link probability and lambda_bar the model's rate given a link
# averaged over the site-year's dates (latentweb::posterior_draws()). This is
# the posterior of the expected rate given the draw's metaweb, pair strength
# and parameters; drawing A as well would add the prior noise of weak links
# to every pair while changing the weighted metrics little (a weak link has a
# small rate either way).
#
# Mixed models, as in the paper's brms code (bernibra/ecology-species-
# composition): dissimilarity rescaled into (0, 1) as (y (n - 1) + 0.5) / n,
# x standardised, beta GLMM y ~ 0 + group + x:group with (1 | site) within
# sites and (1 | site A) + (1 | site B) between treatments, plus (1 | bee)
# for roles; fitted by maximum likelihood with glmmTMB instead of brms. For
# the latent networks the model is fitted to every posterior draw: "network"
# intervals are the quantiles of the draw estimates, "total" intervals those
# of draw estimate + its standard error x N(0, 1) (the posterior of the
# networks and the GLMM's own error together).
#
#   Rscript R/assembly.R [draws] [workers] [models]
#
# draws: posterior draws per model (default 200, thinned evenly from the
# stored ones); workers: forked processes (default 6); models: default
# "model_4,model_6". Needs vegan, lme4, glmmTMB, clue and bmotif (bmotif is
# archived on CRAN: install bmotif_2.0.2 from the archive).
# Output: data/assembly/ (slopes.csv: every slope per draw; summary.csv: the
# slopes summarised; network_level.csv: per site-year metrics, recorded and
# posterior mean / 90% interval; pairs.csv: the dissimilarity of every pair of
# site-years, recorded and posterior means; roles.csv: the same for the focal
# bees) and figures/assembly.pdf (forest plot of the slopes, dissimilarities
# within sites and between treatments, network-level metrics). About 4 min
# with 200 draws per model on 6 cores.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(latentweb)
  library(parallel)
})
for (p in c("vegan", "lme4", "glmmTMB", "clue", "bmotif"))
  if (!requireNamespace(p, quietly = TRUE)) stop("package ", p, " is needed")
source("R/results.R")
source("R/network_plots.R")
theme_set(theme_report())
pal_status <- c(assembling = "#257de0", mature = "#f47230", unrestored = "#00b894")
pal_source <- c(recorded = "#666666", model_4 = "#8c5a2b", model_6 = "#257de0")

args <- commandArgs(trailingOnly = TRUE)
n_draws <- if (length(args) >= 1) as.integer(args[1]) else 200L
workers <- if (length(args) >= 2) as.integer(args[2]) else 6L
models <- if (length(args) >= 3) strsplit(args[3], ",")[[1]] else c("model_4", "model_6")
out_dir <- "data/assembly"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
m_ref <- 3L
set.seed(20261205)
t_start <- Sys.time()

focal_bees <- c("Melissodes lupina", "Melissodes agilis", "Megachile onobrychidis", "Megachile gentilis",
                "Megachile apicalis", "Lasioglossum (Dialictus) tegulare group",
                "Lasioglossum (Dialictus) incompletum", "Lasioglossum (Dialictus) diversopunctatum",
                "Hylaeus mesillae", "Halictus tripartitus", "Halictus ligatus", "Diadasia enavata",
                "Ceratina acantha", "Bombus vosnesenskii", "Anthophora urbana")
published <- data.frame(   # the paper's estimates (Results), slope per SD of x, logit scale
  family = c("composition", "composition", "structure"), scale = c("within", "between", "between"),
  group = c("mature", "assembling-mature", "assembling-mature"), est = c(0.36, -0.21, -0.17),
  se = c(0.18, 0.10, 0.08))

# ---- the data: pairs, dates, site-years -----------------------------------
fit0 <- readRDS(file.path(model_dir(models[1]), "chain_1.rds"))
X <- fit0$data; loc <- X$loc; dd <- X$dd; q <- fit0$control$q
rm(fit0)
np <- nrow(loc); K <- X$K
sy <- site_years()
stopifnot(identical(sy$site_year, X$networks))
sy$x_year <- sy$year - 2005L        # the paper's "years post-restoration" axis
pair_key <- paste(loc$plant, loc$pollinator, sep = " | ")
rows_k <- split(seq_len(np), loc$k)
T_k <- as.integer(tapply(dd$date, loc$k[dd$dyad], function(x) length(unique(x))))
slot <- ave(seq_len(nrow(dd)), loc$k[dd$dyad], FUN = function(i) match(dd$date[i], sort(unique(dd$date[i]))))
dd_k <- loc$k[dd$dyad]

# pairs of site-years compared
cmb <- t(combn(K, 2))
pairs_all <- data.frame(a = cmb[, 1], b = cmb[, 2])
within <- pairs_all |>
  filter(sy$site[a] == sy$site[b]) |>
  mutate(group = sy$status[a], site = sy$site[a], x_raw = abs(sy$year[a] - sy$year[b]))
between <- pairs_all |>
  filter(sy$year[a] == sy$year[b], sy$status[a] != sy$status[b],
         sy$status[a] == "assembling" | sy$status[b] == "assembling") |>
  mutate(asm = ifelse(sy$status[a] == "assembling", a, b), oth = ifelse(sy$status[a] == "assembling", b, a),
         a = asm, b = oth, group = paste0("assembling-", sy$status[oth]),
         siteA = sy$site[a], siteB = sy$site[b], x_raw = sy$x_year[a]) |>
  select(a, b, group, siteA, siteB, x_raw)
stopifnot(all(sy$status[within$a] == sy$status[within$b]))

# ---- dissimilarities ---------------------------------------------------------
bray <- function(x, y) {      # x, y named vectors
  u <- union(names(x), names(y))
  xx <- x[u]; yy <- y[u]; xx[is.na(xx)] <- 0; yy[is.na(yy)] <- 0
  sum(abs(xx - yy)) / sum(xx + yy)
}
chao <- function(x, y) {
  u <- union(names(x), names(y))
  xx <- x[u]; yy <- y[u]; xx[is.na(xx)] <- 0; yy[is.na(yy)] <- 0
  suppressWarnings(as.numeric(vegan::vegdist(rbind(xx, yy), method = "chao")))
}
pairwise <- function(P, vec, f) mapply(function(a, b) f(vec[[a]], vec[[b]]), P$a, P$b)

# weighted motif roles: plants are the rows, bees the columns. Positions of the
# other level and the 2-node position (always 1 after normalisation) are dropped.
pos_plant <- paste0("np", c(4, 6, 8, 11, 12, 14, 16, 18, 21, 22, 24, 25, 28, 29, 31, 34, 35, 38, 41, 42, 44, 46))
pos_bee <- paste0("np", c(3, 5, 7, 9, 10, 13, 15, 17, 19, 20, 23, 26, 27, 30, 32, 33, 36, 37, 39, 40, 43, 45))
roles_of <- function(M) {     # M: weights on the links of a binary network, plants x bees
  M <- M[rowSums(M) > 0, colSums(M) > 0, drop = FALSE]
  if (nrow(M) < 2 || ncol(M) < 2) return(NULL)
  r <- bmotif::node_positions(M, six_node = FALSE, level = "all", weights_method = "mean_motifweights",
                              weights_combine = "sum", normalisation = "sizeclass_NAzero")
  rp <- as.matrix(r[seq_len(nrow(M)), pos_plant, drop = FALSE])
  rb <- as.matrix(r[nrow(M) + seq_len(ncol(M)), pos_bee, drop = FALSE])
  rownames(rp) <- rownames(M); rownames(rb) <- colnames(M)
  # partners' roles, weighted by the link weights
  np_ <- (M / rowSums(M)) %*% rb; nb_ <- t(M / rep(colSums(M), each = nrow(M))) %*% rp
  list(plant = cbind(rp, np_), bee = cbind(rb, nb_), bee_own = rb)
}
cordis <- function(A, B) {    # (1 - r) / 2 between the rows of A and of B; 0.5 where r is undefined
  r <- suppressWarnings(cor(t(A), t(B)))
  r[is.na(r)] <- 0
  (1 - r) / 2
}
align_cost <- function(ra, rb) {
  if (is.null(ra) || is.null(rb)) return(NA_real_)
  side <- function(A, B) {
    C <- cordis(A, B)
    if (nrow(C) > ncol(C)) C <- t(C)
    a <- clue::solve_LSAP(C)
    C[cbind(seq_len(nrow(C)), as.integer(a))]
  }
  mean(c(side(ra$plant, rb$plant), side(ra$bee, rb$bee)))
}
role_pairs <- function(P, roles) {   # one row per focal bee present in both site-years
  out <- lapply(seq_len(nrow(P)), function(r) {
    ra <- roles[[P$a[r]]]; rb <- roles[[P$b[r]]]
    if (is.null(ra) || is.null(rb)) return(NULL)
    b <- intersect(intersect(rownames(ra$bee_own), rownames(rb$bee_own)), focal_bees)
    if (!length(b)) return(NULL)
    d <- vapply(b, function(s) cordis(ra$bee_own[s, , drop = FALSE], rb$bee_own[s, , drop = FALSE])[1, 1], 0)
    data.frame(P[rep(r, length(b)), ], bee = b, y = unname(d), row.names = NULL)
  })
  do.call(rbind, out)
}

# matrices of a site-year from per-pair values
as_mat <- function(k, v) {
  i <- rows_k[[k]]
  pl <- unique(loc$plant[i]); be <- unique(loc$pollinator[i])
  M <- matrix(0, length(pl), length(be), dimnames = list(pl, be))
  M[cbind(match(loc$plant[i], pl), match(loc$pollinator[i], be))] <- v[i]
  M
}

# network-level metrics of a weighted matrix (all plant x bee pairs)
evenness <- function(M) { p <- M[M > 0] / sum(M); -sum(p * log(p)) / log(length(M)) }
wconn <- function(M) {
  tot <- sum(M)
  eff <- function(W) apply(W, 1, function(w) { p <- w[w > 0] / sum(w); exp(-sum(p * log(p))) })
  ld <- 0.5 * (sum(rowSums(M) / tot * eff(M)) + sum(colSums(M) / tot * eff(t(M))))
  ld / sum(dim(M))
}

# every dissimilarity and network-level metric of one set of networks
# w: per pair weight (specimens or E[A lambda] per date); bee_count: per
# site-year named bee abundances for Chao (NULL: skipped); motif_w: per pair
# weight on the links of the binary network for motifs (0 off it); conn: per
# site-year connectance at common effort (NULL: skipped)
all_metrics <- function(w, motif_w, bee_count = NULL, conn = NULL) {
  bee_w <- lapply(rows_k, function(i) { v <- rowsum(w[i], loc$pollinator[i])[, 1]; v })
  pair_w <- lapply(rows_k, function(i) setNames(w[i], pair_key[i]))
  roles <- lapply(seq_len(K), function(k) tryCatch(roles_of(as_mat(k, motif_w)), error = function(e) NULL))
  dis <- list(
    composition_bc = list(within = pairwise(within, bee_w, bray), between = pairwise(between, bee_w, bray)),
    interactions = list(within = pairwise(within, pair_w, bray), between = pairwise(between, pair_w, bray)),
    structure = list(within = mapply(function(a, b) align_cost(roles[[a]], roles[[b]]), within$a, within$b),
                     between = mapply(function(a, b) align_cost(roles[[a]], roles[[b]]), between$a, between$b)))
  if (!is.null(bee_count))
    dis$composition <- list(within = pairwise(within, bee_count, chao), between = pairwise(between, bee_count, chao))
  mats <- lapply(seq_len(K), as_mat, v = w)
  netlev <- data.frame(k = seq_len(K), evenness = sapply(mats, evenness), wconn = sapply(mats, wconn))
  if (!is.null(conn)) netlev$conn_m3 <- conn
  list(dis = dis, roles = list(within = role_pairs(within, roles), between = role_pairs(between, roles)),
       netlev = netlev)
}

# ---- mixed models ----------------------------------------------------------
sv <- function(y) { n <- length(y); (y * (n - 1) + 0.5) / n }
fit_beta <- function(dat, re) {
  dat <- dat[is.finite(dat$y), ]
  dat$y <- sv(pmin(pmax(dat$y, 0), 1))
  dat$x <- as.numeric(scale(dat$x_raw))
  f <- as.formula(paste("y ~ 0 + group + x:group +", re))
  m <- tryCatch(suppressWarnings(glmmTMB::glmmTMB(f, data = dat, family = glmmTMB::beta_family(),
                                                  control = glmmTMB::glmmTMBControl(parallel = 1))),
                error = function(e) NULL)
  if (is.null(m)) return(NULL)
  cf <- summary(m)$coefficients$cond
  s <- cf[grepl(":x$", rownames(cf)), , drop = FALSE]
  data.frame(group = sub("^group", "", sub(":x$", "", rownames(s))), est = s[, 1], se = s[, 2],
             n = nrow(dat), row.names = NULL)
}
fit_all <- function(m) {
  out <- list()
  for (fam in names(m$dis)) {
    d_w <- within; d_w$y <- m$dis[[fam]]$within
    d_b <- between; d_b$y <- m$dis[[fam]]$between
    out[[length(out) + 1]] <- cbind(family = fam, scale = "within", fit_beta(d_w, "(1 | site)"))
    out[[length(out) + 1]] <- cbind(family = fam, scale = "between", fit_beta(d_b, "(1 | siteA) + (1 | siteB)"))
  }
  rw <- m$roles$within; rb <- m$roles$between
  if (!is.null(rw)) out[[length(out) + 1]] <- cbind(family = "roles", scale = "within", fit_beta(rw, "(1 | site) + (1 | bee)"))
  if (!is.null(rb)) out[[length(out) + 1]] <- cbind(family = "roles", scale = "between",
                                                    fit_beta(rb, "(1 | siteA) + (1 | siteB) + (1 | bee)"))
  # network level
  nl <- cbind(sy[, c("site", "status", "ypr")], m$netlev)
  nl$status <- factor(nl$status, levels = c("mature", "assembling", "unrestored"))
  for (v in setdiff(names(m$netlev), "k")) {
    nl$v <- nl[[v]]
    a <- suppressMessages(lme4::lmer(v ~ status + (1 | site), data = nl, REML = TRUE))
    cf <- summary(a)$coefficients
    asm <- nl[nl$status == "assembling" & !is.na(nl$ypr), ]
    b <- suppressMessages(lme4::lmer(v ~ ypr + (1 | site), data = asm, REML = TRUE))
    cb <- summary(b)$coefficients
    out[[length(out) + 1]] <- data.frame(
      family = paste0("network_", v), scale = c("status", "status", "status", "ypr (assembling)"),
      group = c("mature (mean)", "assembling - mature", "unrestored - mature", "ypr"),
      est = c(cf[, 1], cb["ypr", 1]), se = c(cf[, 2], cb["ypr", 2]),
      n = c(rep(nrow(nl), 3), nrow(asm)), row.names = NULL)
  }
  do.call(rbind, out)
}

# ---- recorded networks: the baseline ----------------------------------------
spec_pair <- rowsum(dd$n, dd$dyad)[, 1]
w_rec <- spec_pair / loc$n_dates                              # specimens per date
bee_count <- lapply(rows_k, function(i) rowsum(spec_pair[i], loc$pollinator[i])[, 1])
conn_rec <- tabulate(loc$k[loc$n_detected > 0], K) / tabulate(loc$k, K)
rec <- all_metrics(w_rec, motif_w = w_rec * (loc$n_detected > 0), bee_count = bee_count, conn = conn_rec)
slopes_rec <- cbind(source = "recorded", draw = 0L, fit_all(rec))
message(sprintf("recorded networks done (%.1f min)", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))

# ---- latent networks, per posterior draw ----------------------------------
p_det <- function(lam, par, counts) if (counts) -expm1(-par[["phi"]] * log1p(lam / par[["phi"]])) else -expm1(-lam)
inc3 <- lapply(seq_len(6), function(T) if (T >= m_ref) {
  cb <- utils::combn(T, m_ref); M <- matrix(0, T, ncol(cb))
  M[cbind(as.vector(cb), rep(seq_len(ncol(cb)), each = m_ref))] <- 1; M
})
latent_draw <- function(d, counts) {
  pA <- d$p_link
  dt <- p_det(d$rate, d$par, counts)
  lam_bar <- rowsum(d$rate, dd$dyad)[, 1] / loc$n_dates
  w <- pA * lam_bar
  # expected realised links at m = 3 (as R/realised_links.R)
  L <- matrix(0, np, 6); L[cbind(dd$dyad, slot)] <- log1p(-dt)
  S <- matrix(0, np, 6); S[cbind(dd$dyad, slot)] <- 1 - dt
  Tp <- T_k[loc$k]; none <- numeric(np)
  for (T in unique(Tp)) {
    i <- which(Tp == T)
    none[i] <- if (T >= m_ref) rowMeans(exp(L[i, seq_len(T), drop = FALSE] %*% inc3[[T]]))
               else exp(rowSums(L[i, , drop = FALSE])) * (rowSums(S[i, , drop = FALSE]) / T)^(m_ref - T)
  }
  e3 <- pA * (1 - none) + (1 - pA) * (1 - (1 - q)^m_ref)
  conn <- rowsum(e3, loc$k)[, 1] / tabulate(loc$k, K)
  # a realised network at m = 3: dates drawn from the site-year's own (all of
  # them plus draws with replacement if fewer), links from pA, records per date
  mult <- numeric(nrow(dd))
  for (k in seq_len(K)) {
    s <- if (T_k[k] >= m_ref) sample(T_k[k], m_ref) else c(seq_len(T_k[k]), sample(T_k[k], m_ref - T_k[k], TRUE))
    r <- which(dd_k == k); mult[r] <- tabulate(s, T_k[k])[slot[r]]
  }
  p_none <- exp(rowsum(mult * log1p(-dt), dd$dyad)[, 1])
  A <- runif(np) < pA
  real <- runif(np) < ifelse(A, 1 - p_none, 1 - (1 - q)^m_ref)
  all_metrics(w, motif_w = lam_bar * real, conn = conn)
}

slopes_lat <- list(); means_lat <- list(); roles_lat <- list(); netlev_lat <- list()
for (name in models) {
  t0 <- Sys.time()
  files <- sort(list.files(model_dir(name), "^chain_[0-9]+\\.rds$", full.names = TRUE))
  fit <- do.call(c, lapply(files, readRDS))
  counts <- isTRUE(fit$model$detection$counts)
  ns <- vapply(fit$chains, function(ch) ch$store$i, 0L)
  all_d <- data.frame(chain = rep(seq_along(ns), ns), j = sequence(ns))
  pick <- all_d[round(seq(1, nrow(all_d), length.out = min(n_draws, nrow(all_d)))), ]
  dr <- posterior_draws(fit, pick$chain, pick$j, FUN = function(d) d[c("par", "p_link", "rate")])
  rm(fit); invisible(gc())
  seeds <- sample.int(.Machine$integer.max, length(dr))
  res <- mclapply(seq_along(dr), function(i) {
    set.seed(seeds[i])
    m <- latent_draw(dr[[i]], counts)
    list(slopes = cbind(source = name, draw = i, fit_all(m)), dis = m$dis, roles = m$roles, netlev = m$netlev)
  }, mc.cores = workers, mc.preschedule = FALSE)
  bad <- vapply(res, inherits, TRUE, "try-error")
  if (any(bad)) stop(name, ": ", sum(bad), " draws failed, e.g. ", res[[which(bad)[1]]])
  slopes_lat[[name]] <- do.call(rbind, lapply(res, `[[`, "slopes"))
  # posterior means of the dissimilarity of every pair
  means_lat[[name]] <- lapply(names(res[[1]]$dis), function(fam) lapply(c(within = "within", between = "between"),
    function(s) rowMeans(sapply(res, function(r) r$dis[[fam]][[s]]), na.rm = TRUE)))
  names(means_lat[[name]]) <- names(res[[1]]$dis)
  roles_lat[[name]] <- lapply(c(within = "within", between = "between"), function(s) {
    do.call(rbind, lapply(res, function(r) r$roles[[s]])) |>
      group_by(a, b, bee) |> summarise(y = mean(y), n_draws = n(), .groups = "drop")
  })
  netlev_lat[[name]] <- do.call(rbind, lapply(seq_along(res), function(i) cbind(draw = i, res[[i]]$netlev)))
  message(sprintf("%s: %d draws done (%.1f min)", name, length(dr), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

# ---- tables ------------------------------------------------------------------
slopes <- rbind(slopes_rec, do.call(rbind, slopes_lat))
rownames(slopes) <- NULL
write.csv(slopes, file.path(out_dir, "slopes.csv"), row.names = FALSE)
summ <- slopes |>
  group_by(source, family, scale, group) |>
  summarise(n_draws = n(), n_obs = median(n), estimate = median(est),
            net_lo = quantile(est, 0.025), net_hi = quantile(est, 0.975),
            se = median(se),
            lo = if (n() > 1) quantile(est + se * rnorm(n() * 20), 0.025) else est - 1.96 * se,
            hi = if (n() > 1) quantile(est + se * rnorm(n() * 20), 0.975) else est + 1.96 * se,
            p_pos = if (n() > 1) mean(est + se * rnorm(n() * 20) > 0) else pnorm(est / se),
            .groups = "drop") |>
  arrange(family, scale, group, source)
write.csv(summ, file.path(out_dir, "summary.csv"), row.names = FALSE)

# dissimilarity of every pair: recorded and the posterior means
pair_table <- function(fam) {
  w <- within |> mutate(scale = "within", recorded = rec$dis[[fam]]$within)
  b <- between |> rename(site = siteA) |> select(-siteB) |> mutate(scale = "between", recorded = rec$dis[[fam]]$between)
  for (nm in models) { w[[nm]] <- means_lat[[nm]][[fam]]$within; b[[nm]] <- means_lat[[nm]][[fam]]$between }
  rbind(w, b) |> mutate(site_year_a = sy$site_year[a], site_year_b = sy$site_year[b], family = fam)
}
fams <- c("composition_bc", "interactions", "structure")
pairs_out <- do.call(rbind, lapply(fams, pair_table))
pairs_out <- rbind(pairs_out,
  rbind(within |> mutate(scale = "within", recorded = rec$dis$composition$within),
        between |> rename(site = siteA) |> select(-siteB) |> mutate(scale = "between", recorded = rec$dis$composition$between)) |>
    mutate(site_year_a = sy$site_year[a], site_year_b = sy$site_year[b], family = "composition") |>
    (\(d) { for (nm in models) d[[nm]] <- NA_real_; d })())
write.csv(pairs_out, file.path(out_dir, "pairs.csv"), row.names = FALSE)
roles_out <- bind_rows(
  bind_rows(rec$roles$within |> mutate(scale = "within"), rec$roles$between |> mutate(scale = "between")) |>
    mutate(source = "recorded"),
  bind_rows(lapply(models, function(nm) bind_rows(roles_lat[[nm]]$within |> mutate(scale = "within"),
                                                  roles_lat[[nm]]$between |> mutate(scale = "between")) |>
                     mutate(source = nm)))) |>
  mutate(site_year_a = sy$site_year[a], site_year_b = sy$site_year[b])
write.csv(roles_out, file.path(out_dir, "roles.csv"), row.names = FALSE)
nl_out <- bind_rows(cbind(source = "recorded", draw = 0L, rec$netlev),
                    bind_rows(lapply(models, function(nm) cbind(source = nm, netlev_lat[[nm]])))) |>
  group_by(source, k) |>
  summarise(across(c(evenness, wconn, conn_m3), list(mean = mean, lo = ~ quantile(.x, 0.05), hi = ~ quantile(.x, 0.95))),
            .groups = "drop") |>
  mutate(site_year = sy$site_year[k], status = sy$status[k], ypr = sy$ypr[k], site = sy$site[k])
write.csv(nl_out, file.path(out_dir, "network_level.csv"), row.names = FALSE)

# ---- figures -----------------------------------------------------------------
fam_lab <- c(composition = "Composition (Chao)", composition_bc = "Composition (Bray-Curtis)",
             interactions = "Interactions (Bray-Curtis)", structure = "Structure (alignment)",
             roles = "Species roles")
paper_fams <- c("composition", "composition_bc", "interactions", "structure", "roles")
fp <- summ |>
  filter(family %in% paper_fams) |>
  mutate(family = factor(fam_lab[family], levels = fam_lab),
         scale = factor(scale, levels = c("within", "between"),
                        labels = c("Within sites: slope on years between surveys",
                                   "Between treatments: slope on year of assembly")),
         source = factor(source, levels = names(pal_source)))
pub <- published |> mutate(family = factor(fam_lab[family], levels = fam_lab),
                           scale = factor(scale, levels = c("within", "between"), labels = levels(fp$scale)))
p_forest <- ggplot(fp, aes(estimate, group, colour = source)) +
  geom_vline(xintercept = 0, colour = ink_2, linewidth = 0.3) +
  geom_linerange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), linewidth = 0.4) +
  geom_linerange(aes(xmin = net_lo, xmax = net_hi), position = position_dodge(width = 0.6), linewidth = 1.3) +
  geom_point(position = position_dodge(width = 0.6), size = 1.6) +
  geom_point(data = pub, aes(est, group), inherit.aes = FALSE, shape = 4, size = 2.4, colour = ink) +
  facet_grid(family ~ scale, scales = "free_y", space = "free_y") +
  scale_colour_manual(values = pal_source,
                      labels = c(recorded = "recorded networks", model_4 = "model 4, latent", model_6 = "model 6, latent")) +
  labs(x = "Slope (beta GLMM, logit scale, per SD of x)", y = NULL,
       title = "The paper's dissimilarity analyses on the recorded and the latent networks",
       subtitle = paste0("Point: estimate (latent: median over posterior draws). Thick bar: 95% interval over the draws ",
                         "(latent networks only).\nThin bar: 95% interval with the GLMM's error. ×: the paper's published estimate."),
       caption = paste0("Composition (Chao) only on the recorded networks. Structure and roles of the latent networks: ",
                        "networks realised at m = 3 dates, weighted by the latent rates.")) +
  theme(strip.text.y = element_text(angle = 0), plot.caption = element_text(colour = ink_2, hjust = 0))

# dissimilarity against x, recorded and posterior means
pl_long <- pairs_out |>
  tidyr::pivot_longer(c("recorded", all_of(models)), names_to = "source", values_to = "y") |>
  filter(!is.na(y)) |>
  mutate(family = factor(fam_lab[family], levels = fam_lab), source = factor(source, levels = names(pal_source)))
p_pairs <- function(s, xl) {
  ggplot(filter(pl_long, scale == s), aes(x_raw, y, colour = group)) +
    geom_jitter(width = 0.15, height = 0, size = 0.7, alpha = 0.35, stroke = 0) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.8) +
    facet_grid(source ~ family) +
    scale_colour_manual(values = c(pal_status, `assembling-mature` = pal_status[["mature"]],
                                   `assembling-unrestored` = pal_status[["unrestored"]])) +
    labs(x = xl, y = "Dissimilarity", subtitle = "Lines: least squares, a guide only (the tests are the GLMMs).")
}
p_within <- p_pairs("within", "Years between surveys") + labs(title = "Within sites: pairs of years of the same site")
p_between <- p_pairs("between", "Year of assembly (2006 = 1)") +
  labs(title = "Between treatments: assembling against mature or unrestored site-years of the same year")

nl_long <- nl_out |>
  tidyr::pivot_longer(matches("_(mean|lo|hi)$"), names_to = c("metric", ".value"), names_pattern = "(.*)_(mean|lo|hi)") |>
  mutate(metric = factor(metric, levels = c("conn_m3", "evenness", "wconn"),
                         labels = c("Realised connectance, m = 3 (recorded: own effort)", "Interaction evenness",
                                    "Weighted connectance")),
         source = factor(source, levels = names(pal_source)))
p_nl <- ggplot(filter(nl_long, status == "assembling", !is.na(ypr)), aes(ypr, mean, colour = source)) +
  geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.4, position = position_dodge(width = 0.5)) +
  geom_point(size = 1, position = position_dodge(width = 0.5)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.7) +
  facet_wrap(~ metric, scales = "free_y") +
  scale_colour_manual(values = pal_source) +
  labs(x = "Years since planting", y = NULL, title = "Network-level metrics of assembling hedgerows",
       subtitle = "Latent: posterior mean and 90% interval. Lines: least squares, a guide only.")
p_nl_status <- ggplot(nl_long, aes(status, mean, colour = source)) +
  geom_boxplot(outlier.shape = NA, position = position_dodge(width = 0.7), width = 0.6, fill = NA) +
  facet_wrap(~ metric, scales = "free_y") +
  scale_colour_manual(values = pal_source) +
  labs(x = NULL, y = NULL, title = "Network-level metrics by status", subtitle = "Posterior means per site-year.")

cairo_pdf("figures/assembly.pdf", width = 11, height = 8.5, onefile = TRUE)
print(p_forest)
print(p_within)
print(p_between)
print(p_nl / p_nl_status)
dev.off()

options(width = 200)
message(sprintf("done in %.1f min; %d within-site and %d between-treatment pairs; written to %s/ and figures/assembly.pdf",
                as.numeric(difftime(Sys.time(), t_start, units = "mins")), nrow(within), nrow(between), out_dir))
print(as.data.frame(summ |> mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
