# Model 4: interaction rates
# =============================================================================
# The model the results are built on. Model 3, with a strength for every
# species pair and fitted to the number of specimens, so that the latent
# networks are weighted: each link has a rate of interaction, not only a
# probability of existing.
#
# Notation: site-year k, plant i, bee j, sampling date t. n_kijt is the
# number of specimens of bee j netted on plant i on date t.
#
# 0. ACTIVITIES       a_it, a_jt: expected specimens of plant i and of bee j
#    on date t, from R/activity.R. Inputs, as in model 3.
#
# 1. METAWEB          M_ij in {0, 1}: can i and j interact at all?
#       M ~ nested bipartite block model, one for the whole study
#    (As in models 2 and 3.)
#
# 2. LOCAL LINK       A_kij in {0, 1}: do they interact in site-year k?
#       A_kij = 0                      if M_ij = 0
#       A_kij ~ Bernoulli(rho_kij)     if M_ij = 1
#       logit rho_kij = u_k + r1 * log(O_kij),   u_k ~ N(mu, sigma^2)
#    (As in model 3.)
#
# 3. PAIR STRENGTH    eta_ij ~ N(0, 1), one per species pair
#    How much more or less the two interact than their activities imply. It
#    belongs to the pair, so it is the same in every site-year where both
#    occur. tau is the spread of the strengths on the log-rate scale.
#    eta_ij is summed out on 15 Gauss-Hermite nodes. (New.)
#    Prior: tau ~ half-N(0, 2^2).
#
# 4. DETECTION        specimens per date
#       link:      n_kijt ~ NegBinomial(mean lambda_kijt, shape phi)
#                  log lambda_kijt = b0 + b1 * z(a_jt) + b2 * z(a_it) + tau * eta_ij
#       no link:   n_kijt ~ Poisson(-log(1 - q)),  q = 1e-4
#    phi measures how much more the counts vary than a Poisson would: many
#    dates with nothing and a few with many specimens. Without a link a first
#    specimen costs what a false record costs in model 3, and each further
#    one about another factor q. (New: counts, and tau * eta in the rate.)
#    Priors: b0, b1, b2, log phi ~ N(0, 2^2).
#
# What comes out, besides the link probabilities:
#    rate       of a pair in a site-year, E[A * lambda]: expected specimens
#               per sampling date. The weighted local network.
#    strength   of a species pair, E[exp(tau * eta) | M = 1]: its rate
#               relative to what the two activities imply. The weighted
#               metaweb.
#
# Sampler, per iteration: the metaweb (local links and strengths summed
# out), the strength of each pair, the local links, (b0, b1, b2, tau, phi),
# then r1 and the densities u_k with mu and sigma.
#
# Usage:  Rscript R/model_4.R chain <k> [holdout]
#         Rscript R/model_4.R combine [holdout]
# Output: data/model_4/, data/model_4_holdout/ (see R/run_model.R)

source("R/data.R")        # the hedgerow data
source("R/run_model.R")   # chains, combining and held-out scoring

job <- job_from_args()    # chain <k> [holdout] | combine [holdout]

# ---- The data ---------------------------------------------------------------
# The netted specimens of the 129 site-years (data/spec.Rdata), as prepared by
# R/activity.R: on all dates, or without the held-out date of each site-year.
data <- read_inputs(holdout = job$holdout)

# ---- The model --------------------------------------------------------------
model <- latent_model(
  sharing      = "metaweb",       # 1. one network of possible interactions
  cooccurrence = "overlap",       # 2. logit rho_kij = u_k + r1 log(O_kij)
  detection    = detect_rate(
    pair_strength = TRUE,         # 3. + tau * eta_ij in log lambda
    counts        = TRUE          # 4. specimens ~ NegBinomial(lambda, phi)
  )
)

# ---- The fit ----------------------------------------------------------------
run_model(
  model,
  records  = data$train,      # n_kijt: specimens per site-year, date, plant and bee
  activity = data$activity,   # a_it, a_jt: expected specimens of each species on each date
  heldout  = data$test,       # the records of the held-out dates, to score on (holdout only)
  dir      = model_dir("model_4", job$holdout),
  chains = 4, warmup = 20000, iter = 20000
)
