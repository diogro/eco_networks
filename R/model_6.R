# Model 6: allocated interaction rates (experimental)
# =============================================================================
# Model 4, with each bee's rate divided among the plants of the site-year.
# In model 4 the rate of a pair grows with both activities and nothing ties a
# bee's rates over its plants to the bee's own activity, so a site-year's
# expected total grows with its number of plants as well as with its
# specimens: small site-years are under-predicted and large ones
# over-predicted (R/expected_specimens.R). Here a bee's rate on a date is
# shared among the plants available that day, in proportion to their
# activity, so the number of plants no longer adds specimens.
#
# Notation: site-year k, plant i, bee j, sampling date t. n_kijt is the
# number of specimens of bee j netted on plant i on date t.
#
# 0. ACTIVITIES       a_it, a_jt: expected specimens of plant i and of bee j
#    on date t, from R/activity.R. Inputs, as in model 4.
#
# 1. METAWEB          M_ij in {0, 1}: can i and j interact at all?
#       M ~ nested bipartite block model, one for the whole study
#    (As in models 2 to 4.)
#
# 2. LOCAL LINK       A_kij in {0, 1}: do they interact in site-year k?
#       A_kij = 0                      if M_ij = 0
#       A_kij ~ Bernoulli(rho_kij)     if M_ij = 1
#       logit rho_kij = u_k + r1 * log(O_kij),   u_k ~ N(mu, sigma^2)
#    (As in models 3 and 4.)
#
# 3. PAIR STRENGTH    eta_ij ~ N(0, 1), one per species pair, summed out on
#    15 Gauss-Hermite nodes. Prior: tau ~ half-N(0, 2^2). (As in model 4.)
#
# 4. DETECTION        specimens per date
#       link:      n_kijt ~ NegBinomial(mean lambda_kijt, shape phi)
#                  lambda_kijt = exp(b0 + b1 * z(a_jt)) * s_kit * exp(tau * eta_ij)
#                  s_kit = a_it^b2 / sum_i' a_i't^b2
#       no link:   n_kijt ~ Poisson(-log(1 - q)),  q = 1e-4
#    s_kit is plant i's share of the bees' visits on date t: the sum runs
#    over every plant of site-year k (all are there on every date, weighted
#    by their activity that day), so the shares of a date add up to one and a
#    bee's rates over all the plants add up to exp(b0 + b1 z(a_jt)), times
#    the share-weighted mean of exp(tau * eta). The strengths of the other
#    plants enter the share at their prior mean, exp(tau^2 / 2), a constant
#    absorbed by b0. (New: the share s_kit in place of exp(b2 * z(a_it)).)
#    b0 and b1 stay free, so the data say how closely the rates follow the
#    activity: with b1 = 1 and b0 = the mean log bee activity (the centre of
#    z), a bee's rates would add up to its activity a_jt.
#    Priors: b0, b1, b2, log phi ~ N(0, 2^2).
#
# What is approximate: a bee's rates add up to its rate over all the plants
# of the site-year, linked or not, and on average over the strengths. A share
# over the linked plants only, with the strengths of the other pairs in it,
# would tie together all the pairs of a bee, and the sampler sums out the
# links and strengths pair by pair. With this form the likelihood is still a
# product over pairs, so the sampler is model 4's, exactly.
#
# The alternative is detect_rate(..., allocation = "dilution"): model 4 with
# - g * (log sum_i' a_i't^b2, centred) in log lambda, so that g = 0 is model 4
# and g = 1 is this model.
#
# What comes out, as in model 4: the rate of a pair in a site-year,
# E[A * lambda], expected specimens per sampling date, and the strength of a
# species pair, E[exp(tau * eta) | M = 1].
#
# Sampler, per iteration: the metaweb (local links and strengths summed
# out), the strength of each pair, the local links, (b0, b1, b2, tau, phi),
# then r1 and the densities u_k with mu and sigma.
#
# Usage:  Rscript R/model_6.R chain <k> [holdout]
#         Rscript R/model_6.R combine [holdout]
# Output: data/model_6/, data/model_6_holdout/ (see R/run_model.R)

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
    counts        = TRUE,         # 4. specimens ~ NegBinomial(lambda, phi)
    allocation    = "share"       # 4. a bee's rate shared among the plants: s_kit
  )
)

# ---- The fit ----------------------------------------------------------------
run_model(
  model,
  records  = data$train,      # n_kijt: specimens per site-year, date, plant and bee
  activity = data$activity,   # a_it, a_jt: expected specimens of each species on each date
  heldout  = data$test,       # the records of the held-out dates, to score on (holdout only)
  dir      = model_dir("model_6", job$holdout),
  chains = 4, warmup = 20000, iter = 20000
)
