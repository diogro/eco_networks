# Model 2: metaweb
# =============================================================================
# Model 1, with the links shared between site-years. The same species pairs
# recur across sites and years, so a pair recorded anywhere is known to be
# possible, and a pair never recorded although its species met in many
# site-years becomes unlikely.
#
# Notation: site-year k, plant i, bee j. The site-year was sampled on n_k
# dates, and the pair was recorded on x_kij of them.
#
# 1. METAWEB          M_ij in {0, 1}: can i and j interact at all?
#       M ~ nested bipartite block model, one for the whole study
#    One network over all 110 plants and 130 bees, shared by every site-year.
#    (New in this model. It replaces the block model per site-year.)
#
# 2. LOCAL LINK       A_kij in {0, 1}: do they interact in site-year k?
#       A_kij = 0                      if M_ij = 0
#       A_kij ~ Bernoulli(rho_k)       if M_ij = 1
#       logit rho_k = u_k,   u_k ~ N(mu, sigma^2)
#    rho_k is the density of site-year k: the share of the possible
#    interactions among its species that are realised there.
#    Priors: mu ~ N(0, 2^2), sigma ~ half-N(0, 1).
#
# 3. DETECTION        as in model 1
#       link:      x_kij | A = 1 ~ BetaBinomial(n_k, beta, alpha)
#       no link:   x_kij | A = 0 ~ Binomial(n_k, q),  q = 1e-4
#
# What the model cannot do: detection is still the same on every date, and a
# metaweb link is as likely to be realised between two species that never
# fly and flower at the same time as between two that always do. Model 3
# brings in the activities for both.
#
# Sampler, per iteration: the metaweb (local links summed out), the local
# links, (alpha, beta), then the densities u_k with mu and sigma.
#
# Usage:  Rscript R/model_2.R chain <k> [holdout]
#         Rscript R/model_2.R combine [holdout]
# Output: data/model_2/, data/model_2_holdout/ (see R/run_model.R)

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
  cooccurrence = "density",       # 2. logit rho_k = u_k
  detection    = detect_beta()    # 3. missed rate ~ Beta(alpha, beta), pooled
)

# ---- The fit ----------------------------------------------------------------
# This model takes no activities.
run_model(
  model,
  records  = data$train,      # x_kij: on how many dates each pair of each site-year was recorded
  heldout  = data$test,       # the records of the held-out dates, to score on (holdout only)
  dir      = model_dir("model_2", job$holdout),
  chains = 4, warmup = 20000, iter = 20000
)
