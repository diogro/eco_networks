# Model 3: metaweb + abundance
# =============================================================================
# Model 2, with the seasonal activity of the species in two places. A link
# can only be realised where the two species are active at the same time,
# and a real link is recorded more easily on a date when both are abundant.
#
# Notation: site-year k, plant i, bee j, sampling date t. x_kijt = 1 if the
# pair was recorded on date t.
#
# 0. ACTIVITIES       a_it, a_jt: expected specimens of plant i and of bee j
#    on date t, from a seasonal mixed model fitted beforehand (R/activity.R).
#    They are inputs here, not unknowns.
#
# 1. METAWEB          M_ij in {0, 1}: can i and j interact at all?
#       M ~ nested bipartite block model, one for the whole study
#    (As in model 2.)
#
# 2. LOCAL LINK       A_kij in {0, 1}: do they interact in site-year k?
#       A_kij = 0                      if M_ij = 0
#       A_kij ~ Bernoulli(rho_kij)     if M_ij = 1
#       logit rho_kij = u_k + r1 * log(O_kij),   u_k ~ N(mu, sigma^2)
#    O_kij is the overlap of the two activity profiles over the dates of the
#    site-year (Bhattacharyya coefficient: 1 for the same seasonal pattern,
#    0 if they never coincide). With r1 > 0, less overlap means a less
#    likely link. (New: the overlap term.)
#    Priors: r1, mu ~ N(0, 2^2), sigma ~ half-N(0, 1).
#
# 3. DETECTION        on each date, from the activities
#       link:      x_kijt ~ Bernoulli(1 - exp(-lambda_kijt))
#                  log lambda_kijt = b0 + b1 * z(a_jt) + b2 * z(a_it)
#       no link:   x_kijt ~ Bernoulli(q),  q = 1e-4
#    lambda is the rate at which the pair yields specimens on the date, and
#    z(a) is the log activity, centred over all pairs and dates. b1 and b2
#    are elasticities: b1 = 1 would mean that doubling the bee's activity
#    doubles the rate. (New: it replaces the Beta of models 1 and 2.)
#    Priors: b0, b1, b2 ~ N(0, 2^2).
#
# What the model cannot do: two pairs with the same activities have the same
# rate, although some bees favour some plants. And it uses only whether a
# pair was recorded on a date, not how many specimens. Model 4 adds both.
#
# Sampler, per iteration: the metaweb (local links summed out), the local
# links, (b0, b1, b2), then r1 and the densities u_k with mu and sigma.
#
# Usage:  Rscript R/model_3.R chain <k> [holdout]
#         Rscript R/model_3.R combine [holdout]
# Output: data/model_3/, data/model_3_holdout/ (see R/run_model.R)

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
  detection    = detect_rate()    # 3. recorded with probability 1 - exp(-lambda),
)                                 #    log lambda = b0 + b1 z(bee) + b2 z(plant)

# ---- The fit ----------------------------------------------------------------
run_model(
  model,
  records  = data$train,      # x_kijt: which pairs were recorded on which date of which site-year
  activity = data$activity,   # a_it, a_jt: expected specimens of each species on each date
  heldout  = data$test,       # the records of the held-out dates, to score on (holdout only)
  dir      = model_dir("model_3", job$holdout),
  chains = 4, warmup = 20000, iter = 20000
)
