# Model 5: weighted metaweb (experimental, not used for the results)
# =============================================================================
# Model 4, with the strength of a pair moved into the metaweb. In model 4
# every strength comes from the same normal distribution, whatever groups
# the two species belong to. Here the strength is the weight of the metaweb
# link, so the block model also says how strongly the groups interact, and a
# pair borrows strength from the pairs of the same groups.
#
# Notation: site-year k, plant i, bee j, sampling date t. n_kijt is the
# number of specimens of bee j netted on plant i on date t.
#
# 0. ACTIVITIES       a_it, a_jt, from R/activity.R. Inputs, as in model 4.
#
# 1. WEIGHTED METAWEB w_ij in {0, 1, 2, ..., 30}
#       w ~ nested bipartite block model for a multigraph
#    w_ij = 0: the pair cannot interact. w_ij >= 1: it can, with strength
#    w_ij. (New: it replaces M_ij and eta_ij of model 4.)
#
# 2. LOCAL LINK       A_kij in {0, 1}
#       A_kij = 0                      if w_ij = 0
#       A_kij ~ Bernoulli(rho_kij)     if w_ij >= 1
#       logit rho_kij = u_k + r1 * log(O_kij),   u_k ~ N(mu, sigma^2)
#    (As in models 3 and 4.)
#
# 3. DETECTION        specimens per date
#       link:      n_kijt ~ NegBinomial(mean lambda_kijt, shape phi)
#                  log lambda_kijt = b0 + b1 * z(a_jt) + b2 * z(a_it) + log(w_ij)
#       no link:   n_kijt ~ Poisson(-log(1 - q)),  q = 1e-4
#    The rate is proportional to the weight. (New: log w in place of
#    tau * eta, and no tau.)
#
# Why it is not used: a weight cannot fall below one, so the weakest link
# the model can describe has rate exp(b0) at average activity, and weaker
# pairs are read as pairs that cannot interact. It predicts held-out dates
# slightly worse than model 4 and takes about twice as long
# (reports/model_explainer.Rmd).
#
# Sampler, per iteration: the weights of the metaweb (local links summed
# out), the local links, (b0, b1, b2, phi), then r1 and the densities u_k
# with mu and sigma.
#
# Usage:  Rscript R/model_5.R chain <k> [holdout]
#         Rscript R/model_5.R combine [holdout]
# Output: data/model_5/, data/model_5_holdout/ (see R/run_model.R)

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
    weights = TRUE,               # 1. its links have weights w_ij, and
    w_max   = 30,                 # 3. log lambda includes log(w_ij)
    counts  = TRUE                # 3. specimens ~ NegBinomial(lambda, phi)
  )
)

# ---- The fit ----------------------------------------------------------------
run_model(
  model,
  records  = data$train,      # n_kijt: specimens per site-year, date, plant and bee
  activity = data$activity,   # a_it, a_jt: expected specimens of each species on each date
  heldout  = data$test,       # the records of the held-out dates, to score on (holdout only)
  dir      = model_dir("model_5", job$holdout),
  chains = 4, warmup = 20000, iter = 20000
)
