# Model 1: pooled Beta
# =============================================================================
# Each site-year network is reconstructed on its own. The site-years share
# only how easily a real link is recorded.
#
# Notation: site-year k, plant i, bee j. The site-year was sampled on n_k
# dates, and the pair was recorded on x_kij of them.
#
# 1. LATENT NETWORK   A_kij in {0, 1}: do i and j interact in site-year k?
#       A_k ~ nested bipartite block model, one per site-year
#    Plants and bees sit in separate groups, and links between groups follow
#    group-level rates. This is what makes some unrecorded pairs likelier
#    than others: a bee recorded on most plants of a group probably visits
#    the rest of the group too.
#
# 2. DETECTION        how a pair gets recorded on a sampling date
#       link:      missed with probability p_kij,  p_kij ~ Beta(alpha, beta)
#                  so  x_kij | A = 1 ~ BetaBinomial(n_k, beta, alpha)
#       no link:   recorded with probability q = 1e-4 (a misidentification)
#                  so  x_kij | A = 0 ~ Binomial(n_k, q)
#    p_kij is integrated out. alpha and beta are shared by all site-years,
#    with prior p(alpha, beta) proportional to (alpha + beta)^(-5/2).
#
# What the model cannot do: nothing is shared between site-years except
# (alpha, beta), and detection is the same on every date, whatever was
# flying or in flower. Models 2 and 3 take these up in turn.
#
# Sampler, per iteration: the links of every site-year given (alpha, beta),
# then (alpha, beta) given all the links.
#
# Usage:  Rscript R/model_1.R chain <k> [holdout]
#         Rscript R/model_1.R combine [holdout]
# Output: data/model_1/, data/model_1_holdout/ (see R/run_model.R)

source("R/data.R")        # the hedgerow data
source("R/run_model.R")   # chains, combining and held-out scoring

job <- job_from_args()    # chain <k> [holdout] | combine [holdout]

# ---- The data ---------------------------------------------------------------
# The netted specimens of the 129 site-years (data/spec.Rdata), as prepared by
# R/activity.R: on all dates, or without the held-out date of each site-year.
data <- read_inputs(holdout = job$holdout)

# ---- The model --------------------------------------------------------------
model <- latent_model(
  sharing      = "none",          # 1. a block model per site-year, no metaweb
  detection    = detect_beta()    # 2. missed rate ~ Beta(alpha, beta), pooled
)

# ---- The fit ----------------------------------------------------------------
# This model takes no activities.
# The site-years of a chain are updated in parallel by forked workers, so a
# chain uses ECO_WORKERS cores (8 by default). `sweeps` is the number of
# passes over each network's links per iteration.
run_model(
  model,
  records  = data$train,      # x_kij: on how many dates each pair of each site-year was recorded
  heldout  = data$test,       # the records of the held-out dates, to score on (holdout only)
  dir      = model_dir("model_1", job$holdout),
  chains = 4, warmup = 20000, iter = 20000,
  control = list(workers = as.integer(Sys.getenv("ECO_WORKERS", "8")), sweeps = 50L)
)
