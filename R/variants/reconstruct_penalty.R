# The abundance model of R/variants/reconstruct_abundance.R with a fixed penalty on
# latent links, to bring the density of the latent networks under control.
#
# Model: as R/variants/reconstruct_abundance.R, except that every dyad's
# log-likelihood ratio (link vs no link) is reduced by a constant c. This
# multiplies the prior odds of each latent link by exp(-c), on top of the
# block-model prior. c is not learned: detection level and density trade off
# (a learned c would settle where the block model wants it), so c is chosen
# by how well the model predicts held-out sampling dates (R/variants/penalty_scan.R).
#
# Usage:
#   Rscript R/variants/reconstruct_penalty.R chain <k> <c>
#   Rscript R/variants/reconstruct_penalty.R combine <c>
# Output: data/reconstruction_penalty_<c>/ (or ..._holdout with
#   ECO_HOLDOUT=1), files as R/variants/reconstruct_abundance.R.
# ECO_SHORT=1: 2 chains of 5,000 + 5,000 iterations, for scanning c.

source("R/variants/reconstruct_abundance.R")   # abund, DD, run_abundance_chain, combine_abundance

penalty_opts <- function(c) {
  o <- modifyList(abund, list(
    penalty = c,
    seed = 20261208L + as.integer(round(100 * c)),
    out_dir = out_path(sprintf("data/reconstruction_penalty_%g", c))
  ))
  if (identical(Sys.getenv("ECO_SHORT"), "1")) {
    o <- modifyList(o, list(init_sweeps = 5000L, burnin_iter = 5000L, sample_iter = 5000L,
                            nchains = 2L))
  }
  o
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) >= 3L && args[1L] == "chain") {
    o <- penalty_opts(as.numeric(args[3L])); k <- as.integer(args[2L])
    dir.create(o$out_dir, showWarnings = FALSE, recursive = TRUE)
    saveRDS(run_abundance_chain(k, o), file.path(o$out_dir, sprintf("chain_%d.rds", k)))
  } else if (length(args) >= 2L && args[1L] == "combine") {
    o <- penalty_opts(as.numeric(args[2L]))
    out <- combine_abundance(o)
    print(out$theta |> filter(kept) |> group_by(chain) |>
            summarise(across(c(b0, b1, b2, latent_links), median)))
    print(summary(select(out$networks, links_observed, links_expected,
                         links_expected_chain_sd, max_prob_chain_range)))
  } else {
    stop("usage: Rscript R/variants/reconstruct_penalty.R chain <k> <c> | combine <c>")
  }
}
