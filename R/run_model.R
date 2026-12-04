# Fit a model with latentweb, one chain per process, and combine the chains
# into the tables the reports read. Sourced by R/model_<n>.R, which defines
# the model, names its data and calls run_model(). Nothing here knows which
# data or which model it is given.
#
# Usage, from the repo root:
#   Rscript R/model_<n>.R chain <k> [holdout]   one chain -> chain_<k>.rds
#   Rscript R/model_<n>.R combine [holdout]     all chains -> results.rds
# With `holdout` the model is fitted without the held-out dates and scored on
# them.
#
# results.rds is a list:
#   local, metaweb, networks, params   latentweb's local_links(),
#        metaweb_links() (models with a metaweb), network_summary() and
#        parameters()
#   dates     one row per local pair and sampling date (specimens, recorded,
#             centred log activities), for the models that use activities
#   score     score_heldout() on the held-out records, when there are any, and
#   observed  the same for the recorded network: recorded pairs as the only
#             links, with this model's detection
#   minutes   run time of each chain
# R/results.R reads it back with the names the reports use.

suppressPackageStartupMessages(library(latentweb))

# What this process was asked to do: `chain <k> [holdout]` or `combine [holdout]`
job_from_args <- function(args = commandArgs(trailingOnly = TRUE)) {
  usage <- "usage: Rscript R/model_<n>.R chain <k> [holdout] | combine [holdout]"
  if (!length(args) || !args[1L] %in% c("chain", "combine")) stop(usage)
  job <- list(what = args[1L], holdout = "holdout" %in% args)
  if (job$what == "chain") {
    job$chain <- suppressWarnings(as.integer(args[2L]))
    if (is.na(job$chain)) stop(usage)
  }
  job
}

# model     a latentweb::latent_model()
# records   the visitation records to fit (a latentweb `visits` object)
# activity  the activities of the species on every date, for the models that
#           use them
# heldout   records left out of `records`, to score the model on
# dir       where the chains and the results go
# job       what to do: one chain, or combine them (job_from_args())
run_model <- function(model, records, activity = NULL, heldout = NULL, dir, job = job_from_args(),
                      chains = 4L, warmup = 20000L, iter = 20000L, control = list()) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  chain_file <- function(k) file.path(dir, sprintf("chain_%d.rds", k))

  if (job$what == "chain") {
    fit <- fit_latent(records, model, activity = activity, chain_ids = job$chain, warmup = warmup,
                      iter = iter, control = control)
    saveRDS(fit, chain_file(job$chain))
    return(invisible(fit))
  }

  fit <- do.call(c, lapply(seq_len(chains), function(k) readRDS(chain_file(k))))
  out <- list(model = model, local = local_links(fit),
              metaweb = if (model$sharing == "metaweb") metaweb_links(fit),
              networks = network_summary(fit), params = parameters(fit),
              dates = if (model$needs_activity) fit$data$dd, centre = fit$data$centre,
              minutes = sapply(fit$chains, `[[`, "minutes"))
  if (!is.null(heldout)) {
    out$score <- score_heldout(fit, heldout, activity)
    out$observed <- score_heldout(observed_network(fit), heldout, activity)
  }
  saveRDS(out, file.path(dir, "results.rds"))
  print(fit)
  if (!is.null(heldout)) print(out$score$summary)
  cat(sprintf("minutes per chain: %s\n", paste(round(out$minutes), collapse = ", ")))
  invisible(out)
}

# The fit with the recorded network in place of the latent one: a pair is a
# link if and only if it was recorded. Scoring it shows what the latent links
# add to the prediction of new dates.
observed_network <- function(fit) {
  rec <- as.numeric(fit$data$loc$n_detected > 0)
  fit$chains <- lapply(fit$chains, function(ch) { ch$store$pA[] <- rec; ch })
  fit
}
