#!/usr/bin/env bash
# Fit the models on all dates and on the held-out design, score them and
# render the two reports. Run from the repo root: ./run_all.sh
#
# MODELS picks the models (default "1 2 3 4 6"; model 5 is experimental and the
# explainer only needs it once). Every chain is one process, and a chain of
# model 1 also forks ECO_WORKERS workers (default 8), so the default run
# uses 32 + 8 x ECO_WORKERS cores, for about 5 hours (model 6 is the longest).
#
# The variants of the report's section 9 are fitted separately, with the old
# scripts: R/variants/run_variants.sh. Their held-out scores are added to
# the tables here when they exist.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
MODELS=${MODELS:-1 2 3 4 6}

Rscript R/activity.R

port=11900   # one port per process that starts workers
for m in $MODELS; do for h in "" holdout; do
  dir=data/model_$m${h:+_holdout}; mkdir -p "$dir"
  for k in 1 2 3 4; do
    port=$((port + 1))
    R_PARALLEL_PORT=$port Rscript R/model_$m.R chain $k $h > /dev/null 2> "$dir/chain_$k.log" &
  done
done; done
wait
for m in $MODELS; do for h in "" holdout; do
  Rscript R/model_$m.R combine $h > "data/model_$m${h:+_holdout}/combine.log" 2>&1
done; done

Rscript R/holdout_scores.R
Rscript R/network_figures.R   # one PDF per model, a page per site-year
for m in 4 6; do   # the count models: checks that need the chains
  [ -f data/model_$m/chain_1.rds ] || continue
  Rscript R/expected_specimens.R model_$m   # expected against recorded specimens
  Rscript R/realised_links.R model_$m       # realised links and connectance given the effort
done
Rscript R/occupancy.R                       # occupancy layer, unconditional held-out scores
Rscript R/assembly.R                        # the paper's analyses on the latent networks
Rscript -e 'for (f in c("latent_networks", "model_explainer")) rmarkdown::render(file.path("reports", paste0(f, ".Rmd")), quiet = TRUE)'
echo "run_all: done"
