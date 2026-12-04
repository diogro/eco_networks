#!/usr/bin/env bash
# Fit the models on all dates and on the held-out design, score them and
# render the two reports. Run from the repo root: ./run_all.sh
#
# MODELS picks the models (default "1 2 3 4"; model 5 is experimental and the
# explainer only needs it once). Every chain is one process, and a chain of
# model 1 also forks ECO_WORKERS workers (default 8), so the default run
# uses 24 + 8 x ECO_WORKERS cores, for about 2.5 hours.
#
# The variants of the report's section 9 are fitted separately, with the old
# scripts: R/variants/run_variants.sh. Their held-out scores are added to
# the tables here when they exist.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
MODELS=${MODELS:-1 2 3 4}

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
Rscript -e 'for (f in c("latent_networks", "model_explainer")) rmarkdown::render(file.path("reports", paste0(f, ".Rmd")), quiet = TRUE)'
echo "run_all: done"
