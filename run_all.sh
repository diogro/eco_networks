#!/usr/bin/env bash
# Refit every model on all dates and on the held-out data, score them and
# render the report. Run from the repo root: ./run_all.sh
# About 3 h on 448 cores (up to ~430 processes at a time).
set -euo pipefail

chains() {   # chains <script> <holdout 0|1> <workers> [extra args]
  local m=$1 h=$2 w=$3 extra=${4:-} dir
  dir=data/reconstruction_${m}${extra:+_$extra}; [ "${ECO_FLORAL:-0}" = 1 ] && dir=${dir}_floral
  [ "$h" = 1 ] && dir=${dir}_holdout
  mkdir -p "$dir"
  for k in ${CHAINS:-1 2 3 4}; do
    ECO_HOLDOUT=$h ECO_WORKERS=$w Rscript R/reconstruct_$m.R chain $k $extra > /dev/null 2> "$dir/chain_$k.log" &
  done
}

Rscript R/read_networks.R
Rscript R/abundance.R
ECO_HOLDOUT=1 Rscript R/abundance.R
# plant activity with the floral quadrat surveys (model 7)
Rscript R/independent_abundance.R > /dev/null
ECO_FLORAL=1 Rscript R/abundance.R
ECO_FLORAL=1 ECO_HOLDOUT=1 Rscript R/abundance.R

# phase A: model 1 (fork workers) and the metaweb models (one process each)
for h in 0 1; do
  chains pooled $h 50
  for m in metaweb_beta metaweb metaweb_pair metaweb_date; do chains $m $h 1; done
done
wait
# phase B: model 3 (fork workers)
for h in 0 1; do chains abundance $h 50; done
wait
# phase C: model 7, model 3 with the floral plant activity (fork workers)
export ECO_FLORAL=1
for h in 0 1; do chains abundance $h 50; done
wait
for h in 0 1; do ECO_HOLDOUT=$h Rscript R/reconstruct_abundance.R combine > /dev/null; done
unset ECO_FLORAL
for m in pooled metaweb_beta abundance metaweb metaweb_pair metaweb_date; do
  for h in 0 1; do ECO_HOLDOUT=$h Rscript R/reconstruct_$m.R combine > /dev/null; done
done
Rscript R/holdout_check.R
Rscript R/floral_vs_visitation.R > /dev/null

# link-penalty scan (short runs, held-out data)
export ECO_SHORT=1
for c in 1 2 4 6; do CHAINS="1 2" chains penalty 1 50 $c; done
wait
for c in 1 2 4 6; do ECO_HOLDOUT=1 Rscript R/reconstruct_penalty.R combine $c > /dev/null; done
unset ECO_SHORT
Rscript R/penalty_scan.R

Rscript -e 'rmarkdown::render("reports/latent_networks.Rmd", quiet = TRUE)'
echo "run_all: done"
