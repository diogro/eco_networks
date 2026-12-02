#!/usr/bin/env bash
# Refit the four models of the report and the variants of its section 9, on
# all dates and on the held-out data, score them and render the report.
# Run from the repo root: ./run_all.sh
# About 3 h on 448 cores (up to ~430 processes at a time).
set -euo pipefail

chains() {   # chains <script> <holdout 0|1> <workers> [extra args]
  local m=$1 h=$2 w=$3 extra=${4:-} dir name=$1
  [ "${ECO_COUNTS:-0}" = 1 ] && name=metaweb_count   # weighted model (reconstruct_metaweb_pair.R)
  dir=data/reconstruction_${name}${extra:+_$extra}; [ "${ECO_FLORAL:-0}" = 1 ] && dir=${dir}_floral
  [ "$h" = 1 ] && dir=${dir}_holdout
  mkdir -p "$dir"
  for k in ${CHAINS:-1 2 3 4}; do
    ECO_HOLDOUT=$h ECO_WORKERS=$w Rscript R/reconstruct_$m.R chain $k $extra > /dev/null 2> "$dir/chain_$k.log" &
  done
}

Rscript R/read_networks.R
# floral surveys and pan traps -> data/independent/
Rscript R/independent_abundance.R > /dev/null
# activity models: visitation only (variants) and with bloom presence (model 3)
for h in 0 1; do
  ECO_HOLDOUT=$h Rscript R/abundance.R
  ECO_FLORAL=1 ECO_HOLDOUT=$h Rscript R/abundance.R
done

# phase A: model 1 (fork workers), models 2 and 3 and the metaweb variants
# (one process each)
for h in 0 1; do
  chains pooled $h 50
  # model 3 (metaweb) and model 4 (pair strengths fitted to counts) at twice the length
  ECO_ITER_SCALE=2 chains metaweb $h 1
  ECO_ITER_SCALE=2 ECO_COUNTS=1 chains metaweb_pair $h 1
  for m in metaweb_beta metaweb_pair metaweb_date; do chains $m $h 1; done
  # with bloom presence: 3a (model 3), 3e (pair strengths, presence), 4a (model 4)
  ECO_FLORAL=1 ECO_ITER_SCALE=2 chains metaweb $h 1
  ECO_FLORAL=1 ECO_ITER_SCALE=2 chains metaweb_pair $h 1
  ECO_FLORAL=1 ECO_ITER_SCALE=2 ECO_COUNTS=1 chains metaweb_pair $h 1
done
wait
# phase B: variant 3b, abundance-driven detection without the metaweb (fork workers)
for h in 0 1; do chains abundance $h 50; done
wait
for m in pooled metaweb_beta abundance metaweb_pair metaweb_date; do
  for h in 0 1; do ECO_HOLDOUT=$h Rscript R/reconstruct_$m.R combine > /dev/null; done
done
for h in 0 1; do
  ECO_ITER_SCALE=2 ECO_HOLDOUT=$h Rscript R/reconstruct_metaweb.R combine > /dev/null
  ECO_ITER_SCALE=2 ECO_COUNTS=1 ECO_HOLDOUT=$h Rscript R/reconstruct_metaweb_pair.R combine > /dev/null
  ECO_FLORAL=1 ECO_ITER_SCALE=2 ECO_HOLDOUT=$h Rscript R/reconstruct_metaweb.R combine > /dev/null
  for c in 0 1; do
    ECO_FLORAL=1 ECO_ITER_SCALE=2 ECO_COUNTS=$c ECO_HOLDOUT=$h Rscript R/reconstruct_metaweb_pair.R combine > /dev/null
  done
done

Rscript R/holdout_check.R
Rscript R/floral_vs_visitation.R > /dev/null

# link-penalty scan (short runs, held-out data; needs the held-out check)
export ECO_SHORT=1
for c in 1 2 4 6; do CHAINS="1 2" chains penalty 1 50 $c; done
wait
for c in 1 2 4 6; do ECO_HOLDOUT=1 Rscript R/reconstruct_penalty.R combine $c > /dev/null; done
unset ECO_SHORT
Rscript R/penalty_scan.R

Rscript -e 'rmarkdown::render("reports/latent_networks.Rmd", quiet = TRUE)'
echo "run_all: done"
