# Design of latentweb

## Aim

The analysis grew as 17 scripts that source one another, switch behaviour through environment variables (`ECO_COUNTS`, `ECO_FLORAL`, `ECO_HOLDOUT`, `ECO_ITER_SCALE`) and exchange results through folders of CSV files.
Reproducing model 4 on other data means editing column names in several scripts and running them in the right order.
The package keeps the models and replaces the plumbing, so that a fit on new data is `visits()`, `fit_activity()`, `fit_latent()`.

## Layers

| Layer | Functions | Replaces |
|---|---|---|
| Records | `visits()`, `hold_out_dates()` | `read_networks.R`, `holdout.R`, column names hard-coded everywhere |
| Activity | `fit_activity()`, `as_activity()` | `abundance.R` |
| Model | `latent_model()`, `detect_beta()`, `detect_rate()`, `model_1()` … `model_5()` | one script per model, `ECO_COUNTS` |
| Fit | `fit_latent()`, `c()` on fits | `reconstruct_metaweb*.R` chain / combine, `run_all.sh` |
| Results | `local_links()`, `metaweb_links()`, `network_summary()`, `parameters()` | `pairs.csv`, `metaweb.csv`, `networks.csv`, `params.csv` |
| Validation | `predict_dates()`, `score_heldout()` | `holdout_check.R` |

Everything is passed as objects.
No function reads an environment variable or a fixed path.

## One sampler, pluggable detection

Models 2, 3 and 4 and the pair-strength variant 3c share every step of the sampler except how a link produces records.
`run_chain()` (`R/sampler.R`) is therefore written once, against a *detection module* (`R/detection.R`), a list of closures:

| Element | Meaning |
|---|---|
| `init`, `sd` | unconstrained parameters and initial proposal sds |
| `nodes` | Gauss–Hermite nodes of the pair strength (a single node at 0 without one) |
| `l0` | log P(records \| no link) per local pair |
| `link(par)` | log P(records \| link, node), local pairs × nodes |
| `conditional(A, x)` | log posterior of the parameters given the local links and the pair strengths |
| `natural(par)` | parameters on their natural scale, for the trace |
| `mult(par)`, `rate_base(par)` | pieces of the weighted network (rate models) |
| `p_record(nat, x, new)` | P(record on a new date \| link), for prediction |

`detect_beta()` gives model 2.
`detect_rate()` gives model 3, `detect_rate(pair_strength = TRUE)` variant 3c, and `detect_rate(pair_strength = TRUE, counts = TRUE)` model 4.
Model 3 is the pair-strength sampler with one node, so there is no separate code path for it.
Co-occurrence is the other switch: `"density"` drops the overlap term and its slope `r1`.
A new detection model (e.g. a date effect, variant 3d) is a new module and needs no change to the sampler.

All detection parameters are updated one at a time by random-walk Metropolis with proposals adapted during warm-up.
The scripts updated (alpha, beta) of model 2 jointly with a fixed proposal, which targets the same posterior.

## Checked against the scripts

On the hedgerow data, with the activities of `data/abundance/`:

- the local-pair table is identical (11,462 pairs, overlaps equal to 4e-16),
- the model 4 log-likelihood ratios of the 3,875 metaweb pairs at the initial parameters agree to 1e-12,
- `hold_out_dates()` picks the same 57 dates as `R/holdout.R`,
- `fit_activity()` reproduces the scripts' activities to a relative difference of 3e-5,
- full-length model 4 (4 chains, 20,000 + 20,000 iterations), on all dates and on the held-out data, reproduces the script fit: every parameter's posterior median and 95% interval agree within Monte Carlo error (e.g. tau 0.931 [0.863, 1.006] against 0.931 [0.862, 1.006]), local link probabilities correlate at 0.99 with a mean absolute difference of 0.017 (the script's median between-chain range is 0.037), log rates correlate at 0.999, and the held-out log score given the species is -0.5207 against -0.5205.

Models 2 and 3 have only been run for 600 iterations with the package.

## The block model comes from rgraphtool

The metaweb is rgraphtool's `latent_poisson_block_state()` (rgraphtool >= 0.8.0), and the package holds no sampler of its own for it.
Each iteration passes the state a new measurement with `set_dyad_measurement()` and runs `sweeps` sweeps with `reconstruct_network()`.
For models 2 to 4 the measurement is `"binary"`: one log-likelihood ratio per metaweb pair, with local links and pair strengths summed out, which is the same model as the `llr_block_state()` used before.
After the switch, one chain of model 4 for 1,000 + 1,000 iterations gave the full-length parameters within its Monte Carlo error (b0 -3.38 against -3.41, tau 0.924 against 0.931, phi 0.566 against 0.567) and log rates correlated at 0.995, at the same 0.19 s per iteration.

## Model 5: a weighted metaweb (experimental)

`model_5()` is model 4 with the pair strength replaced by the integer weight `w` of the metaweb link, so that a link yields specimens at rate `exp(b0 + b1 za + b2 zb) * w`.
The nested block model is then a prior on the weights as well as on the links, and the strength of a pair borrows from the pairs of the same groups, where model 4 draws every strength from one log-normal distribution.
The measurement is `"table"`: the log-likelihood of each metaweb pair at `w = 0, ..., w_max`, with its local links summed out, and rgraphtool samples the weights with heat-bath updates.
`edge_multiplicity_probabilities()` gives the conditional distribution of each weight for the Rao-Blackwellised rates and strengths.
`metaweb_links()$strength` is the posterior mean weight given a link, and the trace has `mean_weight` and `max_weight` over the pairs that co-occur somewhere.

One chain of 1,000 + 1,000 iterations on the hedgerow data (0.23 s per iteration) is all that has been run, and the mean weight was still rising during warm-up, so these are first impressions:

- b1, b2, phi and r1 match model 4, and b0 drops from -3.4 to -4.1 as the weights take up the scale (mean weight about 5, largest 30, the cap, reached in under 0.01% of draws).
- Local log rates correlate at 0.97 with model 4's, and the log strength of recorded pairs at 0.86.
- A weight cannot go below one, so the weakest link is `exp(b0)` and weaker pairs are read as false records. *Convolvulus arvensis* x *Melissodes lupina* (recorded in 2 of the 57 networks where both occur, the lowest strength of model 4 at 0.08) has link probability 0 here against 0.95 in model 4.
- Pairs that co-occur nowhere have no data and no cap, and their weights are prior draws (up to about 100).

Before it is used: a full-length run with several chains, the held-out score against model 4, and a decision on the resolution at the low end (a larger `w_max` with a lower `b0`, or a rate that grows more slowly than `w`).

## Not yet in the package

1. **Model 1** (`sharing = "none"`, a block model per network). The specification exists and `fit_latent()` stops with a message. It needs one rgraphtool state per network, as in `reconstruct_pooled.R`.
2. **Covariates in the activity model** (the floral surveys of variants 3a, 3e, 4a). For now such activities are fitted outside and passed with `as_activity()`.
3. **Variants 3b and 3d and the link-penalty scan.**
4. **Plots.** The explainer's `draw_bip()` and `rgt_weighted()` and rgraphtool's hierarchy and matrix views should become `plot()` methods of a fit.
5. **Bootstrap comparison of models** on held-out dates (paired differences by network).
6. **Convergence summaries** (R-hat, effective sample size) in `print()`.
7. **Speed.** The sampler is the scripts' code. Model 4 computes the likelihood at all 15 nodes twice per iteration, and reusing it is the first thing to try.

## Open decisions

- **Name.** `latentweb` is a placeholder.
- **Dependencies.** The package uses base R, lme4 and rgraphtool only, and returns plain data frames.
- **Chains.** `fit_latent()` forks one process per chain. For one process per chain on a cluster, run `fit_latent(..., chain_ids = k)` in each and combine with `c()`.
- **Stored draws.** A fit keeps link probabilities for every `store_every`-th iteration for prediction, which dominates its size at full length (about 10 MB in memory per 100 stored draws per chain here).
- **Scripts.** Once full-length runs agree, `R/reconstruct_metaweb*.R` and `run_all.sh` can call the package or be retired.
