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
| Model | `latent_model()`, `detect_beta()`, `detect_rate()` | one sampler script per model, `ECO_COUNTS` |
| Fit | `fit_latent()`, `c()` on fits | `reconstruct_metaweb*.R` chain / combine, `run_all.sh` |
| Results | `local_links()`, `metaweb_links()`, `network_summary()`, `parameters()` | `pairs.csv`, `metaweb.csv`, `networks.csv`, `params.csv` |
| Validation | `predict_dates()`, `score_heldout()`, `posterior_draws()` | `holdout_check.R` |

Everything is passed as objects.
No function reads an environment variable or a fixed path.

The package does not name or number models.
The numbers used below are those of the hedgerow analysis, which defines each model in its own script (`R/model_<n>.R` of the repository):

| Analysis | `latent_model()` |
|---|---|
| 1. Pooled Beta | `detect_beta()`, `sharing = "none"` |
| 2. Metaweb | `detect_beta()`, `"density"` |
| 3. Metaweb + abundance | `detect_rate()`, `"overlap"` |
| 4. Interaction rates | `detect_rate(pair_strength = TRUE, counts = TRUE)`, `"overlap"` |
| 5. Weighted metaweb | `detect_rate(weights = TRUE, counts = TRUE)`, `"overlap"` |
| 6. Allocated rates (experimental) | `detect_rate(pair_strength = TRUE, counts = TRUE, allocation = "share")`, `"overlap"` |
| Variant 3b | `detect_rate()`, `sharing = "none"` |
| Variant 3c | `detect_rate(pair_strength = TRUE)`, `"overlap"` |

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
| `rate(nat, x, new)` | rate given a link on the rows of `new` (rate models), for `p_record` and `posterior_draws()` |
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
- `hold_out_dates()` picks the same 57 dates as `R/variants/holdout.R`,
- `fit_activity()` reproduces the scripts' activities to a relative difference of 3e-5,
- full-length model 4 (4 chains, 20,000 + 20,000 iterations), on all dates and on the held-out data, reproduces the script fit: every parameter's posterior median and 95% interval agree within Monte Carlo error (e.g. tau 0.931 [0.863, 1.006] against 0.931 [0.862, 1.006]), local link probabilities correlate at 0.99 with a mean absolute difference of 0.017 (the script's median between-chain range is 0.037), log rates correlate at 0.999, and the held-out log score given the species is -0.5207 against -0.5205.


## Model 1: a block model per network

With `sharing = "none"` there is no metaweb, and every network has its own nested block model (`run_chain_none()`, `R/sampler_none.R`).
The block model is then the whole prior of a link, so there is no co-occurrence term, and pair strengths are not available.
Any detection module without a pair strength works: `detect_beta()` gives model 1 and `detect_rate()` the old variant 3b.
The networks share only the detection parameters, so their states can be updated in parallel, and `control$workers` spreads them over forked processes that keep the states between iterations.
Link probabilities are averages of the sampled links.

These states are rgraphtool's `llr_block_state()`, a simple graph, and not the latent Poisson state of the metaweb.
With a measurement that only says link or no link, the multiplicity of a link is not identified by the data, and in networks of a few species it grew without bound (above 10^5 after a few hundred sweeps in a 6 x 7 network), which also made the heat-bath updates slow.
The metaweb does not show this, but its multiplicities under a `"binary"` measurement have not been traced.

## The block model comes from rgraphtool

The metaweb is rgraphtool's `latent_poisson_block_state()` (rgraphtool >= 0.8.0), and the package holds no sampler of its own for it.
Each iteration passes the state a new measurement with `set_dyad_measurement()` and runs `sweeps` sweeps with `reconstruct_network()`.
For models 2 to 4 the measurement is `"binary"`: one log-likelihood ratio per metaweb pair, with local links and pair strengths summed out, which is the same model as the `llr_block_state()` used before.
After the switch, one chain of model 4 for 1,000 + 1,000 iterations gave the full-length parameters within its Monte Carlo error (b0 -3.38 against -3.41, tau 0.924 against 0.931, phi 0.566 against 0.567) and log rates correlated at 0.995, at the same 0.19 s per iteration.

## Model 5: a weighted metaweb (experimental)

Model 5 is model 4 with the pair strength replaced by the integer weight `w` of the metaweb link, so that a link yields specimens at rate `exp(b0 + b1 za + b2 zb) * w`.
The nested block model is then a prior on the weights as well as on the links, and the strength of a pair borrows from the pairs of the same groups, where model 4 draws every strength from one log-normal distribution.
The measurement is `"table"`: the log-likelihood of each metaweb pair at `w = 0, ..., w_max`, with its local links summed out, and rgraphtool samples the weights with heat-bath updates.
`edge_multiplicity_probabilities()` gives the conditional distribution of each weight for the Rao-Blackwellised rates and strengths.
`metaweb_links()$strength` is the posterior mean weight given a link, and the trace has `mean_weight` and `max_weight` over the pairs that co-occur somewhere.

At full length on the hedgerow data (4 chains, 20,000 + 20,000 iterations, about 235 min per chain against 125 for model 4) the chains agree, with R-hat at most 1.04 for every traced quantity:

- b1, b2, phi and r1 match model 4, and b0 drops from -3.41 to -4.39 as the weights take up the scale (mean weight 4.6).
- Local log rates correlate at 0.97 with model 4's, and the log strength of recorded pairs at 0.88.
- The held-out log score given the species is -0.531 against -0.521 for model 4, a paired difference of -0.010 (standard error 0.005) over 552 pair-dates. Model 5 predicts slightly worse.
- A weight cannot go below one, so the weakest link is `exp(b0)` and weaker pairs are read as false records. *Convolvulus arvensis* x *Melissodes lupina* has link probability 0.02 here against 0.95 in model 4.
- The largest weight among co-occurring pairs sits at 29 or 30, the cap, in most iterations. These are unrecorded pairs drawing from the prior, and the largest posterior mean weight of a recorded pair is 15.
- Pairs that co-occur nowhere have no data and no cap, and their weights are prior draws (up to about 100).

Model 4 therefore stays the model for the results (decided 3 December 2026).
Making model 5 competitive would need a finer resolution at the low end (a larger `w_max` with a lower `b0`, or a rate that grows more slowly than `w`).

## Model 6: allocated rates (experimental)

In model 4 a bee's rates over its plants are not tied to the bee's activity.
Each rate grows with the activities of both species, so a site-year's expected total grows with its number of plants as well as with its specimens, faster than the specimens themselves: small site-years are under-predicted and large ones over-predicted.
`detect_rate(..., allocation = "share")` divides each bee's rate among the plants:

    lambda_kijt = exp(b0 + b1 za_jt) * s_kit * exp(tau eta_ij),   s_kit = a_it^b2 / sum_i' a_i't^b2

with the sum over every plant of network `k`, all of them available on every date and weighted by their activity that day.
The shares of a date add up to one, so the number of plants no longer adds specimens.

Two choices keep the sampler exact:

- **The share runs over all the plants of the network, linked or not.** Over the linked plants only, the rate of a pair would depend on the links of every other pair of the bee, and the sampler sums out the links pair by pair (one log-likelihood ratio per metaweb pair). That would need joint updates of a bee's links and strengths, and a metaweb measurement that changes as the sweeps move, which rgraphtool's sweeps with a fixed measurement do not do.
- **The strengths of the other pairs enter the share at their prior mean,** `E exp(tau eta) = exp(tau^2 / 2)`, a constant absorbed by `b0`.

The share depends only on `b2` and the activities, so the model is model 4 with an offset, `-log sum_i' exp(b2 zb_i't)`, and its likelihood is still a product over the pairs.
What is approximate is the conservation, not the sampler: a bee's rates add up to `exp(b0 + b1 za)` over all the plants, but over its linked plants only in expectation over the strengths and only if it is linked to all of them.
On the hedgerow data the linked plants carry most of the share (posterior median 0.99 per bee and date, 0.70 at the 5% quantile, 0.91 on average for bees netted once in a site-year).
`b0` and `b1` stay free, so the data say how closely the rates follow the activity.

`allocation = "dilution"` is the alternative of variant 3d: model 4 with `-g (D_kt - mean D)` in `log lambda`, `D_kt = log sum_i' exp(b2 zb_i't)` (centred over the fitted pair-dates, so that `b0` stays comparable), a slope `g` with prior N(0, 2^2).
`g = 0` is model 4 and `g = 1` is the share model, so `g` measures how much allocation the data want.

The rate is computed in one place, the module's `rate(nat, x, new)`, which serves the sampler (`link`, `conditional`, `rate_base`), `predict_dates()` (through `p_record`) and `posterior_draws()`, the stored draws with the rate of every fitted pair-date that `R/expected_specimens.R` uses.
Without an allocation the detection object, the module and every result are as before: fits of models 1 to 5 on the test data are identical to the last bit.

Short runs on the hedgerow data (4 chains of 3,000 + 1,000 iterations, against model 4 run the same way; not yet run at full length):

| | Model 4 | Model 6 (share) |
|---|---|---|
| Log score given the species | -0.521 | -0.519 |
| Paired difference | | +0.003 (se 0.005; site-year bootstrap -0.007 to +0.014) |
| Unconditional log score | -0.141 | -0.141 |
| AUC given the species | 0.833 | 0.834 |
| New / repeat records predicted (78 / 214) | 69 / 184 | 68 / 186 |
| b1, b2, tau, phi | 0.83, 0.87, 0.94, 0.56 | 1.02, 0.98, 1.22, 0.65 |
| Expected / recorded links | 3.5 | 3.9 |
| Site-year totals inside the 90% predictive interval | 86% | 95% |
| Expected / recorded per site-year | 0.39 to 1.90 | 0.51 to 1.66 |
| r(log expected / recorded, log pairs) | 0.65 | 0.20 |
| Expected / recorded, bees netted once / 30+ times | 1.51 / 0.94 | 1.32 / 0.79 |

- The shrinkage of site-year totals is gone: b1 goes to 1, and the totals no longer track the number of pairs.
- What remains is per bee, and comes from the activities: summed over a site-year's dates, the bee activities themselves give 1.27 times the specimens of bees netted once and 0.89 times those of bees netted 30 or more times, because the activity model pools each bee-site-year towards its species. Model 6 follows the activities, so it inherits this (*Halictus tripartitus* in MullerB.2013: 437 netted, activity 172, model 6 199, model 4 344).
- With `allocation = "dilution"` (same run length) the data put g at 0.89 (95% interval 0.84 to 0.95, the four chains within 0.006): nearly the full share. It predicts held-out dates as well as model 4 (-0.522, AUC 0.829), and leaves some of the dependence on the number of pairs (r = 0.46, 95% of the totals inside their interval).
- Held-out dates are predicted equally well. The counts are less overdispersed (phi 0.65 against 0.56) and strengths spread more (tau 1.22 against 0.94).
- Smaller rates per pair in site-years with many plants make an unrecorded link cheaper, so model 6 infers more links (93% connectance among recorded species against 83%). Weak links are decided mostly by the prior in both models.
- `r1`, `mu` and `sigma` mix poorly in both models at this length (between-chain range of the chain medians of r1: 3.5 in model 4, 0.9 in model 6; at full length model 4's chains agree on r1 = 3.3 to 3.8).

## Not yet in the package

1. **Covariates in the activity model** (the floral surveys of variants 3a, 3e, 4a). For now such activities are fitted outside and passed with `as_activity()`.
2. **Variant 3d and the link-penalty scan.** Variant 3b is `latent_model(detect_rate(), sharing = "none")`, not yet run at full length.
3. **Plots.** The explainer's `draw_bip()` and `rgt_weighted()` and rgraphtool's hierarchy and matrix views should become `plot()` methods of a fit.
4. **Bootstrap comparison of models** on held-out dates (paired differences by network).
5. **Convergence summaries** (R-hat, effective sample size) in `print()`.
6. **Speed.** The sampler is the scripts' code. Model 4 computes the likelihood at all 15 nodes twice per iteration, and reusing it is the first thing to try.

## Open decisions

- **Name.** `latentweb` is a placeholder.
- **Dependencies.** The package uses base R, lme4 and rgraphtool only, and returns plain data frames.
- **Chains.** `fit_latent()` forks one process per chain. For one process per chain on a cluster, run `fit_latent(..., chain_ids = k)` in each and combine with `c()`.
- **Stored draws.** A fit keeps link probabilities for every `store_every`-th iteration for prediction, which dominates its size at full length (about 10 MB in memory per 100 stored draws per chain here).
- **Scripts.** The analysis now calls the package: `R/model_1.R` to `R/model_6.R` each define a model and run it through `R/run_model.R`. The scripts the analysis started with are kept in `R/variants/` for the fits the package does not cover.
