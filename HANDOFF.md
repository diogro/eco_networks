# Hand-off: latent plant–pollinator networks

Status at 1 December 2026. Branch `latent-networks` of this repo. It needs
rgraphtool 0.7.2 from branch `llr-state` of the rgraphtool repo, which is
not yet merged into rgraphtool `main`.

## Goal

The data are the Yolo County hedgerow plant–pollinator networks analysed in
Palumbo Gaiarsa et al. 2025 (*Ecology*, e70119; the paper and its code are
in `original paper/`): 129 site-years, each one hedgerow or field margin in
one year, and 9,971 netted bee specimens. The aim is to treat each recorded
network as a noisy observation of a latent network and reconstruct that
latent network, using rgraphtool's bipartite observation models (Peixoto
2018, *PRX* 8:041011). The eventual question is whether the paper's
conclusions about community assembly survive once missed interactions are
accounted for: assembling sites converge on mature ones in network
structure while species roles stay stable.

The old notebook-based analysis was deleted on purpose. It used graph-tool
without proper bipartite support.

## Where things are

| What | Where |
|---|---|
| Specimen table (source of everything) | `data/spec.Rdata` (`spec`: one row per specimen; `SiteYear`, `Site`, `Date`, `JulianDate`, `GenusSpecies` = bee, `PlantGenusSpecies`) |
| Published network weights (used only as a check) | `data/all_networks_years_2020.Rdata` |
| Report: all results, figures, interpretation | `reports/latent_networks.Rmd`; render to `reports/latent_networks.html` (not committed, about 10 MB) |
| Paper and its code | `original paper/` (untracked) |
| All model outputs | `data/*/` (all ignored by git; regenerate with the commands below) |

## Pipeline

Run every script from the repo root.

| Step | Script | Output | Time |
|---|---|---|---|
| Bipartite graphs per site-year | `R/read_networks.R` (sourced by the others) | in memory: `nets_rgt`, `net_meta` | seconds |
| Per-network model (superseded) | `R/reconstruct_networks.R` | `data/reconstruction/` | — |
| 1. Pooled Beta detection | `R/reconstruct_pooled.R chain k` / `combine` | `data/reconstruction_pooled/` | about 24 min per chain, 100 workers |
| Activity models | `R/abundance.R` | `data/abundance/` | about 30 s |
| 2. Abundance-driven detection | `R/reconstruct_abundance.R chain k` / `combine` | `data/reconstruction_abundance/` | about 44 min per chain, 100 workers |
| 3. Metaweb + co-occurrence + density | `R/reconstruct_metaweb.R chain k` / `combine` | `data/reconstruction_metaweb/` | about 24 min per chain, one process |
| 4. Model 3 + pair interaction strength | `R/reconstruct_metaweb_pair.R chain k` / `combine` | `data/reconstruction_metaweb_pair/` | about 45 min per chain, one process |
| Held-out-date check | `ECO_HOLDOUT=1` for all of the above, then `R/holdout_check.R` | `data/*_holdout/`, `data/holdout_check/` | as above |

Each model runs 4 chains. Launch them in parallel, then `combine`:

```
for k in 1 2 3 4; do Rscript R/reconstruct_metaweb.R chain $k & done; wait
Rscript R/reconstruct_metaweb.R combine
Rscript -e 'rmarkdown::render("reports/latent_networks.Rmd")'
```

The report reads the combined outputs of every model, so all of them must
exist before it will render. `ECO_WORKERS` sets the number of fork workers
for models 1–2 (default 100). The machine has 448 cores, so 2 × 4 chains at
50 workers fit side by side. In held-out mode (`R/holdout.R`), one random
date (fixed seed) is dropped from each of the 57 site-years with ≥ 4 dates.
The activity model still predicts activity on the dropped date, without
seeing its counts.

## Models

Shared across models:
- Nodes are the species recorded in a site-year.
- Every plant × bee pair is a dyad, measured once per sampling date.
- The false-positive rate is fixed at q = 10⁻⁴ per date, because netted
  specimens are direct records.
- Latent networks have a nested bipartite SBM prior with type-pure groups.

1. **Pooled Beta.** Each pair's missed rate per date is p ~ Beta(α, β),
   integrated out. α and β are learned jointly over all networks.
   Posterior: Beta(8.7, 1.5), mean missed rate 0.86.
2. **Abundance-driven detection.** A real link is recorded on date t with
   d = 1 − exp(−exp(b₀ + b₁ z(log bee activity) + b₂ z(log plant visitation))).
   Activities come from Poisson-lognormal GLMMs (lme4, `nAGQ = 0`) with
   species-specific quadratic seasonal curves. The per-dyad likelihood ratio
   goes to rgraphtool through `llr_block_state()`.
3. **Metaweb.** One latent metaweb M (SBM) covers all 119 plants × 130 bees.
   A local link needs M = 1; it is then realised with
   logit ρ = u_k + r₁ log(overlap), where overlap is the Bhattacharyya
   coefficient of the two species' activity profiles over the sampled dates,
   and u_k ~ N(μ, σ²) is the network's density. Local links are integrated
   out when M is sampled. Detection is as in model 2.
4. **Pair strength.** Model 3 plus τ·η_ij in log λ. η_ij is shared by a
   species pair across site-years, with a discrete standard-normal prior on
   15 Gauss–Hermite nodes, so it can be summed out exactly.

## Results so far

| | 1. Pooled Beta | 2. Abundance | 3. Metaweb | 4. + pair strength |
|---|---|---|---|---|
| Inferred ÷ recorded links (2,743 recorded) | 2.5 | 3.8 | 3.2 | 3.6 |
| Connectance among recorded species | 61% | 90% | 76% | 86% |
| Detection (b₀, b₁, b₂) | — | −3.38, 0.63, 0.67 | −3.18, 0.57, 0.66 | −3.51, 0.60, 0.72 (τ = 0.74) |
| Held-out: new records predicted (actual 78) | 204 | 198 | 172 | 157 |
| Held-out: AUC for new pairs | 0.69 | 0.88 | 0.90 | 0.90 |
| Held-out: repeat records predicted (actual 214) | 242 | 254 | 272 | 282 |
| Held-out: log score per pair, all pairs | −0.191 | −0.146 | −0.142 | −0.140 |

For comparison, the observed network itself, with recorded pairs taken as
certain links and nothing else, scores −0.221. It predicts 0.4 new records
and 254 repeats.

What has been learned:
- **Detection depends strongly on abundance.** Doubling a bee's activity
  multiplies its recording rate by about 1.5. The abundance models reproduce
  how repeat records rise with activity; the Beta model can't.
- **The density of the latent networks is not credible yet.** At the
  detection levels fitted, abundance alone almost explains which
  co-occurring pairs get recorded. Detection level (b₀) and density trade
  off, and nothing pins the level down.
- **Sampling effort is per species, not per date** (report section 13). The
  gap between inferred and recorded links shrinks to 1 as the specimens of a
  pair's rarer species increase, in every model. Per network it grows with
  the number of dates, because extra dates bring in rare species.
- **The held-out check** (report section 14):
  - The abundance-based models know *which* new pairs will turn up
    (AUC about 0.9).
  - All models predict 2.2–2.6× too many new records.
  - Pairs seen once are over-predicted by about 30%, while pairs seen
    repeatedly are predicted well.
  - The b₀ shift after removing a date (about 0.33) is mostly centring. b₀
    sits at the mean log activity, which changes when dates are removed. At
    a fixed activity, the log detection rate moves by only 0.14.
  - 173 of the 465 held-out records involve a species not seen on the other
    dates. No model can predict those.
- **Assembly.** Unrestored sites yield fewer specimens and show higher
  recorded connectance. Recorded connectance falls as hedgerows age, while
  inferred connectance stays roughly flat. Part of the apparent structural
  change during assembly may be sampling, not ecology. This has not been
  tested on the paper's own metrics yet.

**Model 4 (pair strength, report section 15):**
- Strengths vary moderately: τ = 0.74, so one SD multiplies a pair's rate
  by about 2.1.
- Held-out predictions improve only a little (157 new records predicted
  against 78 actual), and repeats get slightly worse.
- The networks get *denser* (86%): if some pairs are weak, more links can
  hide. Pair heterogeneity is not the main cause of the over-prediction.
- Even the observed network over-predicts repeat records by 19%, so the
  remaining error sits in detection on the held-out date itself. The likely
  cause is date-to-date variation in catches (weather, netting conditions),
  which the seasonal activity curves can't capture. Since detection is
  concave in the rate, ignoring that variation overstates detection.

## Open problems and next steps

1. **Site × date effect on detection.** Add a random effect shared by every
   pair on a sampling date to log λ. It is the most likely fix for the
   held-out over-prediction, and the next thing to test with
   `R/holdout_check.R`.
2. **Decide the target.** With interaction strengths that differ between
   pairs, binary link existence is close to unidentifiable. A weighted
   latent network of interaction rates is probably the right object;
   rgraphtool's latent Poisson multigraph models fit that.
3. **Recompute the paper's analyses on posterior network samples.** These
   are the dissimilarity and structure metrics (muritz network alignment, in
   `original paper/bernibra-…`) and species roles. Check whether the
   convergence of assembling to mature sites survives under models 2–4.
   Comparisons of network shape should be more robust than connectance.
4. **Floral data.** Plant visitation stands in for floral abundance, which is
   circular. The lab's quadrat records would give an independent plant-side
   detection covariate, and would help with the density–detection
   trade-off. These are per species, presence in 50 m² per site-date
   (Kremen, M'Gonigle & Ponisio 2018, *Front. Ecol. Evol.* 6:170). The
   public repo `leithen/hedgerow_traits` only has site summaries, so ask
   L. Ponisio or C. Kremen.
5. **Missing species.** A third of new records involve unseen species. A
   species-occupancy layer, with nodes outside the recorded set, would be
   needed to address that.
6. **Mixing.** Pair-level metaweb probabilities differ between chains (36%
   of metaweb pairs by more than 0.2 in model 3; 22% of local pairs in
   model 4). Use longer runs or more sweeps
   before relying on individual metaweb pairs.
7. **Activity model.** The plant model over-predicts mid-range totals by
   about 1.5× with `nAGQ = 0`. Refitting with `nAGQ = 1` (Laplace) is a
   cheap check.
8. **rgraphtool housekeeping.** Merge `llr-state` (0.7.2: `llr_block_state()`,
   `set_dyad_llr()`, tests in `tests/testthat/test-uncertain-llr.R`; the
   full suite passes) into `main`, and run `R CMD check`.

## Practical notes

- **Pushing.** The HTTPS remote fails for this repo; push with
  `git push git@github.com:diogro/eco_networks.git latent-networks`.
  rgraphtool's `origin` is already SSH.
- **Report conventions.**
  - The report grows by appending sections; earlier sections are left as
    they were, and corrections are made where the error is.
  - The palette is defined in the `packages` chunk. The first three
    categorical colours were validated for colour-vision deficiency; a
    contrast warning means every chart also needs a legend or labels.
- **Chain diagnostics.** Each chain writes a log every 1,000 iterations to
  `data/<dir>/chain_k.log`. R-hat helpers and convergence tables are in the
  report.
- **Old per-network script.** `R/reconstruct_networks.R` keeps
  `measured_state()`, which the pooled sampler uses. Its own results are
  superseded.
