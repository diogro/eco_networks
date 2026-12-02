# Hand-off: latent plant–pollinator networks

Status at 2 December 2026. Branch `latent-networks` of this repo. It needs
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
| Specimen table used by every model (netted bees only) | `data/spec.Rdata` (`spec`: one row per specimen; `SiteYear`, `Site`, `Date`, `JulianDate`, `GenusSpecies` = bee, `PlantGenusSpecies`) |
| Complete specimen table, with pan traps (pans not used by any model) | `data/specimens-complete.csv` |
| Floral quadrat surveys (bloom presence used by model 3) | `data/veg-complete.RData` (`dd`); cleaned in `data/independent/` |
| Published network weights (used only as a check) | `data/all_networks_years_2020.Rdata` |
| Report: all results, figures, interpretation | `reports/latent_networks.Rmd`; render to `reports/latent_networks.html` (ignored by git, about 14 MB) |
| Paper and its code | `original paper/` (untracked) |
| Field sampling protocol, 2014 | `sampling_protocol_2014.doc` (untracked; summarised below) |
| All model outputs | `data/*/` (all ignored by git; regenerate with the commands below) |

## Pipeline

Run every script from the repo root. The report is built around three
models, each adding one thing to the one before; the other fits are
variants kept for its section 9.

| Step | Script | Output | Time per chain |
|---|---|---|---|
| Bipartite graphs per site-year | `R/read_networks.R` (sourced by the others) | in memory: `nets_rgt`, `net_meta` | seconds |
| Floral surveys and pan traps, cleaned | `R/independent_abundance.R` | `data/independent/` | seconds |
| Activity models | `R/abundance.R`; `ECO_FLORAL=1` adds bloom presence to the plant model | `data/abundance/`, `data/abundance_floral/` | 30 s in all |
| **1. Pooled Beta** | `R/reconstruct_pooled.R` | `data/reconstruction_pooled/` | 24 min, 100 workers |
| **2. Metaweb** (Beta detection) | `R/reconstruct_metaweb_beta.R` | `data/reconstruction_metaweb_beta/` | 12 min, one process |
| **3. Metaweb + abundance** (bloom presence in the plant activity) | `ECO_FLORAL=1 ECO_ITER_SCALE=2 R/reconstruct_metaweb.R` | `data/reconstruction_metaweb_floral/` | 47 min, one process |
| Variant 3a: model 3 with visitation only | `R/reconstruct_metaweb.R` | `data/reconstruction_metaweb/` | 24 min, one process |
| Variant 3b: no metaweb | `R/reconstruct_abundance.R` | `data/reconstruction_abundance/` | 44 min, 100 workers |
| Variant 3c: 3a + pair strength | `R/reconstruct_metaweb_pair.R` | `data/reconstruction_metaweb_pair/` | 45 min, one process |
| Variant 3d: 3a + site × date effect | `R/reconstruct_metaweb_date.R` | `data/reconstruction_metaweb_date/` | 36 min, one process |
| Variant 3e: model 3 + pair strength | `ECO_FLORAL=1 ECO_ITER_SCALE=2 R/reconstruct_metaweb_pair.R` | `data/reconstruction_metaweb_pair_floral/` | 85 min, one process |
| **4. Interaction rates** (weighted; 3e fitted to specimen counts) | `ECO_COUNTS=1 ECO_FLORAL=1 ECO_ITER_SCALE=2 R/reconstruct_metaweb_pair.R` | `data/reconstruction_metaweb_count_floral/` (`rate` in `pairs.csv`, `strength` in `metaweb.csv`) | 110 min, one process |
| Link-penalty scan on 3b | `R/reconstruct_penalty.R chain k c`, then `R/penalty_scan.R` (after the held-out check) | `data/reconstruction_penalty_<c>_holdout/`, `data/holdout_check/penalty_scan.csv` | 8 min (short runs), 50 workers |
| Held-out-date check | `ECO_HOLDOUT=1` for all of the above, then `R/holdout_check.R` | `data/*_holdout/`, `data/holdout_check/` | as above |
| Bloom presence vs quadrat count vs netting | `R/floral_vs_visitation.R` | `data/holdout_check/floral_*.csv` | seconds |

Every model script takes `chain <k>` and `combine`; each model runs 4
chains. `ECO_ITER_SCALE=k` multiplies the burn-in and sampling of
the metaweb scripts and must be given to their `combine` too. With
`ECO_FLORAL=1` every script reads and writes `<dir>_floral`, so the fits
without the surveys stay in place. The full command list is in the last
section of the report; `./run_all.sh` runs the whole pipeline and renders
the report (about 3 h on 448 cores). The report reads the combined outputs
of every fit above, so all must exist before it renders. `ECO_WORKERS`
sets the fork workers of `reconstruct_pooled.R` and
`reconstruct_abundance.R` (default 100). In held-out mode (`R/holdout.R`),
one random date (fixed seed) is dropped from each of the 57 site-years with
≥ 4 dates.

`R/reconstruct_metaweb_beta.R` takes its table of local pairs from
`R/reconstruct_metaweb.R`, so it needs `data/abundance/` to exist although
the model does not use abundance.

The older `data/reconstruction_abundance_floral*/` folders hold a retired
fit (variant 3b with a floral count term); nothing reads them.

## Models

Shared across models:
- Nodes are the species recorded in a site-year.
- Every plant × bee pair is a dyad, measured once per sampling date.
- The false-positive rate is fixed at q = 10⁻⁴ per date.
- Latent networks have a nested bipartite SBM prior with type-pure groups.

1. **Pooled Beta.** One SBM per site-year. Each pair's missed rate per date
   is p ~ Beta(α, β), integrated out; α and β are shared.
2. **Metaweb.** One latent metaweb M (SBM) over all 110 plants × 130 bees.
   A local link needs M = 1 and is then realised with probability ρ_k,
   logit ρ_k ~ N(μ, σ²). Detection as in model 1.
3. **Metaweb + abundance.** Metaweb as in model 2; local links with
   logit ρ = u_k + r₁ log(overlap), overlap being the Bhattacharyya
   coefficient of the two species' activity profiles. A real link is
   recorded on date t with
   d = 1 − exp(−exp(b₀ + b₁ z(log bee activity) + b₂ z(log plant activity))).
   Activities come from Poisson-lognormal GLMMs (lme4, `nAGQ = 0`) of netted
   counts; the plant model has bloom presence (the plant was in at least
   one quadrat of the date's floral survey) and "no survey" as fixed
   effects. Chains run twice the default length.

4. **Interaction rates (weighted).** Model 3 plus τ·η_ij in log λ, η_ij ~
   N(0, 1) a strength per species pair shared across site-years (15
   Gauss–Hermite nodes, summed out), fitted to the number of specimens per
   date: given a link n ~ NegBin(mean λ, shape φ); without one
   n ~ Poisson(q). Outputs the local rate E[A λ̄] (expected specimens per
   sampling date) and the metaweb strength E[exp(τη) | M = 1].

Variants (report section 10): 3a is model 3 without bloom; 3b drops the
metaweb and co-occurrence (one SBM per site-year); 3c adds the pair
strength to 3a; 3d adds δ_kt ~ N(0, ω²) in log λ, shared by every pair on
a site-date; 3e is model 4 fitted to recorded / not recorded. 3a–3d use
visitation-only plant activity.

Models 3–4 and the variants pass a per-dyad log-likelihood ratio to
rgraphtool through `llr_block_state()`. Model 4's weights live outside the
block model; putting them inside needs rgraphtool work (milestone 15 of
its `ROADMAP.md`, on its local branch `latent-poisson`, not committed).

## Results so far

Held-out scores are **given that both species of a pair were netted on the
held-out date** (`summary_conditional.csv`): 552 of the 4,980 pairs, with
all 292 of the held-out records that involve known species. The prediction
p is conditioned as p / (p + (1 − p) A B), A (B) the chance that the bee
(plant) is recorded with another partner (`p_given_caught()` in
`R/holdout.R`). The other 173 held-out records involve a species not seen
on the other dates and cannot be predicted by any of the models.

| | 1. Pooled Beta | 2. Metaweb | 3. Metaweb + abundance | 4. Interaction rates | 3a. visitation only | 3b. no metaweb | 3c. 3a + pair | 3d. 3a + date | 3e. 3 + pair |
|---|---|---|---|---|---|---|---|---|---|
| Inferred ÷ recorded links (2,742 recorded) | 2.6 | 2.1 | 3.2 | 3.5 | 3.2 | 3.8 | 3.6 | 3.5 | 3.7 |
| Connectance among recorded species | 62% | 49% | 76% | 83% | 77% | 90% | 87% | 83% | 88% |
| New records predicted (actual 78) | 48 | 48 | 77 | 71 | 74 | 85 | 69 | 82 | 72 |
| Repeat records predicted (actual 214) | 131 | 130 | 184 | 183 | 185 | 177 | 188 | 189 | 187 |
| Log score per pair | −0.718 | −0.711 | −0.580 | −0.537 | −0.559 | −0.582 | **−0.521** | −0.558 | −0.542 |
| AUC | 0.73 | 0.74 | 0.77 | 0.82 | 0.79 | 0.76 | **0.83** | 0.79 | 0.81 |
| Unconditional log score, all 4,980 pairs | −0.191 | −0.188 | −0.139 | **−0.136** | −0.142 | −0.146 | −0.141 | −0.148 | −0.136 |

The observed network (recorded pairs as the only links, model 3's
detection) scores −1.414 given the species (−0.221 unconditionally).

What has been learned:
- **The old over-prediction was a species problem.** Unconditionally every
  model predicted 2.2–2.6× too many new records. Model 3 puts only 43% of
  its predicted records on pairs whose species both turned up; given the
  species it predicts 77 new records against 78.
- **Models 1 and 2 under-predict given the species** (48 new, 131
  repeats): Beta detection is the same on every date. Activity-driven
  detection is what makes the conditional predictions right.
- **Pair strengths are the largest gain** (3a → 3c, 3 → 3e: about +0.04
  in log score). Fitting them to counts (model 4) adds a little more.
- **Counts are very overdispersed** (φ ≈ 0.56); τ ≈ 0.94 in model 4.
- **Unrecorded links are weak.** In model 4 they are 71% of the links but
  19% of the expected interaction rate (median rate 0.034 specimens per
  date, against 0.32 for recorded links). The rates agree between chains
  (median chain range 0.003) though the binary densities do not.
- **Bloom helps predict species, not links.** Unconditionally model 3
  beats 3a (−0.139 against −0.142); given the species it is worse (−0.580
  against −0.559), and 3e is worse than 3c.
- **Dense networks are supported.** Given the species, the link penalty
  (networks near the recorded ones) predicts 21 new records at c = 1
  against 78, and scores worse at every c.
- **Bloom presence is enough; quadrat counts add little.** A known link is
  recorded on 44–56% of dates when its plant is in a quadrat and on 19%
  when it is in none. Netting on other dates cannot stand in for the
  survey.
- **Repeat records are under-predicted by every activity model** (about
  184 against 214), pair strengths included. Possibly the independence
  assumption of the conditioning.
- **Sampling effort is per species, not per date** (report section 7).
- **Date effects (3d)** are real (ω = 0.54) and do not help. The mean date
  effect of a site-year falls with its size (r = −0.80 with log
  specimens), which points to dilution.
- **Mixing.** Detection parameters, τ, φ and model 4's rates mix well;
  r₁, σ and pair-level metaweb probabilities do not (model 3: R-hat 1.17
  for the metaweb link count; 30% of metaweb pairs differ by more than 0.2
  between chains).
- **Assembly.** Connectance falls slightly with hedgerow age, recorded or
  inferred, but only clearly under model 1. The paper's own metrics have
  not been recomputed.

## Open problems and next steps

1. **Species occupancy.** Whether a known species turns up on a date is
   not modelled. An occupancy layer would complete the model, allow
   unconditional scoring, and may be the right place for bloom.
2. **Weighted networks in rgraphtool.** Milestone 15 of rgraphtool's
   `ROADMAP.md` (local branch `latent-poisson`): a latent Poisson
   multigraph state with a per-dyad measurement of the multiplicity
   (counts per occasion with exposures), bipartite types, and multiplicity
   marginals. It would put model 4's weights under the block-model prior.
3. **Recompute the paper's analyses on posterior network samples**
   (dissimilarity, muritz alignment in `original paper/bernibra-…`, species
   roles), under models 3 and 4, binary and weighted.
4. **Dilution.** Test a detection term for the number of species or
   specimens active on the site-date (lead from variant 3d).
5. **Rest of the new data.** Still unused: plants that flowered in the
   quadrats but were never netted (outside the networks so far); the cover
   scores, which need the lab to say which years use which scale; the pan
   traps (a per-species conversion and the unidentified *Dialictus* would
   be needed, and netting predicts better).
6. **Mixing** of pair-level metaweb probabilities, r₁ and σ in models 3–4.
7. **Activity model.** Refit with `nAGQ = 1`.
8. **rgraphtool housekeeping.** Merge `llr-state` (0.7.2) into `main` and
   run `R CMD check`.

## Practical notes

- **Pushing.** The HTTPS remote fails for this repo; push with
  `git push git@github.com:diogro/eco_networks.git latent-networks`.
  rgraphtool's `origin` is already SSH.
- **Report conventions.**
  - The report reads linearly: summary, data, one section per model in
    order (with the activity models before model 3), cross-model checks,
    variants, assembly, open problems, one Reproducing section. It shows
    four models; a fit that does not join the main line goes in the
    variants section (10) as a row of its table and one bullet. A new main
    model goes in at its place, and the summary and the roadmap table
    (section 2) are updated with it.
  - Colours per model are in `pal_model`, and the held-out labels of the
    four models in `ho_lab` (both in the `packages` chunk). Model 4's
    brown was chosen with the dataviz palette validator: no fourth
    categorical hue passes all-pairs with the first three.
  - Held-out numbers in the text are the conditional scores (`ho_get`,
    `sc_get`); `sm_get` reads the unconditional ones.
- **Chain diagnostics.** Each chain writes a log every 1,000 iterations to
  `data/<dir>/chain_k.log`. R-hat helpers and convergence tables are in the
  report.
- **Old per-network script.** `R/reconstruct_networks.R` keeps
  `measured_state()`, which the pooled sampler uses. Its own results are
  superseded.
