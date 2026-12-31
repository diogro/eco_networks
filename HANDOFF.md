# Hand-off: latent plant–pollinator networks

Status at 5 December 2026. Branch `latent-networks` of this repo. The models
are fitted with the latentweb package, in its own repo beside this one
(`../latentweb`), which needs rgraphtool 0.10.0 (on rgraphtool `main`).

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
| Floral quadrat surveys (bloom presence used by variants 3a, 3e, 4a only) | `data/veg-complete.RData` (`dd`); cleaned in `data/independent/` |
| Published network weights (used only as a check) | `data/all_networks_years_2020.Rdata` |
| Report: all results, figures, interpretation | `reports/latent_networks.Rmd`; render to `reports/latent_networks.html` (ignored by git, about 14 MB) |
| Lecture-style walk-through of models 1–4 (diagrams, equations, network figures drawn with rgraphtool) | `reports/model_explainer.Rmd`; render to `reports/model_explainer.html` (about 8 MB). Needs the fits of models 1–4. |
| Paper and its code | `original paper/` (untracked) |
| Field sampling protocol, 2014 | `sampling_protocol_2014.doc` (untracked; summarised below) |
| The models as a package | `../latentweb`, a separate repo (`README.md`, `DESIGN.md`); install with `R CMD INSTALL ../latentweb` |
| All model outputs | `data/*/` (all ignored by git; regenerate with the commands below) |

## Pipeline

Run every script from the repo root. The report is built around four
models, each adding one thing to the one before. Each has one script that
defines the model and fits it with latentweb, one chain per process.

| Step | Script | Output | Time per chain |
|---|---|---|---|
| The data as latentweb objects, site-year table | `R/data.R` (sourced by the others; `R/plant_names.R` merges plant synonyms) | in memory | seconds |
| Records and activities, all dates and held-out design | `R/activity.R` | `data/activity/all.rds`, `holdout.rds` | 40 s in all |
| **1. Pooled Beta** | `R/model_1.R` | `data/model_1/` | see the report; `ECO_WORKERS` cores (default 8) |
| **2. Metaweb** (Beta detection) | `R/model_2.R` | `data/model_2/` | one core |
| **3. Metaweb + abundance** | `R/model_3.R` | `data/model_3/` | one core |
| **4. Interaction rates** (weighted; the model for the results) | `R/model_4.R` | `data/model_4/` | about 2 h, one core |
| 5. Weighted metaweb (experimental, explainer only) | `R/model_5.R` | `data/model_5/` | about 4 h, one core |
| 6. Allocated rates (candidate to replace model 4, not decided) | `R/model_6.R` | `data/model_6/` | about 10% longer than model 4 |
| Held-out scores of every model, variants included | `R/holdout_scores.R` | `data/holdout/` | seconds |
| Heatmap and networks of every site-year, one PDF per model (model 4 weighted, viridis) | `R/network_figures.R` (figures in `R/network_plots.R`, shared with the report) | `figures/networks/model_<n>.pdf` | 4 min for all four |
| Expected against recorded specimens per site-year, with posterior and predictive 90% intervals | `R/expected_specimens.R [model]` (default `model_4`; needs the model's chains) | `figures/expected_specimens*.pdf`, `.csv` | seconds |
| Expected realised links and connectance, at each site-year's effort and at a common effort of m dates; connectance against effort (1× to 10× own, 1 to 30 dates) and by link strength | `R/realised_links.R [model]` (needs the chains) | `figures/realised_links*.pdf`, `.csv` | 16 s per model |
| Species occupancy layer and unconditional held-out scores | `R/occupancy.R` (does not need latentweb) | `data/occupancy/`, `figures/occupancy_*.pdf` | 5 min |
| The paper's dissimilarity analyses on the recorded and latent weighted networks | `R/assembly.R [draws] [workers] [models]` (needs glmmTMB, clue, bmotif) | `data/assembly/`, `figures/assembly.pdf` | 4 min, 6 cores |
| Fits read back with the study's names | `R/results.R` (`read_model("model_3")`, `read_activity()`), sourced by both reports | in memory | seconds |

Every model script takes `chain <k> [holdout]` and `combine [holdout]`
(`R/run_model.R`), and each model runs 4 chains of 20,000 warm-up and
20,000 kept iterations. With `holdout` the fit goes to
`data/model_<n>_holdout/`: one random date (fixed seed) is dropped from
each of the 57 site-years with ≥ 4 dates, and `combine` scores the model on
those dates. `combine` writes `results.rds`, the only file the reports
read. `./run_all.sh` runs the whole pipeline and renders both reports.

The variants of the report's section 9 (3a–3e, 4a, the link-penalty scan,
the floral and pan-trap checks) are fitted with the scripts the analysis
started with, kept unchanged in `R/variants/`. They source one another,
switch behaviour through `ECO_HOLDOUT`, `ECO_FLORAL`, `ECO_COUNTS` and
`ECO_ITER_SCALE`, and write CSV folders (`data/reconstruction_*/`,
`data/abundance*/`, `data/holdout_check/`). `R/variants/run_variants.sh`
runs them all. `R/holdout_scores.R` adds their held-out scores to its
tables, so the report needs both sets of outputs.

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
   counts (plants: visits received). Chains run twice the default length.
   The floral survey is not used: bloom presence improves predictions of
   which plants are netted on a date but not of their links (variant 3a).

4. **Interaction rates (weighted).** Model 3 plus τ·η_ij in log λ, η_ij ~
   N(0, 1) a strength per species pair shared across site-years (15
   Gauss–Hermite nodes, summed out), fitted to the number of specimens per
   date: given a link n ~ NegBin(mean λ, shape φ); without one
   n ~ Poisson(q). Outputs the local rate E[A λ̄] (expected specimens per
   sampling date) and the metaweb strength E[exp(τη) | M = 1].

6. **Allocated rates.** Model 4 with each bee's rate divided among the
   plants of the site-year on the date:
   log λ_kijt = b₀ + b₁ z(log a_jt) + log s_kit + τ η_ij, with
   s_kit = a_it^b₂ / Σ_i′ a_i′t^b₂ over the plants i′ of site-year k. The
   share runs over all the plants, linked or not, and the other pairs'
   strengths enter at their prior mean, so the likelihood is still a
   product over pairs and model 4's sampler runs unchanged
   (`detect_rate(allocation = "share")`; `"dilution"` has a free slope g,
   0 for model 4 and 1 for the share, estimated at 0.89 in a
   3,000 + 1,000 run). See `../latentweb/DESIGN.md` and the explainer.

Variants (report section 9): 3a is model 3 with bloom presence (the plant
was in at least one quadrat of the date's floral survey, plus a "no survey"
term) in the plant activity; 3b drops the metaweb and co-occurrence (one
SBM per site-year); 3c is model 4 fitted to recorded / not recorded; 3d
adds δ_kt ~ N(0, ω²) in log λ, shared by every pair on a site-date; 3e and
4a are 3c and model 4 with bloom.

Models 2–4 pass a per-pair log-likelihood ratio to rgraphtool's
`latent_poisson_block_state()` as a `"binary"` measurement. Model 1 and the
variants use `llr_block_state()`, a simple graph (see `../latentweb/DESIGN.md`
for why model 1 does). Model 4's weights live outside the block model.
Model 5 puts them inside (rgraphtool milestone 15, done in 0.8.0): it
predicts held-out dates slightly worse than model 4 (−0.531 against −0.521
given the species) and takes twice as long, so model 4 stays the model for
the results (decided 3 December 2026).

## Results so far

Held-out scores are **given that both species of a pair were netted on the
held-out date** (`summary_conditional.csv`): 552 of the 4,980 pairs, with
all 292 of the held-out records that involve known species. The prediction
p is conditioned as p / (p + (1 − p) A B), A (B) the chance that the bee
(plant) is recorded with another partner (`score_heldout()` in latentweb, after `p_given_caught()` in
`R/variants/holdout.R`). The other 173 held-out records involve a species not seen
on the other dates and cannot be predicted by any of the models.

| | 1. Pooled Beta | 2. Metaweb | 3. Metaweb + abundance | 4. Interaction rates | 3a. 3 + bloom | 3b. no metaweb | 3c. 3 + pair | 3d. 3 + date | 3e. 3c + bloom | 4a. 4 + bloom |
|---|---|---|---|---|---|---|---|---|---|---|
| Inferred ÷ recorded links (2,742 recorded) | 2.6 | 2.1 | 3.2 | 3.5 | 3.2 | 3.8 | 3.6 | 3.5 | 3.7 | 3.5 |
| Connectance among recorded species | 62% | 49% | 77% | 83% | 76% | 90% | 87% | 83% | 88% | 83% |
| New records predicted (actual 78) | 48 | 48 | 74 | 69 | 77 | 85 | 69 | 82 | 72 | 71 |
| Repeat records predicted (actual 214) | 131 | 130 | 185 | 184 | 184 | 177 | 188 | 189 | 187 | 183 |
| Log score per pair | −0.718 | −0.711 | −0.559 | **−0.521** | −0.580 | −0.582 | **−0.521** | −0.558 | −0.542 | −0.537 |
| AUC | 0.73 | 0.74 | 0.79 | **0.83** | 0.77 | 0.76 | **0.83** | 0.79 | 0.81 | 0.82 |
| Unconditional log score, all 4,980 pairs | −0.191 | −0.188 | −0.142 | −0.141 | −0.139 | −0.146 | −0.141 | −0.148 | **−0.136** | **−0.136** |

The observed network (recorded pairs as the only links, model 3's
detection) scores −1.402 given the species (−0.223 unconditionally).
Paired differences in log score with site-year bootstrap intervals are in
the variants table of the report (section 9).

What has been learned:
- **The old over-prediction was a species problem.** Unconditionally every
  model predicted 2.2–2.6× too many new records. Model 3 puts only 41% of
  its predicted records on pairs whose species both turned up; given the
  species it predicts 74 new records against 78.
- **Models 1 and 2 under-predict given the species** (48 new, 131
  repeats): Beta detection is the same on every date.
- **Activity-driven detection is the largest gain** (2 → 3: +0.152, 95%
  interval +0.086 to +0.215; 1 → 3b: +0.136).
- **Pair strengths are the next** (3 → 3c and 3 → 4: +0.038). Fitting
  them to counts instead of presence adds nothing measurable to
  prediction (4 and 3c both −0.521); what counts add is the weighted
  network.
- **Counts are very overdispersed** (φ ≈ 0.57); τ ≈ 0.93 in model 4.
- **Unrecorded links are weak.** In model 4 they are 71% of the links but
  19% of the expected interaction rate (median rate 0.03 specimens per
  date, against 0.32 for recorded links). The rates agree between chains
  (median chain range 0.002) though the binary densities do not.
- **Bloom helps predict species, not links.** Unconditionally 3a beats
  model 3 (−0.139 against −0.142); given the species it scores 0.021
  lower (interval −0.001 to 0.046), and so do 3e against 3c and 4a
  against 4. So models 3–4 use visitation alone (decided 2 December 2026).
- **Dense networks are supported.** Given the species, the link penalty
  (networks near the recorded ones) predicts 21 new records at c = 1
  against 78, and scores worse at every c.
- **Bloom presence is enough; quadrat counts add little** (for known links
  on all dates). Netting on other dates cannot stand in for the survey.
- **Repeat records are under-predicted by every activity model** (about
  185 against 214), pair strengths included. Possibly the independence
  assumption of the conditioning.
- **Sampling effort is per species, not per date** (report section 7).
- **Date effects (3d)** are real (ω = 0.54) and do not help. The mean date
  effect of a site-year falls with its size (r = −0.80 with log
  specimens), which points to dilution.
- **Mixing.** Detection parameters, τ, φ and model 4's rates mix well;
  r₁, σ and pair-level metaweb probabilities less so (model 3: R-hat 1.08
  for the metaweb link count; 29% of metaweb pairs differ by more than 0.2
  between chains).
- **The binary metaweb alone has no resolvable block structure.** A nested
  bipartite SBM on the 852 recorded pairs finds one group per side; on
  the specimen counts as a multigraph it finds 27 → 7 → 2 groups
  (`reports/model_explainer.Rmd`). Another argument for weights under the
  block model.
- **Assembly.** Connectance falls slightly with hedgerow age, recorded or
  inferred, but only clearly under model 1. The paper's own metrics have
  not been recomputed.
- **Model 4 does not conserve specimen totals** (`R/expected_specimens.R`;
  the numbers in this entry are from the short runs, the full-length ones
  are in the model 6 entry below). Site-year totals are pulled
  towards the middle: small site-years are under-predicted (Tractor.2013:
  26 recorded, 10 expected), large ones over-predicted (CR101.2012: 283
  against 531). The error tracks the number of pairs in the site-year
  (r = 0.66 for log expected ÷ recorded against log pairs) more than its
  size (0.55). Per bee and site-year, bees netted once are expected to
  give 1.51 specimens and bees netted 30 or more times 0.93. 87% of the
  recorded totals fall inside their 90% posterior predictive interval,
  but more of them sit above it than below. The cause is the rate's form,
  λ ∝ (bee activity)^0.82 (plant activity)^0.85 exp(τη): nothing makes a
  bee's rates over its plants add up to its activity, so a bee with more
  plants to pair with collects more expected specimens.
- **The data cannot decide whether weak links exist.** A link at the median
  unrecorded rate (0.03 per date, φ = 0.57) is recorded on a date with
  probability about 3%, about 9% over the median 3 dates. Whether such a
  link exists comes mostly from the metaweb and block-model prior, which is
  why the chains agree on the rates and not on the binary densities. The
  83% connectance is a property of the model more than of the records.

- **Model 6 fixes the site-year totals and predicts the same** (full
  length). Site-year totals inside their 90% predictive interval: 97%
  against 84% for model 4. Expected ÷ recorded per site-year: 0.51–1.64
  against 0.38–1.93. Correlation of log expected ÷ recorded with log pairs:
  0.22 against 0.65. Held-out log score given the species: −0.520 against
  −0.522 (paired difference +0.002, se 0.005), AUC 0.833 against 0.834,
  repeat records 186 against 183 of 214. b₁ = 1.03 (0.83 in model 4),
  b₂ = 0.98, τ = 1.23, φ = 0.65 (0.56). What it does not fix: per bee,
  bees netted once are expected to give 1.32 specimens and bees netted 30
  or more times 0.80, which is the shrinkage of the activity model itself
  (the bee activities alone give 1.27 and 0.89). To check before model 6
  replaces model 4: its overlap effect r₁ is about zero (chain medians
  −0.30 to 0.69, against 2.9 to 3.4 in model 4) and σ is 0.6 against 1.9,
  so it realises nearly every metaweb link among co-occurring species
  (latent connectance 96% against 86%). r₁ mixes poorly in both models.
- **Latent connectance is not reported any more. Realised connectance is**
  (`R/realised_links.R`, decided 5 December 2026): the links expected to
  be recorded given the effort, at each site-year's own dates (a check
  against the recorded links) and at a common effort of m = 3 dates (for
  comparisons between site-years). Models 4 and 6 differ by 10 points in
  latent connectance and by about 1 point in realised connectance (pooled,
  m = 3: 20.2% and 20.0%; recorded 23.9%). By status at m = 3, model 4:
  assembling 21.4%, mature 20.8%, unrestored 26.1%. Both models
  under-predict the recorded links in-sample: 2,591 (model 4) and 2,549
  (model 6) expected against 2,742, outside both predictive intervals.
  The deficit is in pairs recorded with a single specimen. Site-years
  inside their 90% predictive interval: 83% (model 4, 20 above) and 94%
  (model 6, 6 above).
- **Connectance is reported against effort** (decided 5 December 2026:
  the metaweb rules out few links, they are probably there, and what can
  be estimated is their strength). `R/realised_links.R` gives three
  curves, by status and pooled (`figures/realised_links*_effort.csv`,
  third page of the pdf): against 1 to 10 times each site-year's own
  effort (1× is set against the recorded connectance), against 1 to 30
  sampling dates (comparable between site-years), and, with no effort at
  all, the share of pairs linked at a rate of at least r. Pooled, model 4:
  22.6% at 1× (recorded 23.9%), 32.9% at 2×, 47.9% at 5×, 58.9% at 10×,
  and 8.7%, 20.2%, 38.0% and 55.7% at 1, 3, 10 and 30 dates. Model 6 is
  within 2 points throughout. 30% of pairs have a link of at least 0.1
  specimens per date and 5% of at least 1. More effort means more dates
  like the site-year's own, with no new species.
- **Occupancy as a separate layer beats the models' own unconditional
  predictions** (`R/occupancy.R`, full-length fits). P(pair recorded) =
  P(recorded | both species netted) × P(both netted), the second from a
  two-parameter logistic calibration of the activities (fitted on
  out-of-fold activities), with bloom presence for plants and a Plackett
  odds ratio for the dependence between the two species. Over all 4,980
  held-out pair-dates model 4 goes from −0.142 to −0.124 (difference
  +0.017, 95% interval 0.009 to 0.026), model 3 from −0.142 to −0.127,
  models 1 and 2 from −0.19 to −0.143. Bloom belongs here: for plants it
  takes the occupancy log score from −0.387 to −0.344, and model 4 with
  the bloom layer beats 4a (bloom inside the model, −0.136 on its own).
  Seasonal GLMMs of presence lose to the calibration. With the layer,
  model 4 expects 62 new records against 78 and 180 repeats against 214.
  With presence known exactly the score would be −0.058. Of the 173
  held-out records with a species unseen on the other dates, 157 involve
  species known from the site in other years or from other sites. Species
  seen at the site in other years turn up on a held-out date about 6% of
  the time, those seen only elsewhere under 1%.
- **The paper's conclusions on the latent weighted networks**
  (`R/assembly.R`; beta GLMMs as in the paper, fitted per posterior draw).
  The composition results are reproduced on the recorded networks with
  the Chao index on specimen counts (within mature sites +0.37 against the
  published +0.36; assembling against mature −0.17 against −0.21, interval
  just including 0). They are not there with Bray–Curtis on bee
  strengths, recorded or latent, so they depend on the index. The
  structural result is NOT reproduced: muritz was not run, and the
  substitute (bmotif weighted roles with an optimal assignment) gives the
  opposite sign on the recorded networks (+0.29 against the published
  −0.17), so nothing can be said yet about structural convergence. Species
  roles show no trend on the latent networks, in line with the paper.
  Realised connectance at m = 3 falls with years since planting (−0.8
  points per year, −1.5 to −0.2, both models). Models 4 and 6 agree on
  every comparison.

## Open problems and next steps

Steps 1–4 of the list of 4 December are done (Results). What is left, in
order of priority:

1. **Choose between model 4 and model 6** for the results. Model 6 is the
   better-specified rate model and predicts the same. Before deciding,
   look at its co-occurrence layer (r₁ near zero, nearly every metaweb
   link realised) and at how exact its conservation is (a rough count has
   a bee's rates adding up to about 1.6 times its activity, not checked).
   The report (`reports/latent_networks.Rmd`) still describes models 1–4
   only. Model 6 is in the explainer.
2. **Bring the new results into the report**: realised connectance in
   place of latent connectance in the tables, the specimen and
   realised-link checks, the occupancy layer with unconditional scores,
   and the assembly analyses. `R/occupancy.R` does not score model 6 yet.
3. **Run muritz itself** for the paper's structural dissimilarity (C++
   with a Python wrapper over pymfinder; build in a pixi environment), so
   that the paper's central result can be tested on the latent networks.
   The paper's repository has only the brms models on simulated data.
4. **Both count models under-predict pairs recorded once** (realised links
   5–7% short). Probably the same problem as the under-predicted repeat
   records, seen from the other side: the count distribution of a pair
   over dates is not right.
5. **The activity model shrinks the species totals** (bees netted once
   1.27 times their specimens, 30 or more times 0.89), and model 6
   inherits it. Activity is also estimated from the netting counts the
   models are fitted to. Refit with `nAGQ = 1`, and consider the rest of
   the new data as independent information: plants that flowered in the
   quadrats but were never netted, the cover scores (the lab has to say
   which years use which scale), the pan traps.
6. **Extend the species pool** of a site-year to species seen at the site
   in other years, with metaweb pairs (Results, occupancy).
7. **Model 2, chain 4** of the all-dates fit did not finish in the refit
   (over 9 h against 50 min for the other three, slowing down). It was
   replaced by a chain run with the seed of chain 5.
8. **Why the fits of 3 December were short** (200 kept iterations) is not
   known. No setting in the scripts shortens them. They were deleted on
   5 December once the full-length fits were in place.
9. **Weights under the block model.** Done in rgraphtool 0.8.0 and tried as
   model 5, which does not beat model 4. A weight cannot fall below one, so
   weak links are read as absent. A finer scale at the low end is the thing
   to try if this is taken up again.
10. **Mixing** of pair-level metaweb probabilities, r₁ and σ in models 3–6.
11. **Variants in the package.** 3b is `latent_model(detect_rate(), sharing =
    "none")` in latentweb, and 3c `detect_rate(pair_strength = TRUE)`.
    Neither has been run at full length with the package. 3a, 3e and 4a
    need the floral activities passed with `as_activity()`, and 3d a new
    detection module.

## Practical notes

- **Report conventions.**
  - The report follows the structure of `reports/model_explainer.Rmd`:
    summary, data (1), the common skeleton (2), one section per model in
    order (3–6, with the activity models as step 5.1 of model 3), the
    cross-model checks (7 sampling effort, 8 held-out dates), variants (9,
    including the floral survey), assembly (10), open problems (11) and
    one Reproducing section (12). A fit that does not join the main line
    goes in the variants section as a row of its table and one bullet. A
    new main model goes in at its place in both documents, and the summary
    and the model table of section 2 are updated with it.
  - Colours per model are in `pal_model`, and the held-out labels of the
    four models in `ho_lab` (both in the `packages` chunk). Model 4's
    brown was chosen with the dataviz palette validator: no fourth
    categorical hue passes all-pairs with the first three.
  - Held-out numbers in the text are the conditional scores (`ho_get`,
    `sc_get`); `sm_get` reads the unconditional ones.
- **Chain diagnostics.** `run_all.sh` sends each chain's progress, one line
  every 1,000 iterations, to `data/<dir>/chain_k.log`. R-hat helpers and
  convergence tables are in the report.
- **Installed packages.** The scripts need latentweb and rgraphtool ≥ 0.8.0
  in the R library. `R/assembly.R` also needs glmmTMB, clue and bmotif
  (bmotif 2.0.2 from the CRAN archive).
