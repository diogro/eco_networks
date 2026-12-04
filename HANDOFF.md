# Hand-off: latent plant–pollinator networks

Status at 3 December 2026. Branch `latent-networks` of this repo. The models
are fitted with the latentweb package in `latentweb/`, which needs
rgraphtool 0.8.0 (on rgraphtool `main`).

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
| The models as a package | `latentweb/` (`README.md`, `DESIGN.md`); install with `R CMD INSTALL latentweb` |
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
| Held-out scores of every model, variants included | `R/holdout_scores.R` | `data/holdout/` | seconds |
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

Variants (report section 9): 3a is model 3 with bloom presence (the plant
was in at least one quadrat of the date's floral survey, plus a "no survey"
term) in the plant activity; 3b drops the metaweb and co-occurrence (one
SBM per site-year); 3c is model 4 fitted to recorded / not recorded; 3d
adds δ_kt ~ N(0, ω²) in log λ, shared by every pair on a site-date; 3e and
4a are 3c and model 4 with bloom.

Models 2–4 pass a per-pair log-likelihood ratio to rgraphtool's
`latent_poisson_block_state()` as a `"binary"` measurement. Model 1 and the
variants use `llr_block_state()`, a simple graph (see `latentweb/DESIGN.md`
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

## Open problems and next steps

1. **Species occupancy.** Whether a known species turns up on a date is
   not modelled. An occupancy layer would complete the model, allow
   unconditional scoring, and may be the right place for bloom.
2. **Weights under the block model.** Done in rgraphtool 0.8.0 and tried as
   model 5, which does not beat model 4. A weight cannot fall below one, so
   weak links are read as absent. A finer scale at the low end is the thing
   to try if this is taken up again.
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
8. **Variants in the package.** 3b is `latent_model(detect_rate(), sharing =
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
  in the R library.
