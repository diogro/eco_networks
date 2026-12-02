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
| Specimen table used by every model (netted bees only) | `data/spec.Rdata` (`spec`: one row per specimen; `SiteYear`, `Site`, `Date`, `JulianDate`, `GenusSpecies` = bee, `PlantGenusSpecies`) |
| Complete specimen table, with pan traps (not used yet) | `data/specimens-complete.csv` |
| Floral quadrat surveys (not used yet) | `data/veg-complete.RData` (`dd`) |
| Published network weights (used only as a check) | `data/all_networks_years_2020.Rdata` |
| Report: all results, figures, interpretation | `reports/latent_networks.Rmd`; render to `reports/latent_networks.html` (ignored by git, about 15 MB) |
| Paper and its code | `original paper/` (untracked) |
| Field sampling protocol, 2014 | `sampling_protocol_2014.doc` (untracked; summarised below) |
| All model outputs | `data/*/` (all ignored by git; regenerate with the commands below) |

## Pipeline

Run every script from the repo root. Models are numbered as in the report.

| Step | Script | Output | Time per chain |
|---|---|---|---|
| Bipartite graphs per site-year | `R/read_networks.R` (sourced by the others) | in memory: `nets_rgt`, `net_meta` | seconds |
| 1. Pooled Beta | `R/reconstruct_pooled.R` | `data/reconstruction_pooled/` | 24 min, 100 workers |
| 2. Metaweb + Beta | `R/reconstruct_metaweb_beta.R` | `data/reconstruction_metaweb_beta/` | 12 min, one process |
| Activity models | `R/abundance.R` | `data/abundance/` | 30 s in all |
| 3. Abundance-driven detection | `R/reconstruct_abundance.R` | `data/reconstruction_abundance/` | 44 min, 100 workers |
| 4. Metaweb + abundance (co-occurrence, learned density) | `R/reconstruct_metaweb.R` | `data/reconstruction_metaweb/` | 24 min, one process |
| 5. Model 4 + pair interaction strength | `R/reconstruct_metaweb_pair.R` | `data/reconstruction_metaweb_pair/` | 45 min, one process |
| 6. Model 4 + site × date effect | `R/reconstruct_metaweb_date.R` | `data/reconstruction_metaweb_date/` | 36 min, one process |
| Floral surveys and pan traps, cleaned | `R/independent_abundance.R` | `data/independent/` | seconds |
| 7. Model 3 with floral surveys in the plant activity | `ECO_FLORAL=1` for `R/abundance.R` and `R/reconstruct_abundance.R`; check in `R/floral_vs_visitation.R` | `data/abundance_floral/`, `data/reconstruction_abundance_floral/`, `data/holdout_check/floral_*.csv` | 48 min, 50 workers |
| Held-out-date check | `ECO_HOLDOUT=1` for all of the above, then `R/holdout_check.R` | `data/*_holdout/`, `data/holdout_check/` | as above |
| Link-penalty scan on model 3 | `R/reconstruct_penalty.R chain k c`, then `R/penalty_scan.R` | `data/reconstruction_penalty_<c>_holdout/`, `data/holdout_check/penalty_scan.csv` | 8 min (short runs), 50 workers |

Every model script takes `chain <k>` and `combine`; each model runs 4
chains. The full command list is in the last section of the report. The
report reads the combined outputs of every model, the held-out check and
the penalty scan, so all must exist before it renders. `ECO_WORKERS` sets
the fork workers of models 1 and 3 (default 100). The machine has 448
cores. `./run_all.sh` runs the whole pipeline and renders the report (about
3 h). With `ECO_FLORAL=1` every script reads and writes `<dir>_floral`, so
the fits without the surveys stay in place. In held-out mode (`R/holdout.R`), one random date (fixed seed) is
dropped from each of the 57 site-years with ≥ 4 dates.

`R/reconstruct_metaweb_beta.R` takes its table of local pairs from
`R/reconstruct_metaweb.R`, so it needs `data/abundance/` to exist although
the model does not use abundance.

## Models

Shared across models:
- Nodes are the species recorded in a site-year.
- Every plant × bee pair is a dyad, measured once per sampling date.
- The false-positive rate is fixed at q = 10⁻⁴ per date.
- Latent networks have a nested bipartite SBM prior with type-pure groups.

1. **Pooled Beta.** One SBM per site-year. Each pair's missed rate per date
   is p ~ Beta(α, β), integrated out; α and β are shared.
2. **Metaweb + Beta.** One latent metaweb M (SBM) over all 119 plants × 130
   bees. A local link needs M = 1 and is then realised with probability
   ρ_k, logit ρ_k ~ N(μ, σ²). Detection as in model 1.
3. **Abundance-driven detection.** One SBM per site-year. A real link is
   recorded on date t with
   d = 1 − exp(−exp(b₀ + b₁ z(log bee activity) + b₂ z(log plant visitation))).
   Activities come from Poisson-lognormal GLMMs (lme4, `nAGQ = 0`).
4. **Metaweb + abundance.** Metaweb as in model 2; local links with
   logit ρ = u_k + r₁ log(overlap), overlap being the Bhattacharyya
   coefficient of the two species' activity profiles. Detection as in 3.
5. **Pair strength.** Model 4 plus τ·η_ij in log λ, η_ij shared by a species
   pair across site-years (15 Gauss–Hermite nodes, summed out).
6. **Date effect.** Model 4 plus δ_kt ~ N(0, ω²) in log λ, shared by every
   pair on a site-date.

7. **Abundance + floral.** Model 3 with one change: the plant activity
   model has the floral survey of the date as fixed effects (in at least
   one quadrat; log number of quadrats in flower; no survey). The survey is
   independent of the netting, so held-out dates keep theirs.

Models 3–7 pass a per-dyad log-likelihood ratio to rgraphtool through
`llr_block_state()`.

## Results so far

| | 1. Beta | 2. Metaweb + Beta | 3. Abundance | 4. Metaweb + abund. | 5. + pair | 6. + date | 7. Abund. + floral |
|---|---|---|---|---|---|---|---|
| Inferred ÷ recorded links (2,742 recorded, plant synonyms merged) | 2.6 | 2.1 | 3.8 | 3.2 | 3.6 | 3.5 | 3.7 |
| Connectance among recorded species | 62% | 49% | 90% | 77% | 87% | 83% | 89% |
| Held-out: new records predicted (actual 78) | 204 | 194 | 200 | 173 | 159 | 202 | 194 |
| Held-out: AUC for new pairs | 0.69 | 0.79 | 0.88 | 0.90 | 0.90 | 0.90 | 0.90 |
| Held-out: repeat records predicted (actual 214) | 242 | 257 | 255 | 272 | 281 | 290 | 237 |
| Held-out: log score per pair, all pairs | −0.191 | −0.188 | −0.146 | −0.142 | −0.141 | −0.148 | −0.143 |

The observed network itself (recorded pairs as the only links, model 3's
detection) scores −0.222 and predicts 255 repeats.

What has been learned:
- **The metaweb helps with either detection model.** Networks get sparser
  and held-out ranking improves. Model 2 is also the only metaweb model
  that mixes cleanly (no pair differs by more than 0.2 between chains).
- **Detection depends strongly on abundance.** Doubling a bee's activity
  multiplies its recording rate by about 1.5. This is what makes held-out
  prediction good, and it comes with much denser networks.
- **Density is not identified.** Detection level and density trade off.
  Models 1 and 3 predict the same number of new records at 61% and 90%
  connectance.
- **Every model predicts 2–2.6× too many new records** on held-out dates.
  173 of the 465 held-out records involve a species not seen on the other
  dates, which no model can predict.
- **Sampling effort is per species, not per date** (report section 8).
- **Pair strengths (model 5)** vary moderately (τ = 0.74) and barely change
  predictions; the networks get denser.
- **Date effects (model 6)** are real (ω = 0.54) but make held-out
  predictions worse. An earlier explanation, that ignoring date variation
  overstates detection, was wrong: at these low rates, averaging over an
  unknown date effect raises predicted detection. The mean date effect of a
  site-year falls with its size (r = −0.80 with log specimens), which
  points to dilution: fixed netting time spread over more species.
- **A fixed penalty on links** (report section 12) collapses the networks to
  the recorded ones at c = 1, forces detection up, and predicts repeat
  records far worse (395 against 214). Every penalty scores worse than none.
- **Floral surveys (model 7)** say when a link is recorded, not how many
  links there are. A known link is recorded on 44–56% of dates when its
  plant is flowering in a quadrat and on 19% when it is in none; the number
  of quadrats adds little. Held-out predictions improve to the level of
  model 4 and repeat records come closest to the actual number, while
  density and the detection parameters do not move. The total number of
  links mixes worse than in model 3 (R-hat 1.25; one chain 1% lower).
- **Assembly.** Connectance falls slightly with hedgerow age, recorded or
  inferred, but only clearly under model 1. The paper's own metrics have
  not been recomputed.

## New data, received 1 December 2026

The floral surveys are used by model 7; the pan traps by no model.

**`data/specimens-complete.csv`** (186,842 rows): the unfiltered specimen
table, with the same columns as `spec`. All of `spec`'s specimens are in it.
- 153,739 pan-trap rows (`NetPan == "pan"`), 2006–2014; none in 2015.
- 35,158 identified pan-trap bees fall in our site-years, of 106 species.
  119 of the 129 site-years and 420 of the 459 netting dates have pan
  catches on the same site and date.
- 71 of our 130 netted bee species also turn up in pans. Per species ×
  site-year: 575 in both, 830 netted only, 787 in pans only.
- Net and pan counts of the same species and site-year correlate at 0.56 on
  the log scale. Pans are dominated by two halictids (*Halictus
  tripartitus*, *Lasioglossum incompletum*), so a per-species conversion is
  needed.
- Also has weather and session times per date, and net records that the
  paper filtered out.

**`data/veg-complete.RData`** (`dd`, 16,919 rows): floral quadrat surveys,
one row per site, date, quadrat and plant species, with a cover score.
- 126 of the 129 site-years and 444 of the 445 `syd.veg` keys in `spec`
  have a survey.
- 91 of our 119 plant species appear under the same name; the rest need
  name matching (for example *Melilotus alba*, *Rubus discolor*).
- 889 of the 1,544 plant × site-dates with a netted bee have that plant in
  the survey the same day; 2,876 surveyed plant × site-dates have no netted
  bee, which is the information the models lack.
- `CoverScores` is messy: some entries hold several values separated by
  semicolons, and some are missing.

**Cleaning (done, `R/independent_abundance.R` → `data/independent/`):**
floral cover per site, date and plant; pan bees per site, date and species;
a table of every netting date with what exists for it (survey, pan sample,
weather, session times); `coverage.txt` with the counts.
- The floral survey strings unpack cleanly: 21,244 species × quadrat
  records, every one with a numeric cover score.
- **Plant names changed during the study, and the networks carry both.**
  Nine of the 119 plant names in `spec` are old or alternative names of
  another plant in `spec` (for example *Rubus discolor* 2006–2009 and
  *Rubus armeniacus* 2013–2015; mapping in
  `data/independent/plant_names.csv`, four of them marked "likely"). The
  cleaned data use one name; `spec`, and so every model so far, still
  treats them as separate plants. Merging gives 110 plants. Decide whether
  to merge before the next round of fits.
- 98 of the 110 plants are in the surveys. 1,064 of 1,544 plant × dates
  with a netted bee have the plant in that date's survey.
- Pans: 53,661 specimens were never sorted, and 23,151 bees are only
  identified to genus or "sp." (mostly *Lasioglossum (Dialictus)*). 64 of
  the 130 network bees occur in pans on netting dates. No pans in 2015.

**Pans against netting as bee abundance (`R/pan_vs_net.R`, 1 December 2026):**
- Pan sorting stops being usable after 2011: 94% of 2013 pan specimens were
  never sorted, and about 40% of 2012 and 2014 pan bees have no species
  name. Only 2006–2011 (55 of the 129 site-years) have reliable pan counts.
- Catchability differs by two orders of magnitude between species (pan ÷
  net from 0.01 for *Bombus vosnesenskii* to 77 for *Osmia nemoris*), so
  pans need a per-species conversion.
- Within a species, net and pan counts agree moderately where pans are
  fully sorted (correlation of log counts about 0.5 across site-years, 0.3
  between dates of a site-year).
- For when a known link gets recorded, the bee's netted count on other
  plants predicts better than its pan count; the pan count adds a little
  on top (coefficient 0.11 against 0.35).
- Conclusion: keep netting as the bee covariate. Pans are worth using for
  2006–2011 as a second measurement in the activity model and for bees
  present but never netted.

## Sampling protocol (`sampling_protocol_2014.doc`, received 1 December 2026)

The lab's field protocol for 2014 (untracked, repo root; old Word format,
which pandoc cannot read). It describes one site visit. Earlier years may
have differed; the data checks below say where they did.

What the protocol says:
- **Netting.** One session per visit: 60 minutes of *search* time. The
  timer stops while a specimen is caught and processed. The netter walks
  the whole 350 m plot, aiming at about 1 minute per 12 m section, and
  spends at most 12 minutes at any one floral patch. Only insects touching
  the reproductive parts of a flower are taken, into one vial per plant
  species.
- **Not netted:** honey bees (counted on a datasheet) and queen bumble
  bees (noted on the vial).
- **Pan traps.** 21 bowls (7 each of white, blue, yellow) along the plot
  for 5 hours on the same day. A bowl that dries out or is knocked over is
  entered as a zero.
- **Floral survey.** Same day, 1 m² quadrats: 25 along the hedgerow (H),
  25 alongside it (B, E) and 16 further out (M, F), 66 in all. Each
  flowering species gets a Braun-Blanquet cover score per quadrat.
  Flowering plants in the plot but outside the quadrats and the netting
  are to be noted.
- **Weather minimums.** Netting above 21 °C, pans above 18 °C, wind below
  2.5 m/s, no full overcast.

Checked against the data (1 December 2026):
- Every site-date has one netting session. Start to end is about 100
  minutes at the median, and grows by 0.6 minutes per specimen, as
  expected from 60 minutes of search plus handling. 12% of sessions last
  under 60 minutes by the clock, and 2011 has start and end times that
  give negative durations (entry errors).
- No *Apis* among the 33,103 net records, in any year.
- `NetNumber` (1–6) is filled only in 2011 and 2012.
- Pans: about 20 bowls with a catch per site-date from 2008 on. In 2006
  and 2007 the catch is under one bowl label per site-date.
- **Cover scores are not on one scale.** They are all 1 in 2006 and all
  1–5 in 2011, but run up to 100 in the other years (about 12% of scores
  above 5), with fractions in 2007, 2009 and 2010. `cover_sum` in
  `data/independent/floral_cover.csv` adds these as if they were one
  scale; no model uses it. Which years are Braun-Blanquet classes and which are percent
  cover has to come from the lab.
- **The quadrat layout changed.** H quadrats exist only from 2012 (plus a
  few in 2008); 2006 uses other labels (T, R, S, G); 2010 has only E and
  M. Quadrat counts per plant are not comparable between years without
  the number of quadrats laid.

Quadrats laid per survey (checked 1 December 2026): not recorded.
- `dd` has a row only for a quadrat with a flowering plant. Quadrats
  without flowers are absent, and the nesting columns sit on the same
  rows, so they do not help.
- A survey that found no flowers at all is recorded (48 rows with no
  quadrat and no plant), so "surveyed, nothing in flower" is known.
- The layout per year can be inferred from the quadrat labels, as an
  assumed denominator, not a recorded one:
  - 2006: labels T and B, numbered to 25 each (one site uses G, R, S to 17).
  - 2007–2009: B, E, F, M. B runs to 25 in 2007–2008 and to 50 in 2009;
    the others run to 50. Eight site-years of 2009 have only E and M.
  - 2010: E and M only, to 25 each.
  - 2011: B, E, F, M, to 25 each.
  - 2012–2015: the protocol's layout, one numbering 1–66 across H, B, E,
    M, F. 21 to 29 site-years a year have no M quadrats in flower.
- Whether every quadrat of the layout was laid on a given visit cannot be
  told from the data. The lab's raw datasheets or the appendix of
  Kremen & M'Gonigle 2015 would settle the layout of each year.

The paper's own methods (Palumbo Gaiarsa et al. 2025, and the data
preparation in `original paper/Magaiarsa-intFlex-41d1808/dataPrep/`):
- They agree with the protocol for all ten years: 1 hour per transect
  with the timer paused while handling, wind below 2.5 m/s, above 21 °C,
  only visitors touching reproductive parts, honey bees not sampled.
- Sites were visited up to five times a year, April to August (mean 3.4),
  in randomised order.
- The paper's filter: net specimens, with a plant name, bees only, with a
  species name (morphospecies in *Lasioglossum*, *Nomada*, *Sphecodes*).
  Netted bees with no plant recorded are dropped. Networks need at least
  five plants and five bees, and sites at least two years.
- Link weight in the paper is the mean number of visits per sampling
  round in the year.
- The paper says nothing about the floral quadrats or the pan traps, and
  neither code repository uses them. It refers to Kremen & M'Gonigle 2015
  and its Appendix S1 for site details; neither is in the repo.

Related papers, read online 1 December 2026:
- **Kremen & M'Gonigle 2015** (*J. Appl. Ecol.* 52:602–610,
  doi 10.1111/1365-2664.12418; PDF on M'Gonigle's SFU page). Same netting
  method as above, plus "bright overcast to clear skies". No word on
  floral quadrats or pan traps. Its supporting information is tables of
  samples and traits only. It covers the 5 restored and 10 control sites
  of the before-after design, 2006–2013, and says these were not sampled
  in 2010; our eight 2010 site-years are other sites.
- **Kremen, M'Gonigle & Ponisio 2018** (*Front. Ecol. Evol.* 6:170,
  doi 10.3389/fevo.2018.00170). The only published account of the floral
  survey found: 50 quadrats of 1 m², surveyed "for the presence of
  blooming plant species" on, or within several days of, each bee survey.
  The authors used incidence over the 50 quadrats as the abundance
  measure, not cover. Pan traps are not mentioned. The text cites a
  Figure S3 for quadrat placement, but the published supplement (one
  4-page PDF on figshare, doi 10.3389/fevo.2018.00170.s001) holds only
  Tables S1–S2 and Figures S1–S2: Figure S3 was never posted. The paper's
  data repository (github.com/leithen/hedgerow_traits) has derived
  site-level indices only, no quadrat data.
- So the lab's own analyses used quadrats in flower out of 50 for
  2006–2014, which supports that measure here. It does not match the
  quadrat numbering to 25 in 2006, 2010 and 2011, nor the 66 of the 2014
  protocol; that can now only come from the lab.

What it means for the models:
- Equal effort per date, as every model assumes, is right by design.
- Handling time does not eat into search time, so the dilution seen in
  model 6 is not fixed time shared among catches. What remains is
  saturation: a netter takes one insect at a time.
- Search time is spread evenly along the plot, not over flowers or
  visitors. A plant's share of effort should then follow how much of the
  plot it occupies, which the quadrats measure (number of quadrats in
  flower), better than its visitation does. Model 7 finds that being in
  flower matters much more than the number of quadrats.
- Honey bee links, and queen bumble bee visits, are missing by design, not
  by chance. The latent networks are networks without *Apis*.
- The flower-contact rule supports a very low false-positive rate.

## Open problems and next steps

1. **Carry the floral plant activity into model 4** (`ECO_FLORAL=1
   Rscript R/reconstruct_metaweb.R`, which reads `data/abundance_floral/`).
   The metaweb and the surveys each improve model 3 by about the same
   amount; whether the gains add up is not known.
   Still unused in the new data: plants that flowered in the quadrats but
   were never netted (outside the networks so far); the cover scores, which
   need the lab to say which years use which scale; the pan traps (a
   per-species conversion and the unidentified *Dialictus* would be needed,
   and netting predicts better). The number of quadrats laid per survey is
   not recorded and could not be inferred safely from the labels (numbers
   repeat across labels in 2009–2011), so model 7 uses the count of
   quadrats in flower and lets the site-year effect absorb layout changes.
2. **Dilution.** Test a detection term for the number of species or
   specimens active on the site-date (lead from model 6).
3. **Decide the target.** A weighted latent network of interaction rates
   may be the right object; rgraphtool's latent Poisson multigraph models
   fit that.
4. **Recompute the paper's analyses on posterior network samples**
   (dissimilarity, muritz alignment in `original paper/bernibra-…`, species
   roles), under at least models 2 and 4.
5. **Mixing** of pair-level probabilities in models 4–6 and of r₁.
6. **Activity model.** Refit with `nAGQ = 1`.
7. **rgraphtool housekeeping.** Merge `llr-state` (0.7.2) into `main` and
   run `R CMD check`.

## Practical notes

- **Pushing.** The HTTPS remote fails for this repo; push with
  `git push git@github.com:diogro/eco_networks.git latent-networks`.
  rgraphtool's `origin` is already SSH.
- **Report conventions.**
  - The report reads linearly: summary, data, one section per model in
    order, cross-model checks, comparison, open problems, one Reproducing
    section. A new model goes in at its place in that sequence, and the
    summary, the roadmap table (section 2) and the comparison (section 14)
    are updated with it.
  - Colours per model are in `pal_model` (the `packages` chunk).
- **Chain diagnostics.** Each chain writes a log every 1,000 iterations to
  `data/<dir>/chain_k.log`. R-hat helpers and convergence tables are in the
  report.
- **Old per-network script.** `R/reconstruct_networks.R` keeps
  `measured_state()`, which the pooled sampler uses. Its own results are
  superseded.
