# latentweb

Latent plant–pollinator networks from visitation records collected on repeated sampling dates in several networks (e.g. site-years).
The package wraps the models of `reports/model_explainer.Rmd` behind a few functions, with the block model and its sampler from [rgraphtool](https://github.com/diogro/rgraphtool) (>= 0.8.0).

```r
library(latentweb)

# one row per specimen
v <- visits(spec, network = "SiteYear", date = "Date", plant = "PlantGenusSpecies",
            pollinator = "GenusSpecies", site = "Site", doy = "JulianDate")

act <- fit_activity(v)                       # seasonal activity of every species on every date
model <- latent_model(detect_rate(pair_strength = TRUE, counts = TRUE), cooccurrence = "overlap")
fit <- fit_latent(v, model, activity = act, chains = 4, warmup = 20000, iter = 20000)

local_links(fit)       # every pair of every network: link probability and interaction rate
metaweb_links(fit)     # every pair of the study: can they interact, and how strongly
network_summary(fit)   # links observed and expected per network
parameters(fit)        # posterior draws
```

Held-out sampling dates:

```r
h   <- hold_out_dates(v)                             # one date out of every network with >= 4
act <- fit_activity(h$train, dates = v$dates)        # activities predicted on the held-out dates too
fit <- fit_latent(h$train, model, activity = act)
score_heldout(fit, h$test, act)$summary
```

A model is a combination of three choices:

```r
latent_model(detection = detect_rate(pair_strength = TRUE, counts = TRUE),   # or detect_beta()
             cooccurrence = "overlap",                                        # or "density"
             sharing = "metaweb")                                             # or "none"
```

`sharing = "none"` gives every network its own block model, and `control = list(workers = 8)` spreads the networks of a chain over forked processes.

`detect_rate(weights = TRUE, counts = TRUE)` makes the metaweb weighted, with the weight of a link as the pair's strength (experimental).

`detect_rate(pair_strength = TRUE, counts = TRUE, allocation = "share")` divides each pollinator's rate on a date among the plants of the network, in proportion to their activity, so that a network's expected specimens do not grow with its number of plants (experimental). `allocation = "dilution"` estimates instead how far the rate is divided.

`posterior_draws(fit)` returns the stored posterior draws (links, parameters, and the model's rate on every fitted pair-date), for posterior predictive checks.

The package does not name or number particular models.
The hedgerow analysis defines its six in `R/model_1.R` to `R/model_6.R` of this repository, which are worked examples.

See `DESIGN.md` for the structure of the package and what is still missing.
