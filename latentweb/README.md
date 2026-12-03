# latentweb

Latent plant–pollinator networks from visitation records collected on repeated sampling dates in several networks (e.g. site-years).
The package wraps the models of `reports/model_explainer.Rmd` behind a few functions, with the block model and its sampler from [rgraphtool](https://github.com/diogro/rgraphtool) (>= 0.8.0).

```r
library(latentweb)

# one row per specimen
v <- visits(spec, network = "SiteYear", date = "Date", plant = "PlantGenusSpecies",
            pollinator = "GenusSpecies", site = "Site", doy = "JulianDate")

act <- fit_activity(v)                       # seasonal activity of every species on every date
fit <- fit_latent(v, model_4(), activity = act, chains = 4, warmup = 20000, iter = 20000)

local_links(fit)       # every pair of every network: link probability and interaction rate
metaweb_links(fit)     # every pair of the study: can they interact, and how strongly
network_summary(fit)   # links observed and expected per network
parameters(fit)        # posterior draws
```

Held-out sampling dates:

```r
h   <- hold_out_dates(v)                             # one date out of every network with >= 4
act <- fit_activity(h$train, dates = v$dates)        # activities predicted on the held-out dates too
fit <- fit_latent(h$train, model_4(), activity = act)
score_heldout(fit, h$test, act)$summary
```

Models are combinations of three choices, and `model_2()` to `model_4()` are the nested sequence of the report (`model_5()`, a weighted metaweb, is experimental):

```r
latent_model(detection = detect_rate(pair_strength = TRUE, counts = TRUE),   # or detect_beta()
             cooccurrence = "overlap",                                        # or "density"
             sharing = "metaweb")
```

See `DESIGN.md` for the structure of the package and what is still missing.
