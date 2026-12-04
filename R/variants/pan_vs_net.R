# Are pan-trap catches a better measure of bee abundance than the netted
# specimens, and do the two agree? Exploratory; prints to the console.
# Needs data/independent/ (R/variants/independent_abundance.R).
# Usage: Rscript R/variants/pan_vs_net.R

suppressPackageStartupMessages({library(dplyr); library(tidyr)}); options(width = 170)
source("R/variants/holdout.R"); spec <- load_spec(FALSE)
pan_all <- read.csv("data/independent/pan_bees.csv")
ps <- read.csv("data/independent/pan_samples.csv")
sd <- read.csv("data/independent/site_dates.csv") |> filter(has_pan)
cat("pan samples by year: specimens, share unsorted, share of bees without species\n")
uy <- ps |> group_by(Year) |> summarise(samples = n(), specimens = sum(specimens), unsorted = round(sum(unsorted) / sum(specimens), 2))
un <- pan_all |> group_by(Year) |> summarise(bee_no_species = round(sum(count[!identified]) / sum(count), 2))
print(as.data.frame(left_join(uy, un, by = "Year")), row.names = FALSE)
sd <- sd |> left_join(select(ps, Site, Date, specimens, unsorted), by = c("Site", "Date")) |>
  left_join(pan_all |> filter(!identified) |> group_by(Site, Date) |> summarise(noid = sum(count), .groups = "drop"), by = c("Site", "Date")) |>
  mutate(noid = coalesce(noid, 0L), clean = unsorted == 0 & noid == 0)
cat("netting dates with pans:", nrow(sd), "| fully sorted and identified:", sum(sd$clean), "| unsorted = 0:", sum(sd$unsorted == 0), "\n"); print(table(substr(sd$Date, 1, 4), clean = sd$clean))
pan <- pan_all |> filter(identified)
net <- spec |> count(Site, Date, species = GenusSpecies, name = "net")
pool <- bind_rows(distinct(spec, Site, species = GenusSpecies), distinct(semi_join(pan, sd, by = c("Site", "Date")), Site, species)) |> distinct()
g <- sd |> select(SiteYear, Site, Date, clean, unsorted) |> inner_join(pool, by = "Site", relationship = "many-to-many") |>
  left_join(net, by = c("Site", "Date", "species")) |> left_join(select(pan, Site, Date, species, pan = count), by = c("Site", "Date", "species")) |>
  mutate(net = coalesce(net, 0L), pan = coalesce(pan, 0L))
within <- function(g, label) {
  sp <- g |> group_by(species) |> summarise(net = sum(net), pan = sum(pan)); both <- sp$species[sp$net >= 10 & sp$pan >= 10]
  d <- filter(g, species %in% both)
  gy <- d |> group_by(species, SiteYear) |> summarise(net = sum(net), pan = sum(pan), .groups = "drop")
  gs <- d |> group_by(species, Site) |> summarise(net = sum(net), pan = sum(pan), .groups = "drop")
  r <- function(d, by) { ln <- log1p(d$net); lp <- log1p(d$pan); cor(ln - ave(ln, d[[by]]), lp - ave(lp, d[[by]])) }
  d$k <- paste(d$species, d$SiteYear)
  cat(sprintf("%-34s species %2d | within species: sites %.2f, site-years %.2f, dates %.2f | within species x site-year, dates %.2f\n",
              label, length(both), r(gs, "species"), r(gy, "species"), r(d, "species"), r(d, "k")))
}
cat("\nWithin-species correlation of log net and log pan counts (site-level species pool):\n")
within(g, "all netting dates with pans"); within(filter(g, unsorted == 0), "dates with nothing unsorted"); within(filter(g, clean), "dates fully identified")
within(filter(g, !grepl("Dialictus", species)), "all dates, without Dialictus")
# total bee catch per site-date: net vs pan
tot <- g |> group_by(Site, Date, SiteYear) |> summarise(net = sum(net), pan = sum(pan), .groups = "drop")
cat("\nTotal bees per site-date, cor log net ~ log pan:", round(cor(log1p(tot$net), log1p(tot$pan)), 2), "\n")

# Does the pan count say when a known link gets recorded?
# pairs recorded in a site-year (links for sure) x its dates with pans; y = recorded on that date.
# net_other: the bee's netted specimens that date on OTHER plants (the bee's own count minus this pair's).
pd <- spec |> count(SiteYear, Site, Date, plant = PlantGenusSpecies, species = GenusSpecies, name = "n_pair")
links <- distinct(pd, SiteYear, plant, species)
d <- links |> inner_join(select(sd, SiteYear, Site, Date, clean), by = "SiteYear", relationship = "many-to-many") |>
  left_join(pd, by = c("SiteYear", "Site", "Date", "plant", "species")) |> mutate(n_pair = coalesce(n_pair, 0L), y = as.integer(n_pair > 0)) |>
  left_join(select(g, Site, Date, species, net, pan), by = c("Site", "Date", "species")) |>
  left_join(pd |> group_by(Site, Date, plant) |> summarise(plant_net = sum(n_pair), .groups = "drop"), by = c("Site", "Date", "plant")) |>
  mutate(plant_net = coalesce(plant_net, 0L), net_other = net - n_pair, plant_other = plant_net - n_pair,
         ln = log1p(net_other), lp = log1p(pan), lpl = log1p(plant_other))
cat("\nRecorded pairs x dates:", nrow(d), " recorded on the date:", sum(d$y), "\n")
fit <- function(f, data = d) glm(f, binomial("cloglog"), data)
m0 <- fit(y ~ 1); ms <- list(`plant only` = fit(y ~ lpl), `+ pan` = fit(y ~ lpl + lp), `+ net on other plants` = fit(y ~ lpl + ln), `+ both` = fit(y ~ lpl + ln + lp))
for (n in names(ms)) cat(sprintf("  %-24s deviance explained %.3f  AIC %.0f\n", n, 1 - deviance(ms[[n]]) / deviance(m0), AIC(ms[[n]])))
print(round(coef(summary(ms[["+ both"]])), 3))
# with a species effect absorbing catchability: does pan vary usefully within species?
sp_ok <- names(which(table(d$species) >= 30)); d2 <- filter(d, species %in% sp_ok)
a <- glm(y ~ lpl + species, binomial("cloglog"), d2); b <- update(a, . ~ . + lp); c <- update(a, . ~ . + ln); e <- update(a, . ~ . + ln + lp)
cat(sprintf("\nWith a species intercept (%d species, %d rows): AIC plant+species %.0f | + pan %.0f | + net other %.0f | + both %.0f\n", length(sp_ok), nrow(d2), AIC(a), AIC(b), AIC(c), AIC(e)))
print(round(coef(summary(e))[c("lpl", "ln", "lp"), ], 3))
