# Do the floral quadrat surveys say when a known link gets recorded, beyond
# what the plant activity model (R/variants/abundance.R) already says? Compared for the
# plant activity without the surveys (data/abundance) and with bloom presence
# from them (data/abundance_floral, ECO_FLORAL=1). Also: is bloom presence
# enough, or does the number of quadrats matter, and can netting on the other
# dates of the site-year (plant netted before and after the date) stand in
# for the survey?
# Known links: pairs recorded in a site-year; y = recorded on a given date.
# Held-out dates: links known from the other dates of the site-year; the
# regression is fitted on the other dates and scored on the held-out ones,
# whose activities were predicted without their records.
# Needs data/independent/ and both activity directories, with their
# _holdout versions.
# Output (data/holdout_check/): floral_status.csv (share of known links
#   recorded, by floral status of the plant), floral_check.csv (scores).
# Usage: Rscript R/variants/floral_vs_visitation.R

suppressPackageStartupMessages({library(dplyr); library(tidyr)}); options(width = 170)
source("R/variants/holdout.R"); spec <- load_spec(FALSE)
fl <- read.csv("data/independent/floral_cover.csv")
sd <- read.csv("data/independent/site_dates.csv")

pd <- spec |> count(SiteYear, Date, plant = PlantGenusSpecies, species = GenusSpecies, name = "n_pair")
links <- distinct(pd, SiteYear, plant, species)
d <- links |>
  inner_join(select(sd, SiteYear, Date, syd = syd.veg, has_veg), by = "SiteYear", relationship = "many-to-many") |>
  left_join(pd, by = c("SiteYear", "Date", "plant", "species")) |>
  mutate(y = as.integer(!is.na(n_pair)), n_pair = coalesce(n_pair, 0L)) |>
  left_join(select(fl, syd, plant, quads), by = c("syd", "plant")) |>
  left_join(pd |> group_by(SiteYear, Date, plant) |> summarise(plant_net = sum(n_pair), .groups = "drop"),
            by = c("SiteYear", "Date", "plant")) |>
  mutate(quads = if_else(has_veg, coalesce(quads, 0L), NA_integer_),
         in_quads = as.integer(quads > 0), lq = if_else(quads > 0, log(quads), 0),
         lpl = log1p(coalesce(plant_net, 0L) - n_pair))

# bloom window from netting on the other dates: the plant was netted on an
# earlier and on a later date of the site-year (the date itself excluded)
add_window <- function(dd, spec_used) {
  nd <- spec_used |> distinct(SiteYear, plant = PlantGenusSpecies, Dn = as.Date(Date))
  w <- dd |> distinct(SiteYear, plant, Date) |> mutate(Dt = as.Date(Date)) |>
    left_join(nd, by = c("SiteYear", "plant"), relationship = "many-to-many") |>
    group_by(SiteYear, plant, Date) |>
    summarise(win = as.integer(any(Dn < Dt) & any(Dn > Dt)), .groups = "drop")
  left_join(dd, w, by = c("SiteYear", "plant", "Date"))
}

act <- function(dir, what) read.csv(file.path(dir, sprintf("%s_activity.csv", what))) |>
  select(SiteYear = site_year, Date, sp = species, activity, held_out)
add_act <- function(d, dir) d |>
  left_join(rename(act(dir, "bee"), species = sp, bee_act = activity), by = c("SiteYear", "Date", "species")) |>
  left_join(select(rename(act(dir, "plant"), plant = sp, plant_act = activity), -held_out), by = c("SiteYear", "Date", "plant")) |>
  mutate(lb = log(bee_act), lp = log(plant_act))

status <- d |>
  mutate(status = case_when(!has_veg ~ "No survey", quads == 0 ~ "Surveyed, in no quadrat",
                            quads <= 2 ~ "In 1-2 quadrats", quads <= 9 ~ "In 3-9 quadrats",
                            TRUE ~ "In 10 or more quadrats"),
         status = factor(status, levels = c("Surveyed, in no quadrat", "In 1-2 quadrats", "In 3-9 quadrats",
                                            "In 10 or more quadrats", "No survey"))) |>
  group_by(status) |> summarise(link_dates = n(), recorded = mean(y), .groups = "drop")
cat("Known links x dates:", nrow(d), "| recorded on the date:", sum(d$y), "| with a survey:", sum(d$has_veg), "\n")
print(as.data.frame(status), row.names = FALSE, digits = 3)

fit <- function(f, data) glm(f, binomial("cloglog"), data)
forms <- list(`Bee activity only` = y ~ lb, `+ plant activity` = y ~ lb + lp,
              `+ bloom presence` = y ~ lb + in_quads,
              `+ bloom presence + quadrat count` = y ~ lb + in_quads + lq,
              `+ bloom presence + netting window` = y ~ lb + in_quads + win,
              `+ plant activity + bloom presence` = y ~ lb + lp + in_quads)
check <- bind_rows(lapply(c(`Visitation only` = "data/abundance", `With bloom presence` = "data/abundance_floral"), function(adir) {
  dv <- add_window(add_act(filter(d, has_veg), adir), spec)
  dh <- add_window(add_act(filter(d, has_veg), paste0(adir, "_holdout")), load_spec(TRUE))
  train <- filter(dh, !held_out)
  known <- train |> group_by(SiteYear, plant, species) |> summarise(k = sum(y), .groups = "drop") |> filter(k > 0)
  train <- semi_join(train, known, by = c("SiteYear", "plant", "species"))
  test <- semi_join(filter(dh, held_out), known, by = c("SiteYear", "plant", "species"))
  m0 <- fit(y ~ 1, dv)
  bind_rows(lapply(names(forms), function(n) {
    m <- fit(forms[[n]], dv); mt <- fit(forms[[n]], train); p <- predict(mt, test, type = "response")
    tibble(covariates = n, deviance_explained = 1 - deviance(m) / deviance(m0), aic = AIC(m),
           heldout_link_dates = nrow(test), heldout_recorded = sum(test$y), heldout_predicted = sum(p),
           heldout_log_score = mean(test$y * log(p) + (1 - test$y) * log1p(-p)))
  }))
}), .id = "plant_activity")
print(as.data.frame(check), digits = 4)

dir.create("data/holdout_check", showWarnings = FALSE)
write.csv(status, "data/holdout_check/floral_status.csv", row.names = FALSE)
write.csv(check, "data/holdout_check/floral_check.csv", row.names = FALSE)
