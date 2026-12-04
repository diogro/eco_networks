# Clean the independent abundance data: floral quadrat surveys (plants) and
# pan-trap catches (bees). The floral surveys feed the plant activity model
# (R/variants/abundance.R); the pan catches are not used by any model yet.
#
# Input (unpublished lab data, ignored by git):
#   data/veg-complete.RData       `dd`: one row per site, date and quadrat;
#                                 the flowering species and their cover
#                                 scores are packed in strings
#                                 ("70;BRASP,1;CARPYC", names in PlantSpecies)
#   data/specimens-complete.csv   the unfiltered specimen table (net + pan)
#   data/spec.Rdata               the netted specimens the models use
#
# Output (data/independent/):
#   floral_cover.csv   site, date, plant: quadrats flowering, summed cover
#   plant_names.csv    network plant name -> canonical name, survey names, how sure
#   pan_bees.csv       site, date, bee species: pan-trap specimens
#   pan_samples.csv    site, date: pan colours and pans with a catch, times
#   site_dates.csv     every netting date of the networks: is there a floral
#                      survey (veg_quads: quadrats with a flower, 0 if the
#                      survey found none) and a pan sample for it, weather,
#                      session times
#   coverage.txt       the summary printed at the end
#
# Usage: Rscript R/variants/independent_abundance.R

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})
out_dir <- "data/independent"
dir.create(out_dir, showWarnings = FALSE)
load("data/spec.Rdata")
load("data/veg-complete.RData")
full <- read.csv("data/specimens-complete.csv")
net_plants <- sort(unique(spec$PlantGenusSpecies))
net_bees <- sort(unique(spec$GenusSpecies))

# ---------------------------------------------------------------------------
# Floral surveys

# Plant synonyms are merged with the shared map of R/plant_names.R, which
# load_spec() also applies to the networks. `spec` here is the raw table, so
# plant_names.csv documents the original names.
source("R/plant_names.R")
canon <- canon_plant
net_canon <- sort(unique(canon(net_plants)))

veg <- dd |>
  filter(!is.na(PlantSpecies), PlantSpecies != "") |>
  transmute(Site, Date, Quad, syd,
            plant = strsplit(PlantSpecies, ";"), cover = strsplit(CoverScores, ";"))
aligned <- lengths(veg$plant) == lengths(veg$cover)
veg_long <- veg[aligned, ] |>
  unnest(c(plant, cover)) |>
  mutate(plant = trimws(plant), cover = suppressWarnings(as.numeric(cover))) |>
  filter(plant != "")
veg_long <- veg_long |> mutate(plant_survey = plant, plant = canon(plant))

floral <- veg_long |>
  group_by(Site, Date, syd, plant) |>
  summarise(quads = n_distinct(Quad), cover_sum = sum(cover, na.rm = TRUE),
            cover_missing = sum(is.na(cover)), .groups = "drop") |>
  left_join(veg_long |> group_by(Site, Date) |>
              summarise(quads_survey = n_distinct(Quad), .groups = "drop"),
            by = c("Site", "Date")) |>
  mutate(in_networks = plant %in% net_canon)

survey_names <- sort(unique(veg_long$plant_survey))
plant_names <- tibble(network_name = net_plants, canonical = canon(net_plants)) |>
  left_join(plant_map[c("name", "status")], by = c("network_name" = "name")) |>
  mutate(status = coalesce(status, "same name"),
         survey_names = vapply(canonical, function(cn)
           paste(survey_names[canon(survey_names) == cn], collapse = "; "), ""),
         in_surveys = survey_names != "",
         network_specimens = as.integer(table(spec$PlantGenusSpecies)[network_name])) |>
  arrange(canonical)

# ---------------------------------------------------------------------------
# Pan traps

pan <- full |> filter(NetPan == "pan")
pan_bees <- pan |>
  filter(BeeNonbee == "bee", Genus != "") |>
  mutate(identified = Species != "" & !grepl("^sp\\.", Species)) |>
  count(Site, Date, Year, species = GenusSpecies, identified, name = "count") |>
  mutate(in_networks = species %in% net_bees)
pan_samples <- pan |>
  group_by(Site, Date, Year) |>
  summarise(specimens = n(), bees = sum(BeeNonbee == "bee"),
            unsorted = sum(BeeNonbee == ""),           # rows with no identification at all
            colours = n_distinct(PanColor[PanColor != ""]),
            pans_with_catch = n_distinct(paste(PanColor, PanNumber)[PanColor != ""]),
            start = first(StartTime), end = first(EndTime), .groups = "drop")

# ---------------------------------------------------------------------------
# The netting dates of the networks, and what exists for each

site_dates <- spec |>
  group_by(SiteYear, Site, Date, syd.veg) |>
  summarise(net_specimens = n(), net_start = first(StartTime), net_end = first(EndTime),
            temp_start = suppressWarnings(as.numeric(first(TempStart))),
            temp_end = suppressWarnings(as.numeric(first(TempEnd))),
            wind_start = suppressWarnings(as.numeric(first(WindStart))),
            wind_end = suppressWarnings(as.numeric(first(WindEnd))),
            sky_start = first(SkyStart), sky_end = first(SkyEnd), .groups = "drop") |>
  # every survey, including the ones that found nothing in flower
  left_join(distinct(dd, syd, veg_date = Date) |>
              left_join(floral |> group_by(syd) |>
                          summarise(veg_plants = n(), veg_quads = first(quads_survey), .groups = "drop"),
                        by = "syd") |>
              mutate(veg_plants = coalesce(veg_plants, 0L), veg_quads = coalesce(veg_quads, 0L)),
            by = c("syd.veg" = "syd")) |>
  left_join(select(pan_samples, Site, Date, pan_bees = bees, pan_unsorted = unsorted),
            by = c("Site", "Date")) |>
  mutate(has_veg = !is.na(veg_date), has_pan = !is.na(pan_bees),
         veg_gap_days = as.numeric(as.Date(veg_date) - as.Date(Date)))

write.csv(floral, file.path(out_dir, "floral_cover.csv"), row.names = FALSE)
write.csv(plant_names, file.path(out_dir, "plant_names.csv"), row.names = FALSE)
write.csv(pan_bees, file.path(out_dir, "pan_bees.csv"), row.names = FALSE)
write.csv(pan_samples, file.path(out_dir, "pan_samples.csv"), row.names = FALSE)
write.csv(site_dates, file.path(out_dir, "site_dates.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# Coverage summary

netted_pd <- spec |> distinct(syd = syd.veg, plant = canon(PlantGenusSpecies))
fl_key <- paste(floral$syd, floral$plant)
netted_bd <- spec |> count(Site, Date, species = GenusSpecies, name = "net")
pb_id <- pan_bees |> filter(identified)
bd <- netted_bd |> left_join(select(pb_id, Site, Date, species, pan = count), by = c("Site", "Date", "species"))
pan_only <- pb_id |> semi_join(distinct(spec, Site, Date), by = c("Site", "Date")) |>
  anti_join(netted_bd, by = c("Site", "Date", "species"))
lines <- c(
  "FLORAL SURVEYS",
  sprintf("  quadrat rows: %d; dropped, names and scores not aligned: %d", nrow(veg), sum(!aligned)),
  sprintf("  species x quadrat records: %d; with no numeric cover score: %d", nrow(veg_long), sum(is.na(veg_long$cover))),
  sprintf("  network plant names: %d; distinct plants after merging synonyms: %d; found in the surveys: %d",
          length(net_plants), length(net_canon), sum(net_canon %in% floral$plant)),
  sprintf("  netting dates with a survey: %d of %d (same day: %d)", sum(site_dates$has_veg), nrow(site_dates),
          sum(site_dates$veg_gap_days == 0, na.rm = TRUE)),
  sprintf("  plant x date with a netted bee: %d; that plant in the survey of the date: %d", nrow(netted_pd),
          sum(paste(netted_pd$syd, netted_pd$plant) %in% fl_key)),
  sprintf("  surveyed network plant x netting date with no netted bee: %d",
          sum(!(fl_key[floral$in_networks & floral$syd %in% spec$syd.veg] %in% paste(netted_pd$syd, netted_pd$plant)))),
  "PAN TRAPS",
  sprintf("  pan specimens: %d; bees: %d; not sorted at all: %d", nrow(pan), sum(pan$BeeNonbee == "bee"), sum(pan$BeeNonbee == "")),
  sprintf("  pan bees identified to species: %d; genus or 'sp.' only: %d", sum(pb_id$count), sum(pan_bees$count[!pan_bees$identified])),
  sprintf("  netting dates with a pan sample: %d of %d (missing by year: %s)", sum(site_dates$has_pan), nrow(site_dates),
          paste(names(table(substr(site_dates$Date[!site_dates$has_pan], 1, 4))),
                table(substr(site_dates$Date[!site_dates$has_pan], 1, 4)), sep = ": ", collapse = ", ")),
  sprintf("  network bees (%d) found in pans on netting dates: %d", length(net_bees),
          sum(net_bees %in% semi_join(pb_id, distinct(spec, Site, Date), by = c("Site", "Date"))$species)),
  sprintf("  bee x date netted: %d; same species in that date's pans: %d", nrow(bd), sum(!is.na(bd$pan))),
  sprintf("  bee x date in pans but not netted: %d (%d of network species)", nrow(pan_only), sum(pan_only$in_networks))
)
writeLines(lines, file.path(out_dir, "coverage.txt"))
cat(lines, sep = "\n")
cat("\nNetwork plants not in the surveys:\n"); print(plant_names$network_name[!plant_names$in_surveys])
cat("\nNames merged:\n"); print(as.data.frame(filter(plant_names, status != "same name")))
