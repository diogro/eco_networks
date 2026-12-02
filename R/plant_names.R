# Plant names changed during the study, and the specimen table and the
# floral surveys carry old and new names for the same plant (old names up to
# about 2011, new ones from 2013). canon_plant() maps every name to one
# canonical name. "synonym": the same species under another name. "likely":
# a less specific or close name; applied, but worth a botanist's eye.
# load_spec() (R/holdout.R) applies it, so every model sees merged plants.

plant_map <- data.frame(
  name = c("Melilotus alba", "Rubus discolor", "Symphyotrichum chilensis", "Aster chilensis",
           "Lotus purshianus", "Rhamnus californica", "Zauschneria californica",
           "Alyssum sp.", "Polygonum arenastrum", "Artemesia sp.", "Lavandula officinalis",
           "Aster sp."),
  canonical = c("Melilotus albus", "Rubus armeniacus", "Symphyotrichum chilense",
                "Symphyotrichum chilense", "Acmispon americanus", "Frangula californica",
                "Epilobium canum", "Lobularia maritima", "Polygonum aviculare",
                "Artemisia douglasii", "Lavandula sp.", "Symphyotrichum chilense"),
  status = c(rep("synonym", 7), rep("likely", 5))
)

canon_plant <- function(x) {
  i <- match(x, plant_map$name)
  ifelse(is.na(i), x, plant_map$canonical[i])
}
