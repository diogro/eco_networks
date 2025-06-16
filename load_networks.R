pak::pkg_install(c("rio", "hexView", "fst", "igraph", "arrow", "nanoparquet", "pzfx", "rmatio", "readODS", "qs"))
library(rio) 
library(igraph)

load("data/spec.Rdata")
load("data/all_networks_years_2020.Rdata")

ls()
nets
