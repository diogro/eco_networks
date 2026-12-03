#' Seasonal activity of every species on every sampling date
#'
#' Fits, for plants and for pollinators, a Poisson-lognormal mixed model
#' (lme4) to the number of specimens of each species on each date, over every
#' species of a site's pool and every date its networks were sampled, zeros
#' included:
#' `count ~ doy + doy^2 + (1 + doy + doy^2 | species) + (1 | network) +
#' (1 | species:site) + (1 | species:network) + (1 | observation)`.
#' The activity is the expected count without the observation-level effect.
#'
#' @param v A [visits()] object: the records the activities are fitted to.
#' @param dates The dates to predict on (columns network, site, date, doy).
#'   Dates absent from `v` are predicted from the seasonal curves. Use the
#'   full `dates` of the original object after [hold_out_dates()].
#' @param doy_center,doy_scale Day of year is scaled as
#'   `(doy - doy_center) / doy_scale`.
#' @return An object of class `activity`: a list with data frames `plant` and
#'   `pollinator` (network, site, date, doy, species, count, activity,
#'   predicted_only) and `fits` (model summaries).
#' @export
fit_activity <- function(v, dates = v$dates, doy_center = 160, doy_scale = 30) {
  stopifnot(inherits(v, "visits"))
  site_of <- dates$site[match(v$records$network, dates$network)]
  fitted_dates <- key(v$dates$network, v$dates$date)
  one <- function(side) {
    sp <- v$records[[side]]
    k <- key(v$records$network, v$records$date, sp)
    cnt <- rowsum(v$records$n, k)[, 1]
    pool <- unique(data.frame(site = site_of, species = sp, stringsAsFactors = FALSE))
    d <- merge(dates, pool, by = "site")
    d <- d[order(d$network, d$doy, d$species), c("network", "site", "date", "doy", "species")]
    d$count <- as.integer(cnt[key(d$network, d$date, d$species)])
    d$count[is.na(d$count)] <- 0L
    d$predicted_only <- !key(d$network, d$date) %in% fitted_dates
    d$count[d$predicted_only] <- NA_integer_
    m <- data.frame(count = d$count, species = factor(d$species), network = factor(d$network),
                    sp_site = factor(key(d$species, d$site)), sp_network = factor(key(d$species, d$network)),
                    doy_s = (d$doy - doy_center) / doy_scale, obs = factor(seq_len(nrow(d))))
    m$doy_s2 <- m$doy_s^2
    fit <- lme4::glmer(count ~ doy_s + doy_s2 + (1 + doy_s + doy_s2 | species) + (1 | network) +
                         (1 | sp_site) + (1 | sp_network) + (1 | obs),
                       family = stats::poisson, data = m[!d$predicted_only, ], nAGQ = 0,
                       control = lme4::glmerControl(optimizer = "bobyqa", calc.derivs = FALSE))
    s2_obs <- as.numeric(lme4::VarCorr(fit)$obs)
    eta <- stats::predict(fit, newdata = m, type = "link", allow.new.levels = TRUE,
                          re.form = ~ (1 + doy_s + doy_s2 | species) + (1 | network) +
                            (1 | sp_site) + (1 | sp_network))
    d$activity <- as.numeric(exp(eta + s2_obs / 2))
    rownames(d) <- NULL
    list(table = d, fit = list(fixef = lme4::fixef(fit), varcorr = as.data.frame(lme4::VarCorr(fit)),
                               species_coef = stats::coef(fit)$species, s2_obs = s2_obs))
  }
  p <- one("plant"); b <- one("pollinator")
  structure(list(plant = p$table, pollinator = b$table, fits = list(plant = p$fit, pollinator = b$fit)),
            class = "activity")
}

#' Activities estimated elsewhere
#'
#' Wraps activity tables fitted outside the package (e.g. with extra
#' covariates such as floral surveys) for [fit_latent()].
#'
#' @param plant,pollinator Data frames with columns network, date, species
#'   and activity (positive), covering every species x date of the networks.
#' @return An object of class `activity`.
#' @export
as_activity <- function(plant, pollinator) {
  chk <- function(d) {
    d <- as.data.frame(d)
    stopifnot(all(c("network", "date", "species", "activity") %in% names(d)), all(d$activity > 0))
    d$network <- as.character(d$network); d$date <- as.character(d$date); d$species <- as.character(d$species)
    d
  }
  structure(list(plant = chk(plant), pollinator = chk(pollinator), fits = NULL), class = "activity")
}

#' @export
print.activity <- function(x, ...) {
  cat(sprintf("<activity> %d plant and %d pollinator species x date rows\n", nrow(x$plant), nrow(x$pollinator)))
  invisible(x)
}
