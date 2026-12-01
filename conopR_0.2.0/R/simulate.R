#' Simulate a stratigraphic data set with known true ages
#'
#' Generates taxon ranges and dated ash beds on a true time axis and samples them
#' in sections with different, variable accumulation rates, incomplete sampling
#' and truncated section ends. Useful to test a full conopR workflow (CONOP9 run
#' plus age calibration) against a known answer.
#'
#' @param n_taxa number of taxa.
#' @param n_sections number of sections.
#' @param n_ash number of dated ash beds.
#' @param age_range true age span (Ma), older first.
#' @param p_detect probability that a taxon present in a section is detected at
#'   a given sampled horizon.
#' @param seed random seed (NULL for none).
#' @return list with \code{obs} (input for \code{\link{conop_data}}),
#'   \code{truth} (true FAD/LAD/ash ages) and \code{sections}.
#' @export
conop_simulate <- function(n_taxa = 30, n_sections = 6, n_ash = 4,
                           age_range = c(440, 430), p_detect = 0.6, seed = NULL) {
  if (!is.null(seed)) {
    set.seed(seed)
  }
  old <- max(age_range)
  young <- min(age_range)
  span <- old - young
  fad <- stats::runif(n_taxa, young, old)
  dur <- stats::rexp(n_taxa, 1 / (span / 4))
  lad <- pmax(fad - dur, young - span * 0.05)
  taxa <- sprintf("Taxon_%02d", seq_len(n_taxa))
  ash_age <- sort(stats::runif(n_ash, young + 0.1 * span, old - 0.1 * span), decreasing = TRUE)
  ash <- sprintf("Ash_%d", seq_len(n_ash))
  truth <- rbind(
    data.frame(event = taxa, type = "FAD", age = fad, stringsAsFactors = FALSE),
    data.frame(event = taxa, type = "LAD", age = lad, stringsAsFactors = FALSE),
    data.frame(event = ash, type = "AGE", age = ash_age, stringsAsFactors = FALSE)
  )
  obs_list <- list()
  sec_names <- sprintf("Section_%s", LETTERS[seq_len(n_sections)])
  for (s in seq_len(n_sections)) {
    ## section covers a random sub-interval
    s_old <- old - stats::runif(1, 0, 0.3) * span
    s_young <- young + stats::runif(1, 0, 0.3) * span
    ## piecewise-variable accumulation rate (m/Myr)
    knots <- seq(s_young, s_old, length.out = 6)
    rate <- exp(stats::rnorm(5, log(stats::runif(1, 2, 20)), 0.5))
    thick <- c(0, cumsum(rev(rate) * diff(knots)))
    age2h <- function(a) {
      stats::approx(rev(knots), thick, xout = a, rule = 2)$y
    }
    hs <- sort(stats::runif(round(stats::runif(1, 25, 60)), 0, max(thick)))
    hage <- stats::approx(thick, rev(knots), xout = hs)$y
    for (i in seq_len(n_taxa)) {
      present <- hage <= fad[i] & hage >= lad[i]
      seen <- present & (stats::runif(length(hs)) < p_detect)
      if (sum(seen) == 0) {
        next
      }
      lv <- hs[seen]
      obs_list[[length(obs_list) + 1]] <- data.frame(section = sec_names[s], event = taxa[i],
          type = c("FAD", "LAD"), level = round(c(min(lv), max(lv)) + 1, 2), stringsAsFactors = FALSE)
    }
    for (j in seq_len(n_ash)) {
      if (ash_age[j] < s_old && ash_age[j] > s_young && stats::runif(1) < 0.6) {
        obs_list[[length(obs_list) + 1]] <- data.frame(section = sec_names[s], event = ash[j],
            type = "AGE", level = round(age2h(ash_age[j]) + 1, 2), stringsAsFactors = FALSE)
      }
    }
  }
  obs <- do.call(rbind, obs_list)
  obs$age <- NA_real_
  obs$age_sd2 <- NA_real_
  ia <- obs$type == "AGE"
  measured <- round(ash_age + stats::rnorm(n_ash, 0, 0.1), 3)
  obs$age[ia] <- measured[match(obs$event[ia], ash)]
  obs$age_sd2[ia] <- 0.2
  list(obs = obs, truth = truth, sections = sec_names)
}
