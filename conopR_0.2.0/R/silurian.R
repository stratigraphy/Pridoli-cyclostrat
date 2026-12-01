## Silurian data: GTS2020 graptolite composite boundaries, dates, durations,
## and a wrapper that recalibrates the GTS2020 composite.

.extdata <- function(file) {
  f <- system.file("extdata", file, package = "conopR")
  if (!nzchar(f)) {
    ## running from source (devtools::load_all or source())
    cand <- file.path(getOption("conopR.source", "."), "inst", "extdata", file)
    if (file.exists(cand)) {
      f <- cand
    }
  }
  if (!nzchar(f) || !file.exists(f)) {
    stop("data file not found: ", file)
  }
  f
}

#' GTS2020 Silurian (and latest Ordovician) graptolite-zone and stage bases
#'
#' Zone and stage bases of the GTS2020 Ordovician-Silurian CONOP graptolite
#' composite, expressed as their GTS2020 spline ages (Melchin et al. 2020, Table
#' 21.1; Goldman et al. 2020, Table 20.1; Agterberg et al. 2020, Table 14A.2).
#' Because the GTS2020 spline is monotone in composite position, these ages serve
#' as a monotone stand-in for the (unpublished) CONOP composite levels: the column
#' \code{x_gts2020} is the coordinate that \code{\link{recalibrate_gts2020}} maps
#' onto new numerical ages.
#'
#' Above the Silurian-Devonian boundary the composite is extended with the
#' Lochkovian and Pragian conodont-zone bases of the GTS2020 Devonian chapter
#' (Becker et al. 2020, Fig. 22.11 and Table 22.3) up to the current base of
#' the Emsian (410.5 Ma). Their x values are GTS2020 Devonian ages, which join
#' the Ordovician-Silurian spline at 419.0 Ma. Below the Katian the composite
#' is extended with the Ordovician graptolite-zone bases of GTS2020 Table 20.1
#' down to the base of the Tremadocian (486.85 Ma).
#'
#' @return data.frame (oldest first).
#' @export
silurian_boundaries <- function() {
  b <- utils::read.csv(.extdata("gts2020_silurian_boundaries.csv"), stringsAsFactors = FALSE)
  b[order(-b$x_gts2020, b$kind == "zone"), ]
}

#' Silurian radioisotopic dates (curated)
#'
#' One row per date with its graptolite-zone position. The position is given as
#' a range from \code{zone_lo}/\code{pos_lo} to \code{zone_hi}/\code{pos_hi},
#' where \code{zone_*} is a zone base from \code{\link{silurian_boundaries}} and
#' \code{pos_*} the fraction of that zone (0 = base, 1 = top). Column \code{use}
#' holds the default selection (CA-ID-TIMS dates with a zonal position; older
#' dates of beds that were re-dated are switched off and point to their
#' replacement in \code{superseded_by}). Edit the CSV or the returned table to
#' change positions or the selection.
#'
#' @param file optional path to an edited copy of the CSV.
#' @return data.frame.
#' @export
silurian_dates <- function(file = NULL) {
  if (is.null(file)) {
    file <- .extdata("silurian_dates.csv")
  }
  d <- utils::read.csv(file, stringsAsFactors = FALSE)
  d$use <- as.logical(d$use)
  d
}

#' Silurian astrochronological durations (curated)
#'
#' Durations between two boundaries of \code{\link{silurian_boundaries}}.
#' Where a study gives no uncertainty, \code{sd2_assumed = TRUE} and the 2-sigma
#' is set to one 405-kyr cycle (stage level) or 0.2 Myr (zone level).
#'
#' @param file optional path to an edited copy of the CSV.
#' @return data.frame.
#' @export
silurian_durations <- function(file = NULL) {
  if (is.null(file)) {
    file <- .extdata("silurian_durations.csv")
  }
  d <- utils::read.csv(file, stringsAsFactors = FALSE)
  d$use <- as.logical(d$use)
  d
}

#' Floating astrochronologies tied to the Silurian graptolite composite
#'
#' One row per tie horizon of a floating (cycle-based) age model: set (record),
#' composite position as a zone range (\code{zone_lo}/\code{pos_lo} to
#' \code{zone_hi}/\code{pos_hi}; \code{pos} NA = exactly at the named
#' boundary), the record's own age of the horizon \code{t_Ma} (any zero point:
#' only the differences within a set are used), \code{sd_tie_Myr} (1-sigma error
#' of placing the horizon in the record), \code{sd_inc_Myr} (1-sigma error of
#' the increment from the next younger tie), \code{scale_sd} (relative 1-sigma
#' stretch error of the whole set). See \code{\link{calibrate_composite}}.
#'
#' @param file optional path to an edited copy of the CSV.
#' @return data.frame.
#' @export
silurian_astro_ties <- function(file = NULL) {
  if (is.null(file)) {
    file <- .extdata("silurian_astro_ties.csv")
  }
  d <- utils::read.csv(file, stringsAsFactors = FALSE)
  d$use <- as.logical(d$use)
  d
}

#' Position of a level within a graptolite zone in GTS2020 coordinates
#'
#' @param zone zone base name (column \code{boundary} of
#'   \code{\link{silurian_boundaries}}, kind "zone"), or any boundary (e.g. a
#'   stage base) when \code{frac} is NA.
#' @param frac fraction of the zone (0 = base, 1 = top); NA = exactly at the
#'   named boundary.
#' @param bounds boundary table.
#' @return numeric x (GTS2020 Ma coordinate).
#' @export
zone_position <- function(zone, frac, bounds = silurian_boundaries()) {
  zb <- bounds[bounds$kind == "zone", ]
  zb <- zb[order(-zb$x_gts2020), ]
  out <- rep(NA_real_, length(zone))
  for (i in seq_along(zone)) {
    if (is.na(zone[i]) || !nzchar(zone[i])) {
      next
    }
    if (is.na(frac[i])) {
      jb <- match(zone[i], bounds$boundary)
      if (is.na(jb)) {
        stop("Unknown boundary: ", zone[i])
      }
      out[i] <- bounds$x_gts2020[jb]
      next
    }
    j <- match(zone[i], zb$boundary)
    if (is.na(j)) {
      stop("Unknown zone base: ", zone[i])
    }
    if (j == nrow(zb)) {
      stop("No zone above ", zone[i])
    }
    out[i] <- zb$x_gts2020[j] - frac[i] * (zb$x_gts2020[j] - zb$x_gts2020[j + 1])
  }
  out
}

#' Convert the Silurian constraint tables to composite positions
#'
#' Translates the zone positions of \code{\link{silurian_dates}},
#' \code{\link{silurian_durations}} and \code{\link{silurian_astro_ties}}
#' (rows with \code{use = TRUE}) into GTS2020 composite coordinates, ready for
#' \code{\link{calibrate_composite}}, \code{\link{calibrate_cv}} or
#' \code{\link{calibrate_spacing}}.
#' @inheritParams recalibrate_gts2020
#' @return list with \code{dates}, \code{durations}, \code{ties}.
#' @export
gts2020_constraints <- function(dates = silurian_dates(), durations = silurian_durations(),
                                ties = NULL, bounds = silurian_boundaries()) {
  d <- dates[dates$use %in% TRUE, ]
  dd <- data.frame(
    name = d$id,
    x_min = zone_position(d$zone_hi, d$pos_hi, bounds),
    x_max = zone_position(d$zone_lo, d$pos_lo, bounds),
    age = d$age_Ma,
    sd2 = d$sd2_Ma,
    stringsAsFactors = FALSE
  )
  if (any(is.na(dd$x_min) | is.na(dd$x_max))) {
    stop("Dates switched on without zone position: ", paste(dd$name[is.na(dd$x_min)], collapse = ", "))
  }
  dd$x <- (dd$x_min + dd$x_max) / 2
  du <- NULL
  if (!is.null(durations)) {
    u <- durations[durations$use %in% TRUE, ]
    if (nrow(u)) {
      xf <- bounds$x_gts2020[match(u$from, bounds$boundary)]
      xt <- bounds$x_gts2020[match(u$to, bounds$boundary)]
      if (any(is.na(xf) | is.na(xt))) {
        stop("Unknown boundary names in durations: ",
            paste(unique(c(u$from[is.na(xf)], u$to[is.na(xt)])), collapse = ", "))
      }
      du <- data.frame(name = u$id, x_from = xf, x_to = xt, dur = u$dur_Myr, sd2 = u$sd2_Myr,
          stringsAsFactors = FALSE)
      ## optional: end points that lie within a zone (fraction range of the zone
      ## that starts at the named boundary)
      for (end in c("from", "to")) {
        lo <- u[[paste0(end, "_pos_lo")]]
        hi <- u[[paste0(end, "_pos_hi")]]
        if (is.null(lo)) {
          next
        }
        has <- !is.na(lo) & !is.na(hi)
        if (!any(has)) {
          next
        }
        x_lo <- rep(NA_real_, nrow(u))
        x_hi <- rep(NA_real_, nrow(u))
        x_lo[has] <- zone_position(u[[end]][has], lo[has], bounds)
        x_hi[has] <- zone_position(u[[end]][has], hi[has], bounds)
        du[[paste0("x_", end, "_min")]] <- pmin(x_lo, x_hi)
        du[[paste0("x_", end, "_max")]] <- pmax(x_lo, x_hi)
        du[[paste0("x_", end)]][has] <- (x_lo[has] + x_hi[has]) / 2
      }
    }
  }
  tg <- NULL
  if (!is.null(ties)) {
    g <- ties[ties$use %in% TRUE, ]
    if (nrow(g)) {
      x1 <- zone_position(g$zone_lo, g$pos_lo, bounds)
      x2 <- zone_position(g$zone_hi, g$pos_hi, bounds)
      tg <- data.frame(set = g$set, name = g$name, x_min = pmin(x1, x2), x_max = pmax(x1, x2),
          t = g$t_Ma, sd_tie = g$sd_tie_Myr, sd_inc = g$sd_inc_Myr, scale_sd = g$scale_sd,
          stringsAsFactors = FALSE)
      tg$x <- (tg$x_min + tg$x_max) / 2
      same <- tg$x_min == tg$x_max
      tg$x_min[same] <- NA
      tg$x_max[same] <- NA
    }
  }
  list(dates = dd, durations = du, ties = tg)
}

#' Recalibrate the GTS2020 Silurian graptolite composite
#'
#' Re-fits the age model of the GTS2020 Ordovician-Silurian graptolite composite
#' with the current set of radioisotopic dates and astrochronological durations.
#' The x coordinate is the GTS2020 spline age of each level (a monotone transform
#' of the CONOP composite position), so the smoothness penalty shrinks the
#' new model towards a uniform stretch of the GTS2020 relative spacing; with few
#' constraints the result therefore stays close to GTS2020 relative durations.
#'
#' @param dates table as returned by \code{\link{silurian_dates}} (rows with
#'   \code{use = TRUE} are used).
#' @param durations table as returned by \code{\link{silurian_durations}}, or
#'   NULL for dates only.
#' @param bounds boundary table (\code{\link{silurian_boundaries}}).
#' @param ties floating astrochronologies as returned by
#'   \code{\link{silurian_astro_ties}} (rows with \code{use = TRUE}), or NULL.
#' @param ... passed to \code{\link{calibrate_composite}} (e.g. \code{n_mc},
#'   \code{lambda}, \code{n_knots}, \code{cores}, \code{seed}).
#' @return a \code{conop_calibration}; its \code{summary} gives the new age of
#'   every boundary and \code{stage_table}/\code{zone_table} compare them with
#'   GTS2020.
#' @export
recalibrate_gts2020 <- function(dates = silurian_dates(), durations = silurian_durations(),
                                bounds = silurian_boundaries(), ties = NULL, ...) {
  cc <- gts2020_constraints(dates, durations, ties, bounds)
  dd <- cc$dates
  du <- cc$durations
  tg <- cc$ties
  xo <- data.frame(name = bounds$boundary, x = bounds$x_gts2020, stringsAsFactors = FALSE)
  xo <- xo[!duplicated(xo$name), ]
  cal <- calibrate_composite(dd, du, x_out = xo, direction = "older_up", ties = tg, ...)
  s <- cal$summary
  s$kind <- bounds$kind[match(s$name, bounds$boundary)]
  s$stage <- bounds$stage[match(s$name, bounds$boundary)]
  s$gts2020 <- bounds$x_gts2020[match(s$name, bounds$boundary)]
  s$gts2020_sd2 <- bounds$sd2_gts2020[match(s$name, bounds$boundary)]
  s$shift <- s$age - s$gts2020
  cal$summary <- s
  cal$stage_table <- .duration_table(s[s$kind == "stage", ], cal$mc[s$kind == "stage", , drop = FALSE])
  cal$zone_table <- .duration_table(s[s$kind %in% "zone", ], cal$mc[s$kind %in% "zone", , drop = FALSE])
  cal$bounds <- bounds
  class(cal) <- c("gts_recalibration", class(cal))
  cal
}

## ages + durations of successive boundaries (rows ordered oldest first).
## Ages are Monte Carlo medians; uncertainties are given as +- kyr = half the
## width of the central 95 percent interval (about 2 sigma).
.duration_table <- function(s, mc) {
  o <- order(-s$x)
  s <- s[o, ]
  n <- nrow(s)
  age <- s$age
  pm <- rep(NA_real_, n)
  if (!is.null(mc)) {
    mc <- mc[o, , drop = FALSE]
    age <- s$median
    pm <- (s$hi95 - s$lo95) / 2
  }
  dur <- rep(NA_real_, n)
  dpm <- rep(NA_real_, n)
  dg <- rep(NA_real_, n)
  for (i in seq_len(n - 1)) {
    dg[i] <- s$gts2020[i] - s$gts2020[i + 1]
    if (!is.null(mc)) {
      q <- stats::quantile(mc[i, ] - mc[i + 1, ], c(0.025, 0.5, 0.975), names = FALSE)
      dur[i] <- q[2]
      dpm[i] <- (q[3] - q[1]) / 2
    } else {
      dur[i] <- s$age[i] - s$age[i + 1]
    }
  }
  data.frame(
    boundary = s$name,
    age_Ma = round(age, 3),
    pm2s_kyr = round(pm * 1000),
    gts2020_Ma = s$gts2020,
    gts2020_pm2s_kyr = round(s$gts2020_sd2 * 1000),
    shift_kyr = round((age - s$gts2020) * 1000),
    duration_Myr = round(dur, 3),
    dur_pm2s_kyr = round(dpm * 1000),
    gts2020_duration_Myr = round(dg, 3),
    stringsAsFactors = FALSE
  )
}

#' Plot a GTS2020 recalibration
#'
#' Panel 1: new age model against the GTS2020 coordinate with dates (positions
#' as horizontal bars) and the 95 percent band. Panel 2: new minus GTS2020 age of
#' every boundary with stage boundaries labelled.
#' @param x \code{gts_recalibration}.
#' @param ... unused.
#' @export
plot.gts_recalibration <- function(x, ...) {
  oldpar <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(oldpar))
  graphics::layout(matrix(1:2, 1), widths = c(1.2, 1))
  s <- x$summary
  o <- order(s$x)
  graphics::par(mar = c(4.5, 4.5, 1.5, 1))
  xr <- rev(base::range(s$x))
  yr <- rev(base::range(c(s$lo95, s$hi95, s$age, x$dates$age), na.rm = TRUE))
  graphics::plot(NA, xlim = xr, ylim = yr, xlab = "GTS2020 age of composite level (Ma)",
      ylab = "Recalibrated age (Ma)")
  graphics::abline(0, 1, lty = 2, col = "grey50")
  st <- s[s$kind == "stage", ]
  graphics::abline(v = st$x, col = "grey85")
  if (!is.null(s$lo95)) {
    graphics::polygon(c(s$x[o], rev(s$x[o])), c(s$lo95[o], rev(s$hi95[o])),
        col = grDevices::adjustcolor("steelblue", 0.3), border = NA)
  }
  yline <- if (is.null(s$median)) { s$age } else { s$median }
  graphics::lines(s$x[o], yline[o], lwd = 2, col = "steelblue4")
  d <- x$dates
  graphics::segments(d$x_min, d$age, d$x_max, d$age, col = "firebrick", lwd = 1.5)
  graphics::segments(d$x, d$age - 2 * d$sd, d$x, d$age + 2 * d$sd, col = "firebrick")
  graphics::points(d$x, d$age, pch = 21, bg = "firebrick", cex = 0.8)
  graphics::text(d$x, d$age - 2 * d$sd, d$name, cex = 0.55, pos = 3, col = "firebrick")
  if (!is.null(x$ties)) {
    g <- x$ties
    ## a tie fits when age(x) = t + offset of its set
    offs <- x$par[length(x$knots) + g$set_id]
    gcol <- c("darkgreen", "darkorange3", "purple", "sienna", "black")[(g$set_id - 1) %% 5 + 1]
    xl <- ifelse(is.na(g$x_min), g$x, g$x_min)
    xh <- ifelse(is.na(g$x_max), g$x, g$x_max)
    graphics::segments(xl, g$t + offs, xh, g$t + offs, col = gcol)
    graphics::points(g$x, g$t + offs, pch = 24, bg = gcol, col = gcol, cex = 0.7)
    sets <- unique(g$set)
    graphics::legend("bottomright", c("dates", paste("floating:", sets)),
        pch = c(21, rep(24, length(sets))), pt.bg = c("firebrick", unique(gcol)),
        col = c("black", unique(gcol)), cex = 0.6, bty = "n")
  }
  graphics::mtext("dashed: GTS2020", side = 3, adj = 0, cex = 0.7, line = 0.2)
  graphics::par(mar = c(4.5, 7.5, 1.5, 1))
  st <- st[order(-st$x), ]
  yy <- seq_len(nrow(st))
  pm <- (st$hi95 - st$lo95) / 2
  dif <- st$median - st$gts2020
  xr2 <- base::range(c(dif - pm, dif + pm, 0), na.rm = TRUE)
  graphics::plot(dif, yy, xlim = xr2, ylim = rev(base::range(yy)) + c(0.5, -0.5),
      yaxt = "n", ylab = "", xlab = "New minus GTS2020 (Myr; bars: 2 sigma)", pch = 19)
  graphics::abline(v = 0, lty = 2, col = "grey50")
  graphics::segments(dif - pm, yy, dif + pm, yy)
  graphics::axis(2, at = yy, labels = sub("base ", "", st$name), las = 1, cex.axis = 0.75)
  invisible(NULL)
}

#' Restrict the GTS2020 recalibration to an interval of the composite
#'
#' Keeps the boundaries between two named boundaries (inclusive) and switches
#' off every date, duration and floating tie whose position range reaches
#' outside that interval. Use it to fit, for example, only the Katian to
#' Lochkovian part of the composite.
#'
#' @param dates,durations,ties tables as returned by \code{\link{silurian_dates}},
#'   \code{\link{silurian_durations}} and \code{\link{silurian_astro_ties}}
#'   (\code{durations} and \code{ties} may be NULL).
#' @param bounds boundary table (\code{\link{silurian_boundaries}}).
#' @param from,to names of the oldest and youngest boundary kept. The youngest
#'   boundary must coincide with a zone base, which closes the last zone.
#' @return list with \code{dates}, \code{durations}, \code{ties} and
#'   \code{bounds}; the switched-off rows are listed in \code{dropped}.
#' @export
gts2020_interval <- function(dates = silurian_dates(), durations = silurian_durations(),
                             ties = NULL, bounds = silurian_boundaries(),
                             from = "base Katian", to = "base Pragian") {
  x_old <- bounds$x_gts2020[match(from, bounds$boundary)]
  x_young <- bounds$x_gts2020[match(to, bounds$boundary)]
  if (is.na(x_old) || is.na(x_young) || x_old <= x_young) {
    stop("'from' and 'to' must be boundary names, 'from' older than 'to'")
  }
  tol <- 1e-9
  inside <- function(x) {
    !is.na(x) & x <= x_old + tol & x >= x_young - tol
  }
  dropped <- character(0)
  on <- dates$use %in% TRUE
  x1 <- zone_position(dates$zone_lo, dates$pos_lo, bounds)
  x2 <- zone_position(dates$zone_hi, dates$pos_hi, bounds)
  out <- on & !(inside(x1) & inside(x2))
  dates$use[out] <- FALSE
  dropped <- c(dropped, dates$id[out])
  if (!is.null(durations)) {
    on <- durations$use %in% TRUE
    xf <- bounds$x_gts2020[match(durations$from, bounds$boundary)]
    xt <- bounds$x_gts2020[match(durations$to, bounds$boundary)]
    out <- on & !(inside(xf) & inside(xt))
    durations$use[out] <- FALSE
    dropped <- c(dropped, durations$id[out])
  }
  if (!is.null(ties)) {
    on <- ties$use %in% TRUE
    x1 <- zone_position(ties$zone_lo, ties$pos_lo, bounds)
    x2 <- zone_position(ties$zone_hi, ties$pos_hi, bounds)
    out <- on & !(inside(x1) & inside(x2))
    ties$use[out] <- FALSE
    dropped <- c(dropped, paste(ties$set[out], ties$name[out], sep = ": "))
  }
  b <- bounds[inside(bounds$x_gts2020), ]
  if (!any(b$kind == "zone" & abs(b$x_gts2020 - x_young) < tol)) {
    stop("'to' must coincide with a zone base")
  }
  list(dates = dates, durations = durations, ties = ties, bounds = b, dropped = dropped)
}
