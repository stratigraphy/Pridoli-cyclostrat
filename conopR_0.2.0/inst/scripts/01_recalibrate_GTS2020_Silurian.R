## Recalibrate the GTS2020 Silurian graptolite composite (Melchin et al. 2020)
## with the radioisotopic dates, published astrochronological durations and the
## floating astrochronologies of Sommerodde-1, Altajme and Cellon (ties), plus the
## Polish GR, Milaiciai-103, Kosov and Balticor durations. The composite in the
## package runs from the base of the Ordovician to the base of the Emsian; the
## fit is restricted to interval_from - interval_to (default: Katian to
## Lochkovian, so that the Silurian is bracketed by Katian and Lochkovian
## constraints on both sides).
##
## Output (in out_dir):
##   stage_ages_<scenario>.csv, zone_ages_<scenario>.csv  new boundary ages (Ma) +- 2 sigma (kyr)
##   constraint_fit_<scenario>.csv                         residuals of every constraint
##   spacing_test.csv                                     leave-one-out test of the spacing error
##   Fig_recalibration.pdf / .tif                         age model + shift per stage
##
## Edit silurian_dates.csv / silurian_durations.csv / silurian_astro_ties.csv
## (copies are written to out_dir on the first run; set the *_file variables to
## your edited copies) to switch constraints on/off or change their positions.

library(conopR)

out_dir <- "silurian_recalibration_output"
dates_file <- NULL          # e.g. file.path(out_dir, "silurian_dates_edit.csv")
durations_file <- NULL      # e.g. file.path(out_dir, "silurian_durations_edit.csv")
ties_file <- NULL           # e.g. file.path(out_dir, "silurian_astro_ties_edit.csv")
n_mc <- 2000                # Monte Carlo draws
interval_from <- "base Katian"   # oldest boundary fitted
interval_to <- "base Pragian"     # youngest boundary fitted (top of the Lochkovian)
n_knots <- 260              # knot spacing ~0.16 GTS-Myr over 452.8-412.4 Ma: resolves single zones
cores <- 4                  # PSOCK workers (Windows OK)
set.seed(20261025)

dir.create(out_dir, showWarnings = FALSE)
dates <- silurian_dates(dates_file)
durations <- silurian_durations(durations_file)
ties <- silurian_astro_ties(ties_file)
bounds <- silurian_boundaries()
iv <- gts2020_interval(dates, durations, ties, bounds, from = interval_from, to = interval_to)
cat("Switched off (outside", interval_from, "-", interval_to, "):", iv$dropped, "\n")
## dates whose zone range lies inside the interval (used by scenario E)
in_range <- dates$zone_lo %in% iv$bounds$boundary & dates$zone_hi %in% iv$bounds$boundary &
    !(dates$id %in% iv$dropped)
dates <- iv$dates
durations <- iv$durations
ties <- iv$ties
bounds <- iv$bounds
if (!file.exists(file.path(out_dir, "silurian_dates_edit.csv"))) {
  write.csv(dates, file.path(out_dir, "silurian_dates_edit.csv"), row.names = FALSE)
  write.csv(durations, file.path(out_dir, "silurian_durations_edit.csv"), row.names = FALSE)
  write.csv(ties, file.path(out_dir, "silurian_astro_ties_edit.csv"), row.names = FALSE)
}

## ---- 1. how uncertain is the relative spacing of the composite? --------
## leave-one-out: predict each date from the others for several spacing errors
cc <- gts2020_constraints(dates, durations, ties, bounds)
sp <- calibrate_spacing(cc$dates, cc$durations, n_mc = 50, n_knots = 150, cores = cores, ties = cc$ties)
write.csv(sp$table, file.path(out_dir, "spacing_test.csv"), row.names = FALSE)
## The leave-one-out test uses the dates only. The floating ties resolve the
## spacing at zone scale, where the GTS2020 composite and the cycle-counted
## records differ by up to a factor of ~2 (e.g. griestoniensis, crenulata), so
## a floor of 0.2 is kept for the composite-spacing error.
spacing_sd <- max(sp$best, 0.2)
cat("Composite spacing error used (spacing_sd):", spacing_sd, "\n")

## ---- 2. scenarios ----------------------------------------------------------
scen <- list()

## A: everything switched on: CA-ID-TIMS dates (incl. Altajme re-dates),
##    published astrochronological durations, own durations (Polish GR,
##    Milaiciai-103, Balticor) and the floating Sommerodde-1, Altajme, Cellon
##    (conodont + graptolite levels, split at the hiatus) and Kosov
##    astrochronologies (recommended)
scen$A_all <- list(dates = dates, durations = durations, ties = ties)

## B: as A without WNH15 (2012 date of the same lab/tracer generation as the
##    Gotland dates that were re-dated 0.4-1.05 Myr younger)
dB <- dates
dB$use[dB$id == "S6"] <- FALSE
scen$B_all_noWNH15 <- list(dates = dB, durations = durations, ties = ties)

## C: dates + published durations only (the previous version of this script)
own <- c("POL1", "MIL1", "KOS1", "BAL1")
uC <- durations
uC$use[uC$id %in% own] <- FALSE
uC$use[uC$id %in% c("T1", "A1", "A2")] <- TRUE
scen$C_published_only <- list(dates = dates, durations = uC, ties = NULL)

## D: radioisotopic dates only
scen$D_dates_only <- list(dates = dates, durations = NULL, ties = NULL)

## E: replay of the GTS2020 Silurian date set (check against GTS2020)
dE <- dates
dE$use <- dE$in_GTS2020 == "yes" & !is.na(dE$zone_lo) & nzchar(dE$zone_lo) & in_range
scen$E_GTS2020_dates <- list(dates = dE, durations = NULL, ties = NULL)

## F: as A without the cyclostratigraphic Hirnantian durations (Jin 2020,
##    Yong 2025): lets the CA-ID-TIMS dates of Zhang et al. 2025 (Wangjiawan,
##    Beigong), which imply a Hirnantian of only ~0.3 Myr, decide
uF <- durations
uF$use[uF$id %in% c("J3", "Y1")] <- FALSE
scen$F_no_Hirnantian_cyclo <- list(dates = dates, durations = uF, ties = ties)

## G: as A without the Wanhe dates of Ling et al. 2019 (possible interlaboratory
##    offset against Zhang et al. 2025 for the same zones)
dG <- dates
dG$use[dG$id %in% c("LG1", "LG2", "LG3", "LG4")] <- FALSE
scen$G_no_Ling2019 <- list(dates = dG, durations = durations, ties = ties)

res <- list()
for (nm in names(scen)) {
  cat("\n==== scenario", nm, "====\n")
  cal <- recalibrate_gts2020(scen[[nm]]$dates, scen[[nm]]$durations, bounds,
      ties = scen[[nm]]$ties, n_mc = n_mc, spacing_sd = spacing_sd, cores = cores, n_knots = n_knots)
  print(cal)
  write.csv(cal$stage_table, file.path(out_dir, sprintf("stage_ages_%s.csv", nm)), row.names = FALSE)
  write.csv(cal$zone_table, file.path(out_dir, sprintf("zone_ages_%s.csv", nm)), row.names = FALSE)
  write.csv(cal$residuals, file.path(out_dir, sprintf("constraint_fit_%s.csv", nm)), row.names = FALSE)
  res[[nm]] <- cal
}
print(res$A_all$stage_table, row.names = FALSE)
saveRDS(res, file.path(out_dir, "recalibration_results.rds"))

## ---- 3. figure -----------------------------------------------------------
soft_hyphen <- function(v) {
  if (inherits(v, "NativeSymbolInfo")) {
    return(v)
  }
  if (is.character(v)) {
    return(gsub("(?<=[[:alnum:])~])-", "­", v, perl = TRUE))
  }
  if (is.list(v) || is.call(v) || is.expression(v)) {
    for (i in seq_along(v)) {
      if (!is.null(v[[i]]) && !is.symbol(v[[i]])) {
        v[[i]] <- soft_hyphen(v[[i]])
      }
    }
  }
  v
}
fig_file <- function(path) {
  if (file.exists(path) && !file.remove(path)) {
    stop(path, " is open in another program")
  }
  path
}
save_figure <- function(fig, name, width, height) {
  pdf(fig_file(file.path(out_dir, paste0(name, ".pdf"))), width = width, height = height,
      onefile = FALSE, bg = "white", family = "Helvetica", encoding = "WinAnsi", useDingbats = FALSE)
  fig_pdf <- fig
  fig_pdf[[1]] <- soft_hyphen(fig[[1]])
  replayPlot(fig_pdf)
  invisible(dev.off())
  tiff(fig_file(file.path(out_dir, paste0(name, ".tif"))), width = width, height = height, units = "in",
      res = 300, compression = "lzw", family = "sans", bg = "white")
  replayPlot(fig)
  invisible(dev.off())
}

pdf(NULL, width = 10, height = 5.5, family = "Helvetica", encoding = "WinAnsi")
dev.control("enable")
{
  plot(res$A_all)
}
fig <- recordPlot()
invisible(dev.off())
save_figure(fig, "Fig_recalibration", 10, 5.5)

## stage-base comparison of the scenarios
pdf(NULL, width = 7, height = 7, family = "Helvetica", encoding = "WinAnsi")
dev.control("enable")
{
  oldpar <- par(no.readonly = TRUE)
  par(mar = c(4.5, 8, 1, 1))
  st0 <- res$A_all$stage_table
  yy <- seq_len(nrow(st0))
  cols <- c("black", "steelblue", "darkorange", "forestgreen", "grey50", "purple", "goldenrod")
  off <- seq(-0.33, 0.33, length.out = length(res))
  xr <- range(c(-4, 3))
  plot(NA, xlim = xr, ylim = rev(range(yy)) + c(0.5, -0.5), yaxt = "n", ylab = "",
      xlab = "Stage-base age minus GTS2020 (Myr; bars: 2 sigma)")
  abline(v = 0, lty = 2, col = "grey60")
  for (k in seq_along(res)) {
    st <- res[[k]]$stage_table
    dif <- st$age_Ma - st$gts2020_Ma
    segments(dif - st$pm2s_kyr / 1000, yy + off[k], dif + st$pm2s_kyr / 1000, yy + off[k], col = cols[k])
    points(dif, yy + off[k], pch = 19, col = cols[k], cex = 0.6)
  }
  segments(-st0$gts2020_pm2s_kyr / 1000, yy + 0.42, st0$gts2020_pm2s_kyr / 1000, yy + 0.42, col = "firebrick", lwd = 3)
  axis(2, at = yy, labels = sub("base ", "", st0$boundary), las = 1, cex.axis = 0.8)
  legend("bottomleft", c(names(res), "GTS2020 2-sigma"), col = c(cols[seq_along(res)], "firebrick"),
      lwd = c(rep(1, length(res)), 3), pch = c(rep(19, length(res)), NA), cex = 0.7, bty = "n")
  par(oldpar)
}
fig2 <- recordPlot()
invisible(dev.off())
save_figure(fig2, "Fig_scenarios", 7, 7)
cat("\nDone. Results in", normalizePath(out_dir), "\n")
