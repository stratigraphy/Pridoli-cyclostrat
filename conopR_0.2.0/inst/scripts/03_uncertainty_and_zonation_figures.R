## Figures for the GTS2020 Silurian recalibration:
##   Fig_uncertainty_profile  2-sigma of the age model along the composite, with
##                            the positions of dates and floating ties
##   Fig_biozonation_chart    stages and graptolite zones: GTS2020 versus the
##                            recalibrated scale (scenario A_all)
## The fit is restricted to interval_from - interval_to (default Katian to
## Lochkovian, as in script 01); the Lochkovian is resolved in the conodont zones
## of GTS2020 Fig. 22.11 above 419.0 Ma.
## Run from the folder that holds silurian_recalibration_output/.

library(conopR)

out_dir <- "silurian_recalibration_output"
n_mc <- 1000
cores <- 4
set.seed(20261026)

interval_from <- "base Katian"
interval_to <- "base Pragian"
iv <- gts2020_interval(silurian_dates(), silurian_durations(), silurian_astro_ties(),
    silurian_boundaries(), from = interval_from, to = interval_to)
bounds <- iv$bounds
dates <- iv$dates
durations <- iv$durations
ties <- iv$ties
x_rng <- range(bounds$x_gts2020)

## ---- 1. uncertainty along the composite ----------------------------------
cc <- gts2020_constraints(dates, durations, ties, bounds)
xg <- seq(x_rng[2], x_rng[1], by = -0.1)
xo <- data.frame(name = sprintf("g%03d", seq_along(xg)), x = xg)
cal_all <- calibrate_composite(cc$dates, cc$durations, x_out = xo, ties = cc$ties,
    n_mc = n_mc, spacing_sd = 0.2, cores = cores, n_knots = 260)
cal_dat <- calibrate_composite(cc$dates, NULL, x_out = xo, n_mc = n_mc, spacing_sd = 0.2, n_knots = 260,
    cores = cores)
prof <- data.frame(x = xg,
    age_all = cal_all$summary$median, pm_all_kyr = cal_all$summary$sd2 * 1000,
    age_dates = cal_dat$summary$median, pm_dates_kyr = cal_dat$summary$sd2 * 1000)
write.csv(prof, file.path(out_dir, "uncertainty_profile.csv"), row.names = FALSE)

## ---- figure helpers (pdf + tiff, soft hyphens in the pdf) -----------------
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

stage_col <- c(Tremadocian = "#33A97E", Floian = "#41B087", Dapingian = "#66C092",
    Darriwilian = "#74C69C", Sandbian = "#8CD094", Katian = "#99D69F", Hirnantian = "#A6DBAB", Rhuddanian = "#99D7B3",
    Aeronian = "#A6DCB5", Telychian = "#B3E1C2", Sheinwoodian = "#BFE6CF",
    Homerian = "#CCECDD", Gorstian = "#CCECDD", Ludfordian = "#D9F0DF",
    Pridoli = "#E6F5E1", Lochkovian = "#E5B75A", Pragian = "#E5C468", Emsian = "#E5D075")
stage_lab <- c(Tremadocian = "Tremadocian", Floian = "Floian", Dapingian = "Dap.",
    Darriwilian = "Darriwilian", Sandbian = "Sandbian", Katian = "Katian", Hirnantian = "Hirn.", Rhuddanian = "Rhuddanian",
    Aeronian = "Aeronian", Telychian = "Telychian", Sheinwoodian = "Sheinwoodian",
    Homerian = "Homerian", Gorstian = "Gorst.", Ludfordian = "Ludfordian",
    Pridoli = "Pridoli", Lochkovian = "Lochkovian", Pragian = "Prag.", Emsian = "Ems.")

## ---- 2. uncertainty profile figure -----------------------------------------
pdf(NULL, width = 7.2, height = 4.8, family = "Helvetica", encoding = "WinAnsi")
dev.control("enable")
{
  oldpar <- par(no.readonly = TRUE)
  par(mar = c(4.5, 4.5, 1, 1))
  plot(NA, xlim = rev(x_rng), ylim = c(0, max(prof$pm_dates_kyr, na.rm = TRUE) * 1.05),
      xlab = "GTS2020 age of composite level (Ma)", ylab = "Age-model uncertainty, 2 sigma (kyr)")
  st <- bounds[bounds$kind == "stage", ]
  abline(v = st$x_gts2020, col = "grey85")
  lines(prof$x, prof$pm_dates_kyr, col = "darkorange", lwd = 2)
  lines(prof$x, prof$pm_all_kyr, col = "black", lwd = 2)
  d <- cal_all$dates
  segments(d$x_min, 15, d$x_max, 15, col = "firebrick", lwd = 4)
  points(d$x, rep(15, nrow(d)), pch = 21, bg = "firebrick")
  g <- cal_all$ties
  gcol <- c("darkgreen", "darkorange3", "purple")[g$set_id]
  points(g$x, rep(45, nrow(g)), pch = 24, bg = gcol, col = gcol, cex = 0.8)
  du <- cal_all$durations
  segments(du$x_from, 75 + 8 * seq_len(nrow(du)) %% 3, du$x_to, 75 + 8 * seq_len(nrow(du)) %% 3,
      col = "steelblue")
  text(st$x_gts2020, par("usr")[4], sub("base ", "", st$boundary), srt = 90, adj = c(1.05, -0.3),
      cex = 0.55, col = "grey40")
  legend("top", inset = c(0, 0.08),
      c("dates + durations + floating records", "dates only", "U-Pb date (bar: zone range)",
          "floating tie (Sommerodde, Altajme, Cellon, Kosov)", "duration constraint"),
      col = c("black", "darkorange", "firebrick", "darkgreen", "steelblue"),
      lwd = c(2, 2, 4, NA, 1), pch = c(NA, NA, 21, 24, NA), pt.bg = c(NA, NA, "firebrick", "darkgreen", NA),
      cex = 0.65, bty = "n")
  par(oldpar)
}
fig <- recordPlot()
invisible(dev.off())
save_figure(fig, "Fig_uncertainty_profile", 7.2, 4.8)

## ---- 3. biozonation chart ---------------------------------------------------
res <- readRDS(file.path(out_dir, "recalibration_results.rds"))
zt <- res$A_all$zone_table
stt <- res$A_all$stage_table
zone_name <- bounds$zone[match(zt$boundary, bounds$boundary)]
nz <- nrow(zt)
## zone tops = next younger base
z <- data.frame(name = zone_name, base_new = zt$age_Ma, pm = zt$pm2s_kyr,
    base_gts = zt$gts2020_Ma, stringsAsFactors = FALSE)
## the youngest row is the top of the interval: it closes the last zone/stage
z$top_new <- c(z$base_new[-1], NA)
z$top_gts <- c(z$base_gts[-1], NA)
z <- z[-nz, ]
zt <- zt[-nz, ]
nz <- nz - 1
s <- data.frame(stage = sub("base ", "", stt$boundary), base_new = stt$age_Ma, pm = stt$pm2s_kyr,
    base_gts = stt$gts2020_Ma, stringsAsFactors = FALSE)
s$top_new <- c(s$base_new[-1], NA)
s$top_gts <- c(s$base_gts[-1], NA)
s <- s[-nrow(s), ]
stt <- stt[-nrow(stt), ]

pdf(NULL, width = 8.5, height = 11.5, family = "Helvetica", encoding = "WinAnsi")
dev.control("enable")
{
  oldpar <- par(no.readonly = TRUE)
  par(mar = c(1, 4.5, 3, 1))
  ylim <- c(ceiling(max(c(s$base_gts, s$base_new))) + 0.5, floor(min(c(s$top_gts, s$top_new))) - 0.5)
  plot(NA, xlim = c(0, 10), ylim = ylim, xaxt = "n", yaxt = "n", xlab = "", ylab = "Age (Ma)", yaxs = "i",
      xaxs = "i", bty = "n")
  axis(2, at = seq(2 * ceiling(ylim[2] / 2), 2 * floor(ylim[1] / 2), 2), las = 1, cex.axis = 0.8)
  ## columns: GTS2020 stage [0,0.9], zone [0.9,3.6]; links [3.6,5.2]; new zone [5.2,7.9], stage [7.9,8.8]
  draw_col <- function(x0, x1, bot, top, fill, lab, cex) {
    rect(x0, bot, x1, top, col = fill, border = "grey30", lwd = 0.5)
    h <- abs(bot - top)
    ok <- h > 0.12
    text((x0 + x1) / 2, (bot + top) / 2, ifelse(ok, lab, ""), cex = cex)
  }
  sc <- stage_col[s$stage]
  ## GTS2020 columns
  for (i in seq_len(nrow(s))) {
    draw_col(0, 0.9, s$base_gts[i], s$top_gts[i], sc[i], "", 0.6)
    text(0.45, (s$base_gts[i] + s$top_gts[i]) / 2, stage_lab[s$stage[i]], srt = 90, cex = 0.6)
  }
  zst <- bounds$stage[match(zt$boundary, bounds$boundary)]
  zfill <- adjustcolor(stage_col[zst], 0.7)
  short <- sub("^([A-Z][a-z]*\\??)\\.? ", "\\1 ", z$name)
  short <- gsub("Neocolonograptus", "N.", short)
  short <- gsub(" \\(conodont\\).*| = .*|; .*", "", short)
  short <- sub("^([A-Z])[a-z]+ ", "\\1. ", short)
  for (i in seq_len(nz)) {
    lab <- if (abs(z$base_gts[i] - z$top_gts[i]) > 0.35) { short[i] } else { "" }
    draw_col(0.9, 3.6, z$base_gts[i], z$top_gts[i], zfill[i], lab, 0.42)
  }
  ## recalibrated columns
  for (i in seq_len(nz)) {
    lab <- if (abs(z$base_new[i] - z$top_new[i]) > 0.35) { short[i] } else { "" }
    draw_col(5.2, 7.9, z$base_new[i], z$top_new[i], zfill[i], lab, 0.42)
  }
  for (i in seq_len(nrow(s))) {
    draw_col(7.9, 8.8, s$base_new[i], s$top_new[i], sc[i], "", 0.6)
    text(8.35, (s$base_new[i] + s$top_new[i]) / 2, stage_lab[s$stage[i]], srt = 90, cex = 0.6)
  }
  ## correlation lines between the same zone bases
  segments(3.6, z$base_gts, 5.2, z$base_new, col = "grey55", lwd = 0.6)
  ## +- 2 sigma of every zone base (new scale)
  segments(9.0, z$base_new - z$pm / 1000, 9.0, z$base_new + z$pm / 1000, col = "grey35")
  points(rep(9.0, nz), z$base_new, pch = 19, cex = 0.4)
  ## +- 2 sigma of stage bases (both scales)
  sb <- s[!is.na(s$pm), ]
  arrows(9.6, sb$base_new - sb$pm / 1000, 9.6, sb$base_new + sb$pm / 1000, angle = 90,
      code = 3, length = 0.02, lwd = 1.5)
  ## GTS2020 stage-base 2-sigma, drawn inside the link column
  stg <- stt$gts2020_pm2s_kyr / 1000
  arrows(3.75, stt$gts2020_Ma - stg, 3.75, stt$gts2020_Ma + stg, angle = 90, code = 3,
      length = 0.02, lwd = 1.2, col = "grey40")
  mtext(c("GTS2020", "Recalibrated (this study, scenario A_all)"), side = 3, at = c(1.8, 7.0),
      line = 1.2, cex = 0.8, font = 2)
  mtext(c("stage", "graptolite / conodont zone", "stage-base\n2 sigma", "graptolite / conodont zone", "stage"),
      side = 3, at = c(0.45, 2.25, 3.75, 6.55, 8.35), line = 0.1, cex = 0.45)
  mtext(c("zone\nbase", "stage\nbase"), side = 3, at = c(9.0, 9.6), line = 0.1, cex = 0.45)
  mtext("bars: 2 sigma", side = 3, at = 9.3, line = 1.2, cex = 0.45)
  par(oldpar)
}
fig2 <- recordPlot()
invisible(dev.off())
save_figure(fig2, "Fig_biozonation_chart", 8.5, 11.5)
cat("Done\n")
