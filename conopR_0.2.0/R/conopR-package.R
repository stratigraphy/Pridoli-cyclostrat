#' conopR: run CONOP9 from R and recalibrate composite time scales
#'
#' Workflow:
#' \enumerate{
#'   \item \code{\link{conop_ranges}} / \code{\link{conop_data}}: build the
#'     CONOP9 input from range charts (one row per FAD/LAD/marker/date).
#'   \item \code{\link{conop_cfg}}: run parameters (CONOP9.CFG).
#'   \item \code{\link{conop_write}} + \code{\link{conop_run}}: write the run
#'     folder and run CONOP9.EXE (Windows; Wine elsewhere) unattended.
#'   \item \code{\link{conop_read}}: composite sequence, line of correlation,
#'     penalties.
#'   \item \code{\link{calibrate_composite}}: age model through dates and
#'     astrochronological durations with Monte Carlo uncertainty.
#'   \item \code{\link{recalibrate_gts2020}}: the same for the GTS2020 Silurian
#'     graptolite composite with the curated \code{\link{silurian_dates}} and
#'     \code{\link{silurian_durations}}.
#' }
#' @keywords internal
#' @importFrom stats predict
"_PACKAGE"
