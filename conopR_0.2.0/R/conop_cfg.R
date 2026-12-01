## CONOP9.CFG: defaults, writing and reading

#' CONOP9 run parameters
#'
#' Returns the full parameter set written to CONOP9.CFG. Defaults follow the
#' "safe/standard" options of the CONOP9 manual (Sadler 2002/2011), with output
#' switched on so that \code{\link{conop_read}} finds everything, and
#' \code{PAUSES = "OFF"} so that the run proceeds without key presses.
#' Any parameter can be overridden through \code{...} using the CONOP9 keyword
#' (case-insensitive), e.g. \code{conop_cfg(PENALTY = "LEVEL", STEPS = 2000)}.
#'
#' @param ... CONOP9 keywords and values that replace the defaults.
#' @return named list of class \code{conop_cfg} (four groups: getinn, getans,
#'   getrun, getout).
#' @export
conop_cfg <- function(...) {
  cfg <- list(
    getinn = list(
      PROJECT = "conopR project", SECTIONS = 0L, TAXA = 0L, EVENTS = 0L,
      MAX_LEVELS = 150L, MAX_LABELS = 30L,
      LOADFILE = "conop.dat", PREPFILE = "OFF",
      SECTFILE = "conop.sct", SECTTAGFILE = "OFF", SECTTAGS = "OFF",
      LABELFILE = "OFF", EVENTFILE = "conop.evt",
      EVENTTAGFILE = "OFF", EVENTTAGS = "OFF", BESTKNOWN = 0.0
    ),
    getans = list(
      PENALTY = "INTERVAL", LETCONTRACT = "OFF", WEIGHTING = "ON",
      USENEGATIVE = "OFF", NEARENOUGH = 0.0, EXCLUSIVES = "NO",
      FORCECOEX = "SL", FORCEFb4L = "ON", HOMERANGE = "SL",
      SMOOTHER = 0.0, SQUEEZER = 0.0, SHRINKER = 0.0, TEASER = 0.0,
      STACKER = "OFF"
    ),
    getrun = list(
      SOLVER = "ANNEAL", STEPS = 500L, TRIALS = 200L, STARTEMP = 200,
      RATIO = 0.98, HOODSIZE = "BIG", STARTYPE = "RAND", STARTSECT = 1L,
      STARTEVENT = 0L, SHOWMOVIES = "OFF", TRAJECTORY = "OFF",
      VIDEOMODE = "SVGA", PAUSES = "OFF",
      CURVFILE = "OFFcurve.grd", CRV2FILE = "OFFcurve2.grd"
    ),
    getout = list(
      COLUMNS = 7L, UNLOADMAIN = "outmain.txt",
      FITS_OUT = "ON", CNFG_OUT = "ON", SEQN_OUT = "ON", INCR_OUT = "ON",
      LOC_OUT = "ON", OBS_OUT = "ON", COMP_OUT = "ON",
      UNLOADSECT = "outsect.txt", SECT_OUT = "ON",
      UNLOADEVNT = "outevnt.txt", EVNT_OUT = "ON", COEX_OUT = "OFF",
      CULLFILE = "cull.txt", RUNLOGFILE = "runlog.txt", SOLNLIST = "OFF",
      STARTFILE = "soln.dat", STEPFILE = "OFF", BESTARTFILE = "bestsoln.dat",
      COMPOSFILE = "cmpst.dat", COMPOSNMBR = 0L, COMPOSTYPE = "ZST",
      OBSDFILE = "obsd.dat", PLCDFILE = "plcd.dat", EXTNFILE = "extn.dat",
      COEXISTFILE = "coex.dat", FAD_LADFILE = "fb4l.dat", ORDERFILE = "ordr.dat"
    )
  )
  class(cfg) <- "conop_cfg"
  conop_cfg_set(cfg, ...)
}

#' Change CONOP9 parameters
#' @param cfg a \code{conop_cfg} object.
#' @param ... keyword = value pairs.
#' @return the modified \code{conop_cfg}.
#' @export
conop_cfg_set <- function(cfg, ...) {
  args <- list(...)
  if (!length(args)) {
    return(cfg)
  }
  for (nm in names(args)) {
    found <- FALSE
    for (g in names(cfg)) {
      hit <- which(toupper(names(cfg[[g]])) == toupper(nm))
      if (length(hit)) {
        cfg[[g]][[hit[1]]] <- args[[nm]]
        found <- TRUE
      }
    }
    if (!found) {
      stop("Unknown CONOP9 parameter: ", nm)
    }
  }
  cfg
}

.cfg_value <- function(v) {
  if (is.character(v)) {
    return(paste0("'", v, "'"))
  }
  if (is.integer(v)) {
    return(as.character(v))
  }
  if (is.numeric(v)) {
    return(formatC(v, format = "f", digits = 4))
  }
  as.character(v)
}

#' Write CONOP9.CFG
#' @param cfg \code{conop_cfg} object.
#' @param file output path (CONOP9 always reads \code{CONOP9.CFG} from the
#'   folder it runs in).
#' @return the file path, invisibly.
#' @export
conop_write_cfg <- function(cfg, file) {
  heads <- c(
    getinn = "PARAMETERS THAT IDENTIFY THE INPUT DATA",
    getans = "PARAMETERS THAT ALTER THE BEST SOLUTION",
    getrun = "PARAMETERS THAT INFLUENCE EFFICIENCY OF SEARCH FOR BEST SOLUTION",
    getout = "PARAMETERS THAT DETERMINE THE NATURE AND LOCATION OF OUTPUT"
  )
  txt <- c(
    "_____________________________________________________________",
    "_ CONOP9.CFG written by the conopR R package",
    paste0("_ ", format(Sys.time(), "%Y-%m-%d %H:%M")),
    "_____________________________________________________________"
  )
  for (g in names(cfg)) {
    txt <- c(txt, paste0("____ ", heads[[g]]), paste0(" &", g))
    for (nm in names(cfg[[g]])) {
      txt <- c(txt, sprintf(" %s=%s", nm, .cfg_value(cfg[[g]][[nm]])))
    }
    txt <- c(txt, " /")
  }
  con <- file(file, open = "wb")
  on.exit(close(con), add = TRUE)
  writeLines(txt, con, sep = "\r\n")
  invisible(file)
}

#' Read a CONOP9.CFG file into a \code{conop_cfg} object
#' @param file path to a CONOP9.CFG.
#' @return \code{conop_cfg}.
#' @export
conop_read_cfg <- function(file) {
  x <- readLines(file, warn = FALSE)
  x <- sub("\\s+$", "", x)
  cfg <- conop_cfg()
  grp <- NA_character_
  for (ln in x) {
    if (grepl("^\\s*_", ln) || !nzchar(trimws(ln))) {
      next
    }
    if (grepl("^\\s*&", ln)) {
      grp <- tolower(sub("^\\s*&(\\w+).*$", "\\1", ln))
      next
    }
    if (grepl("^\\s*/", ln)) {
      grp <- NA_character_
      next
    }
    if (is.na(grp) || !grepl("=", ln)) {
      next
    }
    key <- trimws(sub("=.*$", "", ln))
    val <- trimws(sub("^[^=]*=", "", ln))
    val <- sub("\\s+\\(.*$", "", val)
    val <- gsub("\u2018", "'", val, fixed = TRUE)
    val <- gsub("\u2019", "'", val, fixed = TRUE)
    if (startsWith(val, "'")) {
      val <- sub("^'([^']*)'?.*$", "\\1", val)
    } else {
      num <- suppressWarnings(as.numeric(val))
      if (!is.na(num)) {
        val <- if (grepl("\\.", val)) { num } else { as.integer(num) }
      }
    }
    if (is.null(cfg[[grp]])) {
      cfg[[grp]] <- list()
    }
    hit <- which(toupper(names(cfg[[grp]])) == toupper(key))
    if (length(hit)) {
      cfg[[grp]][[hit[1]]] <- val
    } else {
      cfg[[grp]][[key]] <- val
    }
  }
  cfg
}

#' @export
print.conop_cfg <- function(x, ...) {
  for (g in names(x)) {
    cat("&", g, "\n", sep = "")
    for (nm in names(x[[g]])) {
      cat(sprintf("  %-12s = %s\n", nm, .cfg_value(x[[g]][[nm]])))
    }
  }
  invisible(x)
}
