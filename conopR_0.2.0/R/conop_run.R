## Write a CONOP9 run folder, run CONOP9.EXE from R, wait for the results.

#' Write all CONOP9 input files into a run folder
#'
#' @param data a \code{\link{conop_data}} object.
#' @param dir run folder (created if needed).
#' @param cfg a \code{\link{conop_cfg}} object; SECTIONS, TAXA, EVENTS,
#'   MAX_LEVELS, PROJECT and the input file names are filled in from \code{data}.
#' @return the completed \code{conop_cfg} (invisibly).
#' @export
conop_write <- function(data, dir, cfg = conop_cfg()) {
  if (!inherits(data, "conop_data")) {
    stop("data must be a conop_data object (see conop_data())")
  }
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  cfg <- conop_cfg_set(cfg,
      PROJECT = data$project,
      SECTIONS = as.integer(data$n_sections),
      TAXA = as.integer(data$n_taxa),
      EVENTS = as.integer(data$n_events),
      MAX_LEVELS = as.integer(max(150L, data$max_levels + 10L)))
  if (identical(toupper(cfg$getinn$LOADFILE), "OFF")) {
    cfg$getinn$LOADFILE <- "conop.dat"
  }
  lf <- data$load
  load_txt <- sprintf("%d %d %d %.4f %d %d %.4f %.4f",
      lf$event, lf$type, lf$section, lf$level, lf$rank, lf$moves, lf$wt_up, lf$wt_down)
  .write_crlf(load_txt, file.path(dir, cfg$getinn$LOADFILE))

  sc <- data$sections
  sect_txt <- sprintf("%d '%s' %d '%s' %d", sc$id, sc$short, as.integer(sc$order),
      substr(gsub("'", "", sc$section), 1, 40), as.integer(sc$use))
  if (toupper(substr(cfg$getinn$SECTFILE, 1, 3)) != "OFF") {
    .write_crlf(sect_txt, file.path(dir, cfg$getinn$SECTFILE))
  }

  ev <- data$events
  nm <- gsub("'", "", ev$event)
  tag <- ifelse(is.na(ev$label_end), "", ev$label_end)
  evt_txt <- sprintf("%d '%s' '%s%s'", ev$id, ev$nick, tag, nm)
  if (toupper(substr(cfg$getinn$EVENTFILE, 1, 3)) != "OFF") {
    .write_crlf(evt_txt, file.path(dir, cfg$getinn$EVENTFILE))
  }
  if (!is.null(data$labels)) {
    if (toupper(substr(cfg$getinn$LABELFILE, 1, 3)) == "OFF") {
      cfg$getinn$LABELFILE <- "conop.lbl"
    }
    lb <- data$labels
    .write_crlf(sprintf("%d '%s'", lb$id, lb$label), file.path(dir, cfg$getinn$LABELFILE))
    cfg$getinn$MAX_LABELS <- as.integer(max(cfg$getinn$MAX_LABELS, nrow(lb) + 1L))
  }
  conop_write_cfg(cfg, file.path(dir, "CONOP9.CFG"))
  saveRDS(data, file.path(dir, "conopR_data.rds"))
  invisible(cfg)
}

.write_crlf <- function(txt, file) {
  con <- file(file, open = "wb")
  on.exit(close(con), add = TRUE)
  writeLines(txt, con, sep = "\r\n")
}

#' Locate the CONOP9 executable
#'
#' Looks at \code{exe}, then the option \code{conopR.exe}, then the
#' environment variable \code{CONOP9_EXE}.
#' @param exe optional path.
#' @return normalised path to the executable.
#' @export
conop_exe <- function(exe = NULL) {
  if (is.null(exe)) {
    exe <- getOption("conopR.exe", Sys.getenv("CONOP9_EXE", ""))
  }
  if (!nzchar(exe) || !file.exists(exe)) {
    stop("CONOP9 executable not found. Set options(conopR.exe = 'D:/path/CONOP9ver8p11.exe') ",
        "or pass exe = ...")
  }
  normalizePath(exe, winslash = "/")
}

#' Run CONOP9 from R
#'
#' Copies the executable into the run folder under a unique name, starts it
#' there (CONOP9 reads \code{CONOP9.CFG} from its own folder), waits until the
#' search has finished and all output files are written, and then closes the
#' program (CONOP9 is a Windows QuickWin program that would otherwise stay open
#' on its graphics menu). On Linux/macOS the program is run through Wine.
#'
#' @param dir run folder written by \code{\link{conop_write}}.
#' @param exe path to CONOP9 executable (see \code{\link{conop_exe}}).
#' @param mode "auto": wait for the output files and close CONOP9 automatically;
#'   "interactive": start CONOP9 and wait until you close it yourself (to use its
#'   graphics menu); "detach": start it and return immediately.
#' @param timeout maximum run time in seconds (mode "auto").
#' @param settle seconds that the output files must remain unchanged before the
#'   run is considered complete.
#' @param poll polling interval in seconds.
#' @param wine command used to run Windows programs on Linux/macOS.
#' @param verbose print progress.
#' @return a \code{conop_result} (see \code{\link{conop_read}}) for modes "auto"
#'   and "interactive"; the process id for "detach".
#' @export
conop_run <- function(dir, exe = NULL, mode = c("auto", "interactive", "detach"),
                      timeout = 3600, settle = 5, poll = 1, wine = "wine", verbose = TRUE) {
  mode <- match.arg(mode)
  exe <- conop_exe(exe)
  dir <- normalizePath(dir, winslash = "/", mustWork = TRUE)
  cfg_file <- file.path(dir, "CONOP9.CFG")
  if (!file.exists(cfg_file)) {
    stop("No CONOP9.CFG in ", dir, " (use conop_write() first)")
  }
  cfg <- conop_read_cfg(cfg_file)
  outs <- .conop_output_files(cfg)
  ## remove stale output so that completion can be detected
  for (f in outs) {
    p <- file.path(dir, f)
    if (file.exists(p)) {
      file.remove(p)
    }
  }
  run_name <- sprintf("CONOP9_%s.exe", format(Sys.time(), "%H%M%OS3"))
  run_name <- gsub("[^A-Za-z0-9_.]", "", run_name)
  file.copy(exe, file.path(dir, run_name), overwrite = TRUE)
  on.exit(.try_remove(file.path(dir, run_name)), add = TRUE)

  oldwd <- getwd()
  on.exit(setwd(oldwd), add = TRUE)
  setwd(dir)
  windows <- .Platform$OS.type == "windows"
  t0 <- Sys.time()
  if (verbose) {
    message("Running CONOP9 in ", dir)
  }
  if (mode == "interactive") {
    if (windows) {
      system2(file.path(dir, run_name), wait = TRUE)
    } else {
      system2(wine, run_name, wait = TRUE, stdout = FALSE, stderr = FALSE)
    }
    return(conop_read(dir))
  }
  if (windows) {
    system2(file.path(dir, run_name), wait = FALSE, invisible = FALSE)
  } else {
    system2(wine, run_name, wait = FALSE, stdout = FALSE, stderr = FALSE)
  }
  if (mode == "detach") {
    return(invisible(run_name))
  }
  done <- FALSE
  last_sig <- ""
  stable_since <- Sys.time()
  main <- file.path(dir, cfg$getout$UNLOADMAIN)
  while (!done) {
    Sys.sleep(poll)
    .wine_dismiss()
    el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    if (el > timeout) {
      .conop_kill(run_name, wine)
      stop("CONOP9 did not finish within ", timeout, " s (outputs so far left in ", dir, ")")
    }
    present <- file.exists(file.path(dir, outs))
    if (!all(present) || !file.exists(main)) {
      next
    }
    info <- file.info(file.path(dir, outs))
    sig <- paste(info$size, as.numeric(info$mtime), collapse = ";")
    if (!identical(sig, last_sig)) {
      last_sig <- sig
      stable_since <- Sys.time()
      next
    }
    if (as.numeric(difftime(Sys.time(), stable_since, units = "secs")) >= settle) {
      done <- TRUE
    }
  }
  .conop_kill(run_name, wine)
  if (verbose) {
    message(sprintf("CONOP9 finished in %.1f s", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  conop_read(dir)
}

## output files that a run with the given cfg will write
.conop_output_files <- function(cfg) {
  o <- cfg$getout
  f <- character()
  if (!is.null(o$UNLOADMAIN)) {
    f <- c(f, o$UNLOADMAIN)
  }
  for (k in c("COMPOSFILE", "OBSDFILE", "PLCDFILE", "EXTNFILE")) {
    v <- o[[k]]
    if (!is.null(v) && toupper(substr(v, 1, 3)) != "OFF") {
      f <- c(f, sub("^(ADD|NEW)", "", v, ignore.case = TRUE))
    }
  }
  if (identical(toupper(o$SECT_OUT), "ON")) {
    f <- c(f, o$UNLOADSECT)
  }
  if (identical(toupper(o$EVNT_OUT), "ON")) {
    f <- c(f, o$UNLOADEVNT)
  }
  unique(f)
}

.conop_kill <- function(run_name, wine = "wine") {
  if (.Platform$OS.type == "windows") {
    suppressWarnings(system2("taskkill", c("/F", "/IM", run_name), stdout = FALSE, stderr = FALSE))
  } else {
    ps <- suppressWarnings(system2("ps", c("-eo", "pid,args"), stdout = TRUE, stderr = FALSE))
    hit <- grepl(run_name, ps, fixed = TRUE) & !grepl("ps -eo", ps, fixed = TRUE)
    pids <- suppressWarnings(as.integer(sub("^\\s*(\\d+).*$", "\\1", ps[hit])))
    pids <- pids[!is.na(pids) & pids != Sys.getpid()]
    for (pid in pids) {
      tools::pskill(pid)
    }
  }
  Sys.sleep(1)
  invisible(NULL)
}

## Under Wine, CONOP9's QuickWin runtime may show an "Internal Error" box at
## start-up; pressing OK lets the run continue. Dismiss it automatically when
## xdotool is available.
.wine_dismiss <- function() {
  if (.Platform$OS.type == "windows" || !nzchar(Sys.which("xdotool"))) {
    return(invisible(NULL))
  }
  suppressWarnings(system2("xdotool", c("search", "--name", shQuote("QuickWin Error"),
      "windowfocus", "--sync", "key", "Return"), stdout = FALSE, stderr = FALSE, timeout = 5))
  invisible(NULL)
}

.try_remove <- function(f) {
  for (i in 1:10) {
    if (!file.exists(f)) {
      break
    }
    ok <- suppressWarnings(file.remove(f))
    if (ok) {
      break
    }
    Sys.sleep(0.5)
  }
  invisible(NULL)
}

#' Run several CONOP9 replicates (different random starts)
#'
#' Simulated annealing is stochastic; replicate runs show how stable the
#' composite is. Each replicate runs in its own sub-folder, optionally in
#' parallel (PSOCK cluster, works on Windows).
#'
#' @param data \code{conop_data}.
#' @param dir parent folder; replicates go to \code{dir/rep_001}, ...
#' @param n number of replicates.
#' @param cfg \code{conop_cfg}.
#' @param cores number of simultaneous CONOP9 processes.
#' @param ... passed to \code{\link{conop_run}}.
#' @return list of \code{conop_result}.
#' @export
conop_replicates <- function(data, dir, n = 5, cfg = conop_cfg(), cores = 1, ...) {
  dirs <- file.path(dir, sprintf("rep_%03d", seq_len(n)))
  for (d in dirs) {
    conop_write(data, d, cfg)
  }
  args <- list(...)
  one <- function(d, args) {
    do.call(conopR::conop_run, c(list(dir = d, verbose = FALSE), args))
  }
  cores <- min(as.integer(cores), n, parallel::detectCores(logical = FALSE), na.rm = TRUE)
  if (cores < 2) {
    out <- vector("list", n)
    for (k in seq_len(n)) {
      out[k] <- list(one(dirs[k], args))
    }
    return(out)
  }
  cl <- parallel::makePSOCKcluster(cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterEvalQ(cl, suppressPackageStartupMessages(library(conopR)))
  parallel::clusterExport(cl, "one", envir = environment())
  parallel::parLapply(cl, dirs, one, args = args)
}
