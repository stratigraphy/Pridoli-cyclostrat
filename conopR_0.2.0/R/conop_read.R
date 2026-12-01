## Read CONOP9 output back into R

.read_num_table <- function(file) {
  x <- readLines(file, warn = FALSE)
  x <- x[nzchar(trimws(x))]
  if (!length(x)) {
    return(NULL)
  }
  rows <- strsplit(trimws(x), "\\s+")
  nc <- max(lengths(rows))
  m <- matrix(NA_real_, length(rows), nc)
  for (i in seq_along(rows)) {
    v <- suppressWarnings(as.numeric(rows[[i]]))
    m[i, seq_along(v)] <- v
  }
  m
}

#' Read the results of a CONOP9 run
#'
#' @param dir run folder.
#' @return object of class \code{conop_result}: a list with
#'   \describe{
#'     \item{composite}{data.frame: event, type, name, composite level (scaled as
#'       COMPOSTYPE), rank, and for dated beds the young/old age limits}
#'     \item{placed}{matrix of placed levels (rows: events, columns: sections),
#'       i.e. the multidimensional line of correlation}
#'     \item{observed}{matrix of observed levels (NA = not observed)}
#'     \item{extension}{matrix of range extensions}
#'     \item{penalty}{total penalty of the best sequence}
#'     \item{cfg, data}{the configuration and the input data}
#'   }
#' @export
conop_read <- function(dir) {
  cfg <- conop_read_cfg(file.path(dir, "CONOP9.CFG"))
  dfile <- file.path(dir, "conopR_data.rds")
  data <- if (file.exists(dfile)) { readRDS(dfile) } else { NULL }
  o <- cfg$getout
  fname <- function(v) {
    if (is.null(v) || toupper(substr(v, 1, 3)) == "OFF") {
      return(NA_character_)
    }
    file.path(dir, sub("^(ADD|NEW)", "", v, ignore.case = TRUE))
  }
  ev_names <- NULL
  if (!is.null(data)) {
    ev_names <- data$events
  } else {
    ef <- fname(cfg$getinn$EVENTFILE)
    if (!is.na(ef) && file.exists(ef)) {
      ln <- readLines(ef, warn = FALSE)
      ln <- ln[nzchar(trimws(ln))]
      id <- as.integer(sub("^\\s*(\\d+).*$", "\\1", ln))
      nm <- sub("^\\s*\\d+\\s+'[^']*'\\s+'(.*)'\\s*$", "\\1", ln)
      nm <- sub("^\\*[ 0-9]{2}[FL]\\*", "", nm)
      ev_names <- data.frame(id = id, event = trimws(nm), stringsAsFactors = FALSE)
    }
  }
  type_lab <- c("-3" = "BOB", "-2" = "DIS", "-1" = "APP", "0" = "GAP", "1" = "FAD",
      "2" = "LAD", "3" = "MID", "4" = "ASH", "5" = "AGE")

  res <- list(cfg = cfg, data = data, dir = dir)
  cf <- fname(o$COMPOSFILE)
  if (!is.na(cf) && file.exists(cf)) {
    m <- .read_num_table(cf)
    comp <- data.frame(event = as.integer(m[, 1]), type = as.integer(m[, 2]),
        level = m[, 4], rank = as.integer(m[, 5]), stringsAsFactors = FALSE)
    comp$type_label <- unname(type_lab[as.character(comp$type)])
    comp$name <- if (is.null(ev_names)) { NA_character_ } else { ev_names$event[match(comp$event, ev_names$id)] }
    comp$age_young <- ifelse(comp$type == 5L, m[, 7], NA_real_)
    comp$age_old <- ifelse(comp$type == 5L, m[, 8], NA_real_)
    comp <- comp[order(comp$level, comp$rank), ]
    rownames(comp) <- NULL
    res$composite <- comp
    res$compostype <- o$COMPOSTYPE
  }
  sec_names <- NULL
  if (!is.null(data)) {
    sec_names <- data$sections$section
  }
  mats <- c(placed = "PLCDFILE", observed = "OBSDFILE", extension = "EXTNFILE")
  for (nm in names(mats)) {
    k <- mats[[nm]]
    f <- fname(o[[k]])
    if (is.na(f) || !file.exists(f)) {
      next
    }
    m <- .read_num_table(f)
    mm <- m[, -(1:2), drop = FALSE]
    if (!is.null(sec_names) && ncol(mm) == length(sec_names)) {
      colnames(mm) <- sec_names
    }
    rn <- paste(m[, 1], type_lab[as.character(m[, 2])], sep = "_")
    rownames(mm) <- rn
    if (k == "OBSDFILE") {
      mm[mm == 0] <- NA
    }
    attr(mm, "event") <- as.integer(m[, 1])
    attr(mm, "type") <- as.integer(m[, 2])
    res[[nm]] <- mm
  }
  mf <- file.path(dir, o$UNLOADMAIN)
  if (file.exists(mf)) {
    x <- readLines(mf, warn = FALSE)
    hit <- grep("TOTAL PENALTY FOR BEST SEQUENCE", x, value = TRUE)
    if (length(hit)) {
      res$penalty <- as.numeric(sub(".*:\\s*", "", hit[1]))
    }
  }
  class(res) <- "conop_result"
  res
}

#' @export
print.conop_result <- function(x, ...) {
  cat("CONOP9 result in", x$dir, "\n")
  if (!is.null(x$penalty)) {
    cat("  total penalty of best sequence:", x$penalty, "\n")
  }
  if (!is.null(x$composite)) {
    cat(sprintf("  composite (%s): %d events, levels %.2f - %.2f\n", x$compostype,
        nrow(x$composite), min(x$composite$level), max(x$composite$level)))
  }
  invisible(x)
}

#' Dated events in a CONOP composite, ready for \code{\link{calibrate_composite}}
#'
#' @param res a \code{conop_result}.
#' @return data.frame with columns name, x (composite level), age, sd (1-sigma),
#'   assuming the young/old limits written to the load file are +-2 sigma.
#' @export
conop_dates <- function(res) {
  cp <- res$composite
  d <- cp[cp$type == 5L, ]
  data.frame(name = d$name, x = d$level, age = (d$age_young + d$age_old) / 2,
      sd = (d$age_old - d$age_young) / 4, stringsAsFactors = FALSE)
}

#' Position of named events in a CONOP composite
#'
#' @param res \code{conop_result}.
#' @param name event names.
#' @param type "FAD", "LAD", ... (recycled).
#' @return numeric composite levels.
#' @export
conop_level <- function(res, name, type = "FAD") {
  cp <- res$composite
  type <- rep(conop_type_code(type), length.out = length(name))
  out <- rep(NA_real_, length(name))
  for (i in seq_along(name)) {
    hit <- which(cp$name == name[i] & cp$type == type[i])
    if (length(hit)) {
      out[i] <- cp$level[hit[1]]
    }
  }
  out
}
