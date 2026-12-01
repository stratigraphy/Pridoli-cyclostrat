## Build CONOP9 input data (LOADFILE, SECTFILE, EVENTFILE) from tidy R tables.

.conop_type_codes <- c(
  BOB = -3L, DIS = -2L, APP = -1L, GAP = 0L,
  FAD = 1L, LAD = 2L, MID = 3L, ASH = 4L, AGE = 5L
)

## default 'moves permitted' per event type (CONOP9 Reference C.4.1.2)
.conop_default_moves <- c(
  "-3" = 3L, "-2" = 2L, "-1" = 1L, "0" = 0L,
  "1" = 1L, "2" = 2L, "3" = 3L, "4" = 0L, "5" = 0L
)

#' Convert event-type labels to CONOP9 integer codes
#'
#' @param type character labels (FAD, LAD, MID, ASH, AGE, APP, DIS, BOB) or
#'   integer codes.
#' @return integer vector of CONOP9 event-type codes.
#' @export
conop_type_code <- function(type) {
  if (is.numeric(type)) {
    out <- as.integer(type)
  } else {
    key <- toupper(trimws(as.character(type)))
    key[key %in% c("FO", "FOD", "BASE")] <- "FAD"
    key[key %in% c("LO", "LOD", "TOP")] <- "LAD"
    key[key %in% c("MARKER", "BED", "BENTONITE")] <- "ASH"
    key[key %in% c("DATE", "DATED")] <- "AGE"
    out <- unname(.conop_type_codes[key])
  }
  bad <- is.na(out) | !(out %in% .conop_type_codes)
  if (any(bad)) {
    stop("Unknown event type(s): ", paste(unique(type[bad]), collapse = ", "))
  }
  out
}

#' Turn a sample-by-sample occurrence list into FAD/LAD records per section
#'
#' @param occ data.frame with one row per occurrence: columns \code{section},
#'   \code{taxon} and \code{level} (stratigraphic height; use negative values
#'   for depths so that values increase up-section).
#' @param section_top,section_base optional named numeric vectors (names =
#'   sections) of the measured top and base of each section. Taxa that range
#'   through the top or base should have their LAD/FAD placed there (CONOP then
#'   treats them as truncated and does not penalise them).
#' @return data.frame with columns section, event, type, level, ready for
#'   \code{\link{conop_data}}.
#' @export
conop_ranges <- function(occ, section_top = NULL, section_base = NULL) {
  need <- c("section", "taxon", "level")
  if (!all(need %in% names(occ))) {
    stop("occ needs columns: ", paste(need, collapse = ", "))
  }
  occ <- occ[!is.na(occ$level), ]
  key <- paste(occ$section, occ$taxon, sep = "\r")
  ukey <- unique(key)
  out <- vector("list", length(ukey))
  for (i in seq_along(ukey)) {
    sel <- key == ukey[i]
    lv <- occ$level[sel]
    out[[i]] <- data.frame(
      section = rep(as.character(occ$section[sel][1]), 2),
      event = rep(as.character(occ$taxon[sel][1]), 2),
      type = c("FAD", "LAD"),
      level = c(min(lv), max(lv)),
      stringsAsFactors = FALSE
    )
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  res
}

#' Assemble a CONOP9 data set
#'
#' Builds the three CONOP9 input tables (load file, section dictionary, event
#' dictionary) from one long table of observed events. Event and section numbers
#' are assigned automatically (consecutive from 1, as CONOP9 requires), levels are
#' ranked per section and the file is sorted the way CONOP9 needs it
#' (event, type, section).
#'
#' @param obs data.frame, one row per event observed in one section, with columns
#'   \describe{
#'     \item{section}{section name}
#'     \item{event}{taxon name (paired FAD/LAD/MID) or name of a marker / dated bed}
#'     \item{type}{FAD, LAD, MID, ASH (unique marker bed), AGE (dated bed), APP, DIS,
#'       BOB, or the CONOP9 integer codes}
#'     \item{level}{stratigraphic height (increasing up-section; depths negative)}
#'   }
#'   optional columns
#'   \describe{
#'     \item{moves}{0 none, 1 down only, 2 up only, 3 both (default from type)}
#'     \item{wt_up, wt_down}{relative weights for range extension (default 1)}
#'     \item{age, age_sd2}{for AGE events: age (Ma) and 2-sigma; converted to
#'       the young/old limits that CONOP9 stores in the weight fields}
#'     \item{age_young, age_old}{alternatively, the limits directly}
#'   }
#' @param sections optional data.frame with column \code{section} and optionally
#'   \code{short} (3-character nickname), \code{order} (plot order), \code{use}
#'   (1/0: use for the composite; 0 e.g. for a pseudo-section scaled in age).
#' @param labels optional data.frame with columns \code{event}, \code{type}
#'   ("FAD"/"LAD") and \code{label} (short name of the unit whose BASE this event
#'   marks, e.g. "Wen"); written to LABELFILE and tagged in EVENTFILE.
#' @param project project title (max 60 characters).
#' @return object of class \code{conop_data}.
#' @export
conop_data <- function(obs, sections = NULL, labels = NULL, project = "conopR project") {
  need <- c("section", "event", "type", "level")
  if (!all(need %in% names(obs))) {
    stop("obs needs columns: ", paste(need, collapse = ", "))
  }
  obs <- as.data.frame(obs, stringsAsFactors = FALSE)
  obs$section <- as.character(obs$section)
  obs$event <- as.character(obs$event)
  obs$type <- conop_type_code(obs$type)
  obs$level <- as.numeric(obs$level)
  if (any(is.na(obs$level))) {
    stop("Missing levels in obs")
  }

  ## ---- sections -------------------------------------------------------
  sec_names <- unique(obs$section)
  if (is.null(sections)) {
    sections <- data.frame(section = sec_names, stringsAsFactors = FALSE)
  }
  sections <- as.data.frame(sections, stringsAsFactors = FALSE)
  sections$section <- as.character(sections$section)
  miss <- setdiff(sec_names, sections$section)
  if (length(miss)) {
    sections <- rbind(sections[, "section", drop = FALSE],
        data.frame(section = miss, stringsAsFactors = FALSE))[, , drop = FALSE]
  }
  sections <- sections[sections$section %in% sec_names, , drop = FALSE]
  ns <- nrow(sections)
  if (is.null(sections$short)) {
    sections$short <- .nick(sections$section, 3)
  }
  if (is.null(sections$order)) {
    sections$order <- seq_len(ns)
  }
  if (is.null(sections$use)) {
    sections$use <- 1L
  }
  sections$id <- seq_len(ns)

  ## ---- events ---------------------------------------------------------
  paired <- obs$type %in% c(1L, 2L, 3L)
  taxa <- sort(unique(obs$event[paired]))
  others <- sort(unique(obs$event[!paired]))
  clash <- intersect(taxa, others)
  if (length(clash)) {
    stop("Names used both as taxon (FAD/LAD/MID) and as unpaired event: ",
        paste(clash, collapse = ", "))
  }
  ev <- data.frame(
    id = seq_len(length(taxa) + length(others)),
    event = c(taxa, others),
    paired = c(rep(TRUE, length(taxa)), rep(FALSE, length(others))),
    stringsAsFactors = FALSE
  )
  ev$nick <- .nick(ev$event, 8)
  ev$label <- NA_character_
  ev$label_end <- NA_character_

  ## each unpaired event number must have a single type
  for (e in others) {
    tt <- unique(obs$type[obs$event == e])
    if (length(tt) > 1) {
      stop("Unpaired event '", e, "' has more than one type: ", paste(tt, collapse = ", "))
    }
  }

  ## ---- checks on pairing --------------------------------------------
  pk <- paste(obs$section, obs$event, sep = "\r")
  for (k in unique(pk[paired])) {
    tt <- obs$type[pk == k]
    if (sum(tt == 1L) != 1L || sum(tt == 2L) != 1L || sum(tt == 3L) > 1L) {
      parts <- strsplit(k, "\r")[[1]]
      stop("Taxon '", parts[2], "' in section '", parts[1],
          "' must have exactly one FAD and one LAD (and at most one MID). ",
          "Use APP/DIS for unpaired range ends, or place the missing end at the section top/base.")
    }
    lv <- obs$level[pk == k]
    if (lv[tt == 1L] > lv[tt == 2L]) {
      parts <- strsplit(k, "\r")[[1]]
      stop("FAD above LAD for '", parts[2], "' in section '", parts[1], "'")
    }
  }

  ## ---- load file --------------------------------------------------------
  lf <- data.frame(
    event = ev$id[match(obs$event, ev$event)],
    type = obs$type,
    section = sections$id[match(obs$section, sections$section)],
    level = obs$level,
    rank = NA_integer_,
    moves = NA_integer_,
    wt_up = 1,
    wt_down = 1,
    stringsAsFactors = FALSE
  )
  if (!is.null(obs$moves)) {
    lf$moves <- as.integer(obs$moves)
  }
  nomv <- is.na(lf$moves)
  lf$moves[nomv] <- .conop_default_moves[as.character(lf$type[nomv])]
  if (!is.null(obs$wt_up)) {
    lf$wt_up[!is.na(obs$wt_up)] <- obs$wt_up[!is.na(obs$wt_up)]
  }
  if (!is.null(obs$wt_down)) {
    lf$wt_down[!is.na(obs$wt_down)] <- obs$wt_down[!is.na(obs$wt_down)]
  }
  ## dated beds: weight fields hold the young / old age limits
  isage <- lf$type == 5L
  if (any(isage)) {
    young <- rep(NA_real_, nrow(lf))
    old <- rep(NA_real_, nrow(lf))
    if (!is.null(obs$age_young)) {
      young <- obs$age_young
      old <- obs$age_old
    }
    if (!is.null(obs$age)) {
      sd2 <- if (is.null(obs$age_sd2)) { rep(0, nrow(obs)) } else { obs$age_sd2 }
      fill <- is.na(young) & !is.na(obs$age)
      young[fill] <- obs$age[fill] - sd2[fill]
      old[fill] <- obs$age[fill] + sd2[fill]
    }
    if (any(is.na(young[isage]) | is.na(old[isage]))) {
      stop("AGE events need age (+ age_sd2) or age_young/age_old")
    }
    lf$wt_up[isage] <- young[isage]
    lf$wt_down[isage] <- old[isage]
  }
  ## CONOP9 dislikes levels of exactly 0: shift that section (spacing is unchanged)
  for (s in unique(lf$section)) {
    sel <- lf$section == s
    if (any(lf$level[sel] == 0)) {
      lf$level[sel] <- lf$level[sel] + 1
      message("Section '", sections$section[s], "' has a level at 0.0; all its levels shifted by +1")
    }
  }
  ## level ranks per section
  for (s in unique(lf$section)) {
    sel <- lf$section == s
    lf$rank[sel] <- match(lf$level[sel], sort(unique(lf$level[sel])))
  }
  lf <- lf[order(lf$event, lf$type, lf$section), ]
  rownames(lf) <- NULL

  ## ---- labels -----------------------------------------------------------
  lab <- NULL
  if (!is.null(labels)) {
    labels <- as.data.frame(labels, stringsAsFactors = FALSE)
    lab <- data.frame(id = seq_len(nrow(labels)), label = substr(labels$label, 1, 3),
        stringsAsFactors = FALSE)
    for (i in seq_len(nrow(labels))) {
      j <- match(labels$event[i], ev$event)
      if (is.na(j)) {
        stop("Label event not in data: ", labels$event[i])
      }
      ev$label[j] <- lab$label[i]
      ev$label_end[j] <- sprintf("*%2d%s*", i, substr(toupper(labels$type[i]), 1, 1))
    }
  }

  out <- list(
    project = substr(project, 1, 60),
    load = lf,
    sections = sections,
    events = ev,
    labels = lab,
    n_sections = ns,
    n_taxa = length(taxa),
    n_events = length(others) + length(unique(lf$event[lf$type == 3L])),
    max_levels = max(lf$rank)
  )
  class(out) <- "conop_data"
  out
}

#' @export
print.conop_data <- function(x, ...) {
  cat("CONOP9 data set:", x$project, "\n")
  cat(sprintf("  %d sections, %d taxa (paired), %d other events, %d records, max %d levels/section\n",
      x$n_sections, x$n_taxa, x$n_events, nrow(x$load), x$max_levels))
  invisible(x)
}

## unique nicknames of at most n characters
.nick <- function(x, n) {
  base <- gsub("[^A-Za-z0-9.]", "", x)
  base[base == ""] <- "x"
  out <- substr(base, 1, n)
  dup <- duplicated(out) | duplicated(out, fromLast = TRUE)
  if (any(dup)) {
    idx <- which(dup)
    for (k in seq_along(idx)) {
      tag <- as.character(k)
      out[idx[k]] <- paste0(substr(base[idx[k]], 1, n - nchar(tag)), tag)
    }
  }
  out
}
