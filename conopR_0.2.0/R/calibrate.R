## Calibrate a composite section (or any monotone stratigraphic coordinate) to
## numerical age with radioisotopic dates and astrochronological durations.
##
## Model: age(x) is piecewise linear on a grid of knots with non-negative
## increments (so age is monotone in x). The increments are found by penalised
## weighted least squares:
##   sum(((age(x_i) - A_i) / s_i)^2) + sum(((age(x_to_j) - age(x_from_j) - D_j) / s_j)^2)
##     + lambda * sum(diff(rate)^2)
## where rate = increment per unit x. lambda -> Inf gives a constant rate
## (linear rescaling of x); small lambda follows the data closely. Uncertainty is
## propagated by Monte Carlo: dates, durations and the x-positions of the
## constraints are drawn from their uncertainty distributions and the model is
## refitted for every draw (optionally with a randomly drawn lambda).

.basis_rows <- function(t, knots) {
  K <- length(knots)
  h <- diff(knots)
  W <- matrix(0, length(t), K - 1)
  for (k in seq_len(K - 1)) {
    W[, k] <- pmin(pmax((t - knots[k]) / h[k], 0), 1)
  }
  W
}

## Fit for one set of constraints; all positions already oriented (age increases
## with t). `cons` holds
##   td, A, sA          dates (position, age, 1-sigma)
##   tf, tt, D, sD      durations (lower and upper position, duration, 1-sigma)
##   tg, G, sG, gset    floating ties (position, floating age, 1-sigma, set index)
## The parameter vector is c(a0, u_1..u_{K-1}, T_1..T_F): intercept, non-negative
## increments of the piecewise-linear age model and one free offset per floating
## set (so a floating astrochronology constrains only relative ages).
.fit_once_R <- function(cons, knots, lambda, start = NULL) {
  K <- length(knots)
  h <- diff(knots)
  nF <- if (length(cons$gset)) { max(cons$gset) } else { 0L }
  np <- K + nF
  rows <- list()
  y <- numeric()
  w <- numeric()
  # constraints with a position range (interval mode): hinge rows at both ends of the range
  hl <- list()
  hh <- list()
  hy <- numeric()
  hw <- numeric()
  iv_d <- if (is.null(cons$tdl)) { rep(FALSE, length(cons$td)) } else { !is.na(cons$tdl) }
  if (any(!iv_d)) {
    k <- which(!iv_d)
    rows[[length(rows) + 1]] <- cbind(1, .basis_rows(cons$td[k], knots), matrix(0, length(k), nF))
    y <- c(y, cons$A[k])
    w <- c(w, 1 / cons$sA[k])
  }
  if (any(iv_d)) {
    k <- which(iv_d)
    hl[[length(hl) + 1]] <- cbind(1, .basis_rows(cons$tdl[k], knots), matrix(0, length(k), nF))
    hh[[length(hh) + 1]] <- cbind(1, .basis_rows(cons$tdh[k], knots), matrix(0, length(k), nF))
    hy <- c(hy, cons$A[k])
    hw <- c(hw, 1 / cons$sA[k])
  }
  if (length(cons$tf)) {
    Wt <- .basis_rows(cons$tt, knots)
    Wf <- .basis_rows(cons$tf, knots)
    rows[[length(rows) + 1]] <- cbind(0, Wt - Wf, matrix(0, length(cons$tf), nF))
    y <- c(y, cons$D)
    w <- c(w, 1 / cons$sD)
  }
  if (length(cons$tg)) {
    E <- matrix(0, length(cons$tg), nF)
    E[cbind(seq_along(cons$tg), cons$gset)] <- -1
    iv_g <- if (is.null(cons$tgl)) { rep(FALSE, length(cons$tg)) } else { !is.na(cons$tgl) }
    if (any(!iv_g)) {
      k <- which(!iv_g)
      rows[[length(rows) + 1]] <- cbind(1, .basis_rows(cons$tg[k], knots), E[k, , drop = FALSE])
      y <- c(y, cons$G[k])
      w <- c(w, 1 / cons$sG[k])
    }
    if (any(iv_g)) {
      k <- which(iv_g)
      hl[[length(hl) + 1]] <- cbind(1, .basis_rows(cons$tgl[k], knots), E[k, , drop = FALSE])
      hh[[length(hh) + 1]] <- cbind(1, .basis_rows(cons$tgh[k], knots), E[k, , drop = FALSE])
      hy <- c(hy, cons$G[k])
      hw <- c(hw, 1 / cons$sG[k])
    }
  }
  if (!length(rows)) {
    rows[[1]] <- matrix(0, 0, np)
  }
  B <- do.call(rbind, rows)
  HL <- if (length(hl)) { do.call(rbind, hl) * hw } else { NULL }
  HH <- if (length(hh)) { do.call(rbind, hh) * hw } else { NULL }
  hyw <- hy * hw
  Aw <- B * w
  bw <- y * w
  ## smoothness on rate = u / h  (first differences of rate)
  Dm <- matrix(0, max(K - 2, 0), np)
  for (k in seq_len(K - 2)) {
    Dm[k, k + 1] <- -1 / h[k]
    Dm[k, k + 2] <- 1 / h[k + 1]
  }
  ## make lambda dimensionless: scale by knot spacing and by a typical rate
  rate0 <- 1
  if (length(cons$td) >= 2 && diff(range(cons$td)) > 0) {
    rate0 <- abs(diff(range(cons$A)) / diff(range(cons$td)))
  } else if (length(cons$tf)) {
    rate0 <- sum(cons$D) / sum(abs(cons$tt - cons$tf))
  }
  if (!is.finite(rate0) || rate0 <= 0) {
    rate0 <- 1
  }
  Dm <- Dm * mean(h) / rate0
  AtA <- crossprod(Aw)
  Atb <- crossprod(Aw, bw)
  H <- AtA + lambda * crossprod(Dm)
  # hinge part: penalise only an observed age outside the modelled ages of the two ends of its range
  hinge <- function(p) {
    if (is.null(HL)) {
      return(list(f = 0, g = 0))
    }
    rl <- pmax(as.numeric(HL %*% p) - hyw, 0)
    rh <- pmin(as.numeric(HH %*% p) - hyw, 0)
    list(f = sum(rl^2) + sum(rh^2), g = 2 * (as.numeric(crossprod(HL, rl)) + as.numeric(crossprod(HH, rh))))
  }
  fn <- function(p) {
    r <- Aw %*% p - bw
    sum(r^2) + lambda * sum((Dm %*% p)^2) + hinge(p)$f
  }
  gr <- function(p) {
    as.numeric(2 * (H %*% p - Atb)) + hinge(p)$g
  }
  if (is.null(start) || length(start) != np) {
    H0 <- H
    b0 <- Atb
    if (!is.null(HL)) {
      M <- (HL + HH) / 2
      H0 <- H0 + crossprod(M)
      b0 <- b0 + crossprod(M, hyw)
    }
    p0 <- tryCatch(as.numeric(solve(H0 + diag(1e-9, np), b0)), error = function(e) {
      NULL
    })
    if (is.null(p0)) {
      p0 <- c(mean(cons$A), rep(0.01, K - 1), rep(0, nF))
    }
    p0[2:K] <- pmax(p0[2:K], 1e-6)
  } else {
    p0 <- start
  }
  lower <- c(-Inf, rep(0, K - 1), rep(-Inf, nF))
  opt <- stats::optim(p0, fn, gr, method = "L-BFGS-B", lower = lower,
      control = list(maxit = 5000, factr = 1e5))
  opt$par
}

.predict_age <- function(p, t, knots) {
  as.numeric(cbind(1, .basis_rows(t, knots)) %*% p[seq_along(knots)])
}

.draw_pos <- function(x, xmin, xmax) {
  out <- x
  u <- !is.na(xmin) & !is.na(xmax) & xmax > xmin
  if (any(u)) {
    out[u] <- stats::runif(sum(u), xmin[u], xmax[u])
  }
  out
}

#' Calibrate a composite section with dates and durations
#'
#' @param dates data.frame of radioisotopic (or other absolute) ages with columns
#'   \code{name}, \code{x} (position in composite / time-scale coordinate),
#'   \code{age} (Ma) and \code{sd2} (2-sigma, Ma) or \code{sd} (1-sigma).
#'   Optional: \code{x_min}, \code{x_max} (uncertainty range of the position,
#'   drawn uniformly in the Monte Carlo; \code{x} is then taken as midpoint if
#'   missing), \code{use} (logical).
#' @param durations optional data.frame of durations (e.g. astrochronology) with
#'   columns \code{name}, \code{x_from}, \code{x_to} (positions of the two
#'   bounding levels), \code{dur} (Myr) and \code{sd2} or \code{sd}. Optional
#'   \code{x_from_min/max}, \code{x_to_min/max}, \code{use}.
#' @param x_out data.frame with \code{name} and \code{x} (e.g. zone and stage
#'   bases) at which ages are reported; if NULL a regular grid.
#' @param direction "older_up" if x increases with age (e.g. an age-like
#'   coordinate such as GTS ages), "younger_up" if x increases up-section (CONOP
#'   composite levels, heights).
#' @param n_knots number of knots of the piecewise-linear age model. The knot
#'   spacing must resolve the shortest interval whose accumulation rate the
#'   constraints can determine (e.g. one graptolite zone).
#' @param lambda smoothing weight; NULL selects it with \code{lambda_method}.
#' @param lambda_method "discrepancy" (default): the smoothest lambda whose fit
#'   has chi-square not larger than the number of constraints, i.e. the data are
#'   fitted within their uncertainties and no more smoothing is imposed than the
#'   data allow (see \code{\link{calibrate_discrepancy}}). "cv": leave-one-out
#'   cross validation (\code{\link{calibrate_cv}}); with mutually supporting,
#'   densely spaced constraints CV can favour over-smoothed models.
#' @param n_mc number of Monte Carlo draws (0 for none).
#' @param lambda_mc if TRUE, every Monte Carlo draw uses its own smoothing
#'   weight, so the uncertainty includes the choice of smoothing. When lambda is
#'   chosen by cross validation (\code{lambda = NULL}), it is drawn log-uniformly
#'   from all lambdas whose CV score is within one standard error of the
#'   minimum (the data cannot distinguish between them); otherwise within a
#'   factor \code{lambda_spread} of \code{lambda}. The reported ages are the
#'   Monte Carlo medians.
#' @param lambda_spread see \code{lambda_mc}.
#' @param spacing_sd uncertainty of the relative spacing of the composite
#'   itself (e.g. the CONOP spacing solution): in every Monte Carlo draw the x
#'   axis is warped by a random monotone function whose log accumulation rate
#'   follows a random walk; \code{spacing_sd} is the standard deviation of that
#'   log rate accumulated over one tenth of the model range (0 = off; 0.2 means
#'   that the spacing of an interval spanning a tenth of the composite is
#'   uncertain by about +-20 percent at 1 sigma). Constraints and outputs are
#'   warped together.
#' @param ties optional floating astrochronologies: data.frame with one row per
#'   tie horizon and columns \code{set} (one floating age model, e.g. a core),
#'   \code{name}, \code{x} or \code{x_min}/\code{x_max} (composite position of
#'   the horizon), \code{t} (floating age of the horizon in Myr, increasing with
#'   age; any zero point, e.g. an anchored model's ages), and optionally
#'   \code{sd_tie} (1-sigma, Myr, independent error of the tie itself, e.g. the
#'   depth bracket of a zone base), \code{sd_inc} (1-sigma, Myr, random error of
#'   the increment from the next younger tie of the same set, e.g. cycle-counting
#'   error), \code{scale_sd} (relative 1-sigma of a common stretch factor of the
#'   whole set, e.g. 405-kyr period or sedimentation-rate model error) and
#'   \code{use}. Each set gets a free offset, so it constrains relative ages
#'   only and can be combined with dates without counting an anchor twice. In the
#'   Monte Carlo the increments of a set are perturbed together (stretch factor)
#'   and individually (random walk), which keeps the correlation between ties of
#'   one record.
#' @param range optional x-range of the model (defaults to the range of all
#'   constraints and outputs, padded by 2 percent).
#' @param cores parallel PSOCK workers for the Monte Carlo.
#' @param seed random seed.
#' @return object of class \code{conop_calibration}.
#'   Besides the ages at \code{x_out} (\code{summary}, Monte Carlo draws in \code{mc}) it holds the
#'   absolute age of every tie level (floating age plus the fitted set offset): \code{tie_age} for the
#'   central fit and \code{mc_ties} (one row per tie, one column per draw).
#' @export
calibrate_composite <- function(dates, durations = NULL, x_out = NULL,
                                direction = c("older_up", "younger_up"),
                                n_knots = 80, lambda = NULL, n_mc = 1000,
                                lambda_mc = TRUE, lambda_spread = 10, spacing_sd = 0,
                                ties = NULL, range = NULL, cores = 1, seed = NULL,
                                lambda_method = c("discrepancy", "cv")) {
  direction <- match.arg(direction)
  lambda_method <- match.arg(lambda_method)
  if (!is.null(seed)) {
    set.seed(seed)
  }
  dates <- .prep_constraints(dates, "date")
  if (!is.null(durations)) {
    durations <- .prep_constraints(durations, "duration")
    if (!nrow(durations)) {
      durations <- NULL
    }
  }
  if (!is.null(ties)) {
    ties <- .prep_ties(ties)
    if (!nrow(ties)) {
      ties <- NULL
    }
  }
  if (nrow(dates) < 1) {
    stop("At least one date is needed to fix absolute age")
  }
  sgn <- if (direction == "older_up") { 1 } else { -1 }
  allx <- c(dates$x, dates$x_min, dates$x_max)
  if (!is.null(durations)) {
    allx <- c(allx, durations$x_from, durations$x_to, durations$x_from_min,
        durations$x_from_max, durations$x_to_min, durations$x_to_max)
  }
  if (!is.null(ties)) {
    allx <- c(allx, ties$x, ties$x_min, ties$x_max)
  }
  if (!is.null(x_out)) {
    allx <- c(allx, x_out$x)
  }
  allx <- allx[is.finite(allx)]
  if (is.null(range)) {
    pad <- 0.02 * diff(base::range(allx))
    range <- base::range(allx) + c(-pad, pad)
  }
  trange <- sort(sgn * range)
  knots <- seq(trange[1], trange[2], length.out = n_knots)
  if (is.null(x_out)) {
    xg <- seq(range[1], range[2], length.out = 200)
    x_out <- data.frame(name = sprintf("x%03d", seq_along(xg)), x = xg, stringsAsFactors = FALSE)
  }
  nd <- nrow(dates)
  nu <- if (is.null(durations)) { 0 } else { nrow(durations) }
  ng <- if (is.null(ties)) { 0 } else { nrow(ties) }

  cons0 <- .make_cons(dates, durations, ties, sgn, draw = FALSE)
  if (is.null(lambda) && lambda_method == "discrepancy") {
    cv <- calibrate_discrepancy(dates, durations, direction = direction, n_knots = n_knots,
        range = range, ties = ties)
    lambda <- cv$best
    lam_rng <- cv$range
  } else if (is.null(lambda)) {
    cv <- calibrate_cv(dates, durations, direction = direction, n_knots = n_knots, range = range,
        ties = ties)
    lambda <- cv$best
    lam_rng <- cv$range
  } else {
    cv <- NULL
    lam_rng <- lambda * c(1 / lambda_spread, lambda_spread)
  }
  p_best <- .fit_once(cons0, knots, lambda)
  pred_out <- .predict_age(p_best, sgn * x_out$x, knots)
  fit0 <- .constraint_fit(p_best, cons0, knots)
  res <- .residual_table(dates, durations, ties, fit0)

  mc <- NULL
  mc_ties <- NULL
  tie_age <- NULL
  if (ng > 0) {
    tie_age <- cons0$G + p_best[length(knots) + cons0$gset]
    names(tie_age) <- paste(ties$set, ties$name, sep = ": ")
  }
  if (n_mc > 0) {
    tasks <- vector("list", n_mc)
    for (i in seq_len(n_mc)) {
      cons <- .make_cons(dates, durations, ties, sgn, draw = TRUE)
      lam <- lambda
      if (lambda_mc) {
        lam <- exp(stats::runif(1, log(lam_rng[1]), log(lam_rng[2])))
      }
      tout <- sgn * x_out$x
      if (spacing_sd > 0) {
        wf <- .random_warp(knots, spacing_sd)
        cons$td <- wf(cons$td)
        cons$tf <- wf(cons$tf)
        cons$tt <- wf(cons$tt)
        cons$tg <- wf(cons$tg)
        if (!is.null(cons$tdl)) {
          cons$tdl <- wf(cons$tdl)
          cons$tdh <- wf(cons$tdh)
        }
        if (!is.null(cons$tgl)) {
          cons$tgl <- wf(cons$tgl)
          cons$tgh <- wf(cons$tgh)
        }
        tout <- wf(tout)
      }
      cons$tout <- tout
      cons$lambda <- lam
      tasks[[i]] <- cons
    }
    worker <- function(tk, knots, start) {
      p <- .fit_once(tk, knots, tk$lambda, start = start)
      # absolute age of every tie level in this draw: drawn floating age plus the fitted set offset (age(x) - T = G)
      tie_age <- if (length(tk$gset)) { tk$G + p[length(knots) + tk$gset] } else { numeric(0) }
      c(.predict_age(p, tk$tout, knots), .constraint_fit(p, tk, knots), tie_age)
    }
    res_list <- .par_run(tasks, worker, cores, knots = knots, start = p_best)
    mc_all <- do.call(cbind, res_list)
    n_out <- nrow(x_out)
    mc <- mc_all[seq_len(n_out), , drop = FALSE]
    n_con <- nrow(res)
    if (ng > 0) {
      mc_ties <- mc_all[n_out + n_con + seq_len(ng), , drop = FALSE]
      rownames(mc_ties) <- paste(ties$set, ties$name, sep = ": ")
    }
    ## residuals of the Monte Carlo median model (consistent with the reported medians)
    fit_med <- .rowquant(mc_all[n_out + seq_len(n_con), , drop = FALSE], 0.5)[, 1]
    res$fit_central <- res$fit
    res$fit <- fit_med
    res$z <- (res$fit - res$obs) / res$sd
  }
  summ <- data.frame(name = x_out$name, x = x_out$x, age = pred_out, stringsAsFactors = FALSE)
  if (!is.null(mc)) {
    q <- .rowquant(mc, c(0.025, 0.5, 0.975))
    summ$median <- q[, 2]
    summ$lo95 <- q[, 1]
    summ$hi95 <- q[, 3]
    summ$sd2 <- (q[, 3] - q[, 1]) / 2
  }
  out <- list(summary = summ, residuals = res, mc = mc, tie_age = tie_age, mc_ties = mc_ties, lambda = lambda, lambda_range = lam_rng, cv = cv,
      knots = knots, par = p_best, direction = direction, sign = sgn,
      dates = dates, durations = durations, ties = ties, chi2 = sum(res$z^2), n_constraints = nrow(res))
  class(out) <- "conop_calibration"
  out
}

## Constraint bundle for .fit_once (draw = TRUE: one Monte Carlo realisation)
## How a position range (x_min - x_max) of a date or tie is used:
##   "interval" (default): the level lies somewhere within the range; the model is only penalised when
##     the observed age falls outside the modelled ages of the two ends of the range (one-sided, hinge
##     loss). The position is thus a free nuisance parameter, set by the data, and no position is
##     assumed. Monte Carlo draws perturb the ages, not the positions.
##   "uniform": the position is drawn uniformly within the range in every Monte Carlo draw and the
##     midpoint is used in the central fit (behaviour before October 2026).
## Set with options(conopR.position_ranges = "uniform").
.range_mode <- function() {
  m <- getOption("conopR.position_ranges", "interval")
  if (!m %in% c("interval", "uniform")) {
    stop("option conopR.position_ranges must be 'interval' or 'uniform'")
  }
  m
}
.oriented_range <- function(xmin, xmax, sgn) {
  has <- !is.na(xmin) & !is.na(xmax) & xmax > xmin
  lo <- rep(NA_real_, length(xmin))
  hi <- rep(NA_real_, length(xmin))
  lo[has] <- pmin(sgn * xmin[has], sgn * xmax[has])
  hi[has] <- pmax(sgn * xmin[has], sgn * xmax[has])
  list(lo = lo, hi = hi)
}

## Positions of the ties of one floating set are drawn in stratigraphic order: the ties of a set are
## sorted by floating age t, so their positions (sgn * x, increasing with age) must not decrease with t. Draws that
## violate the order are redrawn (rejection sampling, i.e. uniform within the ranges conditional on
## the order); after 200 failed attempts the drawn positions are sorted.
.draw_pos_ordered <- function(ties, xg, sgn = 1) {
  for (s in unique(ties$set_id)) {
    k <- which(ties$set_id == s)
    if (length(k) < 2) {
      next
    }
    ok <- all(diff(sgn * xg[k]) >= 0)
    n_try <- 0
    while (!ok && n_try < 200) {
      xg[k] <- .draw_pos(ties$x[k], ties$x_min[k], ties$x_max[k])
      ok <- all(diff(sgn * xg[k]) >= 0)
      n_try <- n_try + 1
    }
    if (!ok) {
      xg[k] <- sgn * sort(sgn * xg[k])
    }
  }
  xg
}
.make_cons <- function(dates, durations, ties, sgn, draw) {
  cons <- list(td = numeric(), A = numeric(), sA = numeric(), tf = numeric(), tt = numeric(),
      D = numeric(), sD = numeric(), tg = numeric(), G = numeric(), sG = numeric(), gset = integer())
  interval <- .range_mode() == "interval"
  if (draw && !interval) {
    cons$td <- sgn * .draw_pos(dates$x, dates$x_min, dates$x_max)
  } else {
    cons$td <- sgn * dates$x
  }
  if (draw) {
    cons$A <- stats::rnorm(nrow(dates), dates$age, dates$sd)
  } else {
    cons$A <- dates$age
  }
  cons$sA <- dates$sd
  if (interval) {
    r <- .oriented_range(dates$x_min, dates$x_max, sgn)
    cons$tdl <- r$lo
    cons$tdh <- r$hi
  }
  if (!is.null(durations) && nrow(durations)) {
    if (draw) {
      a <- sgn * .draw_pos(durations$x_from, durations$x_from_min, durations$x_from_max)
      b <- sgn * .draw_pos(durations$x_to, durations$x_to_min, durations$x_to_max)
      cons$D <- pmax(stats::rnorm(nrow(durations), durations$dur, durations$sd), 0)
    } else {
      a <- sgn * durations$x_from
      b <- sgn * durations$x_to
      cons$D <- durations$dur
    }
    cons$tf <- pmin(a, b)
    cons$tt <- pmax(a, b)
    cons$sD <- durations$sd
  }
  if (!is.null(ties) && nrow(ties)) {
    if (interval) {
      r <- .oriented_range(ties$x_min, ties$x_max, sgn)
      cons$tgl <- r$lo
      cons$tgh <- r$hi
    }
    if (draw) {
      xg <- ties$x
      if (!interval) {
        xg <- .draw_pos(ties$x, ties$x_min, ties$x_max)
        if (isTRUE(getOption("conopR.ordered_ties", TRUE))) {
          xg <- .draw_pos_ordered(ties, xg, sgn)
        }
      }
      cons$tg <- sgn * xg
      G <- ties$t
      for (s in unique(ties$set_id)) {
        k <- which(ties$set_id == s)
        if (length(k) > 1) {
          stretch <- stats::rnorm(1, 1, ties$scale_sd[k[1]])
          inc <- diff(ties$t[k]) * stretch + stats::rnorm(length(k) - 1, 0, ties$sd_inc[k[-1]])
          G[k] <- ties$t[k[1]] + c(0, cumsum(inc))
        }
      }
      cons$G <- G + stats::rnorm(nrow(ties), 0, ties$sd_tie)
    } else {
      cons$tg <- sgn * ties$x
      cons$G <- ties$t
    }
    cons$sG <- ties$sd_fit
    cons$gset <- ties$set_id
  }
  cons
}

## modelled value of every constraint (dates, durations, tie ages minus set offset)
.constraint_fit <- function(p, cons, knots) {
  K <- length(knots)
  # a constraint with a position range: the modelled value nearest to the observation within the range
  clamp_fit <- function(t, tl, th, obs, off) {
    f <- .predict_age(p, t, knots) - off
    if (!is.null(tl)) {
      k <- which(!is.na(tl))
      if (length(k)) {
        lo <- .predict_age(p, tl[k], knots) - off[k]
        hi <- .predict_age(p, th[k], knots) - off[k]
        f[k] <- pmin(pmax(obs[k], lo), hi)
      }
    }
    f
  }
  out <- clamp_fit(cons$td, cons$tdl, cons$tdh, cons$A, rep(0, length(cons$td)))
  if (length(cons$tf)) {
    out <- c(out, .predict_age(p, cons$tt, knots) - .predict_age(p, cons$tf, knots))
  }
  if (length(cons$tg)) {
    out <- c(out, clamp_fit(cons$tg, cons$tgl, cons$tgh, cons$G, p[K + cons$gset]))
  }
  out
}

.residual_table <- function(dates, durations, ties, fit) {
  res <- data.frame(name = dates$name, kind = "date", x = dates$x, obs = dates$age,
      sd = dates$sd, stringsAsFactors = FALSE)
  if (!is.null(durations) && nrow(durations)) {
    res <- rbind(res, data.frame(name = durations$name, kind = "duration",
        x = (durations$x_from + durations$x_to) / 2, obs = durations$dur,
        sd = durations$sd, stringsAsFactors = FALSE))
  }
  if (!is.null(ties) && nrow(ties)) {
    res <- rbind(res, data.frame(name = paste(ties$set, ties$name, sep = ": "), kind = "tie",
        x = ties$x, obs = ties$t, sd = ties$sd_fit, stringsAsFactors = FALSE))
  }
  res$fit <- fit
  res$z <- (res$fit - res$obs) / res$sd
  res
}

## Floating astrochronology ties: defaults, ordering, weights for the central fit
.prep_ties <- function(g) {
  g <- as.data.frame(g, stringsAsFactors = FALSE)
  if (!is.null(g$use)) {
    g <- g[as.logical(g$use) %in% TRUE, , drop = FALSE]
  }
  need <- c("set", "t")
  if (!all(need %in% names(g))) {
    stop("ties need columns set and t (and x or x_min/x_max)")
  }
  if (is.null(g$name)) {
    g$name <- sprintf("tie%02d", seq_len(nrow(g)))
  }
  for (nm in c("x_min", "x_max")) {
    if (is.null(g[[nm]])) {
      g[[nm]] <- NA_real_
    }
  }
  if (is.null(g$x)) {
    g$x <- (g$x_min + g$x_max) / 2
  }
  miss <- is.na(g$x) & !is.na(g$x_min)
  g$x[miss] <- (g$x_min[miss] + g$x_max[miss]) / 2
  for (nm in c("sd_tie", "sd_inc", "scale_sd")) {
    if (is.null(g[[nm]])) {
      g[[nm]] <- 0
    }
    g[[nm]][is.na(g[[nm]])] <- 0
  }
  g <- g[order(g$set, g$t), ]
  g$set_id <- match(g$set, unique(g$set))
  ## weight of a tie in the central fit: its own error, the random-walk error
  ## accumulated from the middle of its set, and the stretch error
  g$sd_fit <- NA_real_
  for (s in unique(g$set_id)) {
    k <- which(g$set_id == s)
    if (length(k) < 2) {
      warning("floating set '", g$set[k[1]], "' has a single tie and carries no information")
    }
    tm <- stats::median(g$t[k])
    cv <- cumsum(c(0, g$sd_inc[k[-1]]^2))
    cmid <- stats::approx(g$t[k], cv, xout = tm, ties = "ordered")$y
    rw <- abs(cv - cmid)
    g$sd_fit[k] <- sqrt(g$sd_tie[k]^2 + rw + (g$scale_sd[k] * (g$t[k] - tm))^2 + 1e-6)
  }
  rownames(g) <- NULL
  g
}

.prep_constraints <- function(d, kind) {
  d <- as.data.frame(d, stringsAsFactors = FALSE)
  if (!is.null(d$use)) {
    d <- d[as.logical(d$use) %in% TRUE, , drop = FALSE]
  }
  if (is.null(d$name)) {
    d$name <- sprintf("%s%02d", kind, seq_len(nrow(d)))
  }
  if (is.null(d[["sd"]])) {
    if (is.null(d$sd2)) {
      stop("constraints need sd or sd2")
    }
    d$sd <- d$sd2 / 2
  }
  if (any(!is.finite(d$sd)) || any(d$sd <= 0)) {
    stop("All ", kind, " uncertainties must be positive: check ", paste(d$name[!(d$sd > 0)], collapse = ", "))
  }
  if (kind == "date") {
    for (nm in c("x_min", "x_max")) {
      if (is.null(d[[nm]])) {
        d[[nm]] <- NA_real_
      }
    }
    if (is.null(d$x)) {
      d$x <- (d$x_min + d$x_max) / 2
    }
    miss <- is.na(d$x) & !is.na(d$x_min)
    d$x[miss] <- (d$x_min[miss] + d$x_max[miss]) / 2
    if (any(is.na(d$x))) {
      stop("dates without position: ", paste(d$name[is.na(d$x)], collapse = ", "))
    }
  } else {
    for (nm in c("x_from_min", "x_from_max", "x_to_min", "x_to_max")) {
      if (is.null(d[[nm]])) {
        d[[nm]] <- NA_real_
      }
    }
    if (any(is.na(d$x_from) | is.na(d$x_to))) {
      stop("durations without positions: ", paste(d$name[is.na(d$x_from) | is.na(d$x_to)], collapse = ", "))
    }
  }
  rownames(d) <- NULL
  d
}

## row-wise quantiles
## random monotone warp of the t axis that keeps both ends fixed
.random_warp <- function(knots, spacing_sd) {
  K <- length(knots)
  h <- diff(knots)
  ref <- (knots[K] - knots[1]) / 10
  g <- c(0, cumsum(stats::rnorm(K - 1, 0, spacing_sd * sqrt(h / ref))))
  g <- g - mean(g)
  seg <- h * exp((g[-1] + g[-K]) / 2)
  W <- knots[1] + c(0, cumsum(seg)) * (knots[K] - knots[1]) / sum(seg)
  function(t) {
    if (!length(t)) {
      return(t)
    }
    stats::approx(knots, W, xout = t, rule = 2)$y
  }
}

.rowquant <- function(M, probs) {
  out <- matrix(NA_real_, nrow(M), length(probs))
  for (i in seq_len(nrow(M))) {
    out[i, ] <- stats::quantile(M[i, ], probs, na.rm = TRUE, names = FALSE)
  }
  out
}

## PSOCK-or-serial runner (identical code path on all platforms)
.par_run <- function(X, FUN, cores, ...) {
  cores <- min(as.integer(cores), length(X), parallel::detectCores(logical = FALSE), na.rm = TRUE)
  if (is.na(cores) || cores < 2) {
    out <- vector("list", length(X))
    for (k in seq_along(X)) {
      out[k] <- list(FUN(X[[k]], ...))
    }
    return(out)
  }
  cl <- parallel::makePSOCKcluster(cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterEvalQ(cl, suppressPackageStartupMessages(library(conopR)))
  # engine and solver of the master; a compiled engine is loaded from the cache directory of the master
  parallel::clusterCall(cl, function(engine, solver, cache) {
    conopR::conop_engine(engine, solver = solver, cache_dir = cache)
  }, .conop_engine(), .conop_solver(), getOption("conopR.cpp_cache", tools::R_user_dir("conopR", "cache")))
  parallel::parLapply(cl, X, FUN, ...)
}

#' Choose the smoothing weight by leave-one-out cross validation
#'
#' Each constraint (date, duration or floating tie) is left out in turn; the model fitted to
#' the others predicts it, and the mean squared standardised prediction error is
#' computed for a grid of lambda values.
#'
#' @inheritParams calibrate_composite
#' @param lambdas grid of candidate values.
#' @return list with \code{table} (lambda, mean squared standardised error
#'   \code{score} and its standard error \code{se}), \code{best} (the smoothest
#'   lambda whose score is within one standard error of the minimum, the
#'   "one-standard-error rule"; with few constraints the score curve is often
#'   flat and its minimum is noise), \code{best_min} (the minimum itself) and
#'   \code{range} (range of lambdas within one standard error of the minimum).
#' @export
calibrate_cv <- function(dates, durations = NULL, direction = c("older_up", "younger_up"),
                         n_knots = 80, range = NULL, lambdas = 10^seq(-3, 6, by = 0.5),
                         ties = NULL) {
  direction <- match.arg(direction)
  dates <- .prep_constraints(dates, "date")
  if (!is.null(durations)) {
    durations <- .prep_constraints(durations, "duration")
    if (!nrow(durations)) {
      durations <- NULL
    }
  }
  if (!is.null(ties) && is.null(ties$sd_fit)) {
    ties <- .prep_ties(ties)
  }
  sgn <- if (direction == "older_up") { 1 } else { -1 }
  allx <- c(dates$x)
  if (!is.null(durations)) {
    allx <- c(allx, durations$x_from, durations$x_to)
  }
  if (!is.null(ties)) {
    allx <- c(allx, ties$x)
  }
  if (is.null(range)) {
    pad <- 0.02 * diff(base::range(allx))
    range <- base::range(allx) + c(-pad, pad)
  }
  trange <- sort(sgn * range)
  knots <- seq(trange[1], trange[2], length.out = n_knots)
  nd <- nrow(dates)
  nu <- if (is.null(durations)) { 0 } else { nrow(durations) }
  cons0 <- .make_cons(dates, durations, ties, sgn, draw = FALSE)
  ng <- if (is.null(ties)) { 0 } else { nrow(ties) }
  score <- numeric(length(lambdas))
  se <- numeric(length(lambdas))
  for (j in seq_along(lambdas)) {
    err <- numeric(nd + nu + ng)
    for (i in seq_len(nd + nu + ng)) {
      if (i > nd + nu) {
        ## leave one floating tie out; its set keeps a free offset fitted to the others
        k <- i - nd - nu
        if (sum(ties$set_id == ties$set_id[k]) < 3) {
          err[i] <- NA
          next
        }
        cons <- cons0
        keep <- setdiff(seq_len(ng), k)
        cons$tg <- cons0$tg[keep]
        cons$G <- cons0$G[keep]
        cons$sG <- cons0$sG[keep]
        cons$gset <- cons0$gset[keep]
        p <- .fit_once(cons, knots, lambdas[j])
        K <- length(knots)
        pr <- .predict_age(p, cons0$tg[k], knots) - p[K + cons0$gset[k]]
        err[i] <- (pr - ties$t[k]) / ties$sd_fit[k]
        next
      }
      cons <- cons0
      if (i <= nd) {
        if (nd < 2) {
          err[i] <- NA
          next
        }
        keep <- setdiff(seq_len(nd), i)
        cons$td <- cons0$td[keep]
        cons$A <- cons0$A[keep]
        cons$sA <- cons0$sA[keep]
        p <- .fit_once(cons, knots, lambdas[j])
        err[i] <- (.predict_age(p, cons0$td[i], knots) - dates$age[i]) / dates$sd[i]
      } else {
        k <- i - nd
        keep <- setdiff(seq_len(nu), k)
        cons$tf <- cons0$tf[keep]
        cons$tt <- cons0$tt[keep]
        cons$D <- cons0$D[keep]
        cons$sD <- cons0$sD[keep]
        p <- .fit_once(cons, knots, lambdas[j])
        pr <- .predict_age(p, cons0$tt[k], knots) - .predict_age(p, cons0$tf[k], knots)
        err[i] <- (pr - durations$dur[k]) / durations$sd[k]
      }
    }
    score[j] <- mean(err^2, na.rm = TRUE)
    se[j] <- stats::sd(err^2, na.rm = TRUE) / sqrt(sum(!is.na(err)))
  }
  tab <- data.frame(lambda = lambdas, score = score, se = se)
  jmin <- which.min(score)
  ok <- which(score <= score[jmin] + se[jmin])
  list(table = tab, best = lambdas[max(ok)], best_min = lambdas[jmin],
      range = base::range(lambdas[ok]))
}

#' Predict ages at new positions from a calibration
#' @param object \code{conop_calibration}.
#' @param x positions.
#' @param ... unused.
#' @return data.frame with x, age (central fit) and, if Monte Carlo was run,
#'   only the central fit (use \code{x_out} in \code{calibrate_composite} for
#'   uncertainties).
#' @export
predict.conop_calibration <- function(object, x, ...) {
  data.frame(x = x, age = .predict_age(object$par, object$sign * x, object$knots))
}

#' @export
print.conop_calibration <- function(x, ...) {
  cat("Composite calibration:", nrow(x$dates), "dates,",
      if (is.null(x$durations)) { 0 } else { nrow(x$durations) }, "durations,",
      if (is.null(x$ties)) { 0 } else { nrow(x$ties) }, "floating-astrochronology ties in",
      if (is.null(x$ties)) { 0 } else { length(unique(x$ties$set)) }, "sets\n")
  cat(sprintf("  lambda = %.3g (Monte Carlo range %.3g - %.3g); chi2 = %.1f for %d constraints\n",
      x$lambda, x$lambda_range[1], x$lambda_range[2], x$chi2, x$n_constraints))
  bad <- x$residuals[abs(x$residuals$z) > 2, ]
  if (nrow(bad)) {
    cat("  constraints misfit by > 2 sigma:\n")
    print(bad[, c("name", "kind", "obs", "fit", "z")], row.names = FALSE, digits = 4)
  }
  invisible(x)
}

#' Plot a calibration: age model, constraints and 95 percent band
#' @param x \code{conop_calibration}.
#' @param xlab,ylab axis labels.
#' @param labels logical, label the output positions.
#' @param ... passed to \code{plot}.
#' @export
plot.conop_calibration <- function(x, xlab = "Composite position", ylab = "Age (Ma)",
                                   labels = FALSE, ...) {
  oldpar <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(oldpar))
  s <- x$summary
  xr <- base::range(c(s$x, x$dates$x))
  yr <- base::range(c(s$age, s$lo95, s$hi95, x$dates$age + 2 * x$dates$sd,
      x$dates$age - 2 * x$dates$sd), na.rm = TRUE)
  graphics::par(mar = c(4.5, 4.5, 1, 1))
  graphics::plot(NA, xlim = xr, ylim = rev(yr), xlab = xlab, ylab = ylab, ...)
  o <- order(s$x)
  if (!is.null(s$lo95)) {
    graphics::polygon(c(s$x[o], rev(s$x[o])), c(s$lo95[o], rev(s$hi95[o])),
        col = grDevices::adjustcolor("steelblue", 0.25), border = NA)
  }
  yline <- if (is.null(s$median)) { s$age } else { s$median }
  graphics::lines(s$x[o], yline[o], lwd = 2, col = "steelblue4")
  d <- x$dates
  xl <- ifelse(is.na(d$x_min), d$x, d$x_min)
  xh <- ifelse(is.na(d$x_max), d$x, d$x_max)
  graphics::segments(xl, d$age, xh, d$age, col = "firebrick")
  graphics::segments(d$x, d$age - 2 * d$sd, d$x, d$age + 2 * d$sd, col = "firebrick")
  graphics::points(d$x, d$age, pch = 21, bg = "firebrick", cex = 0.9)
  if (labels) {
    graphics::text(s$x, s$age, s$name, cex = 0.5, pos = 4, srt = 0)
  }
  invisible(NULL)
}

#' Estimate the composite-spacing uncertainty from the constraints themselves
#'
#' Leave-one-out test: each date (and duration) is predicted from all other
#' constraints with Monte Carlo uncertainty for a range of \code{spacing_sd}
#' values. A well-calibrated model has standardised prediction errors with mean
#' square close to 1; the smallest \code{spacing_sd} that reaches this is
#' returned.
#'
#' @inheritParams calibrate_composite
#' @param candidates spacing_sd values to test.
#' @param n_mc Monte Carlo draws per leave-one-out fit.
#' @param target largest acceptable mean squared standardised error.
#' @return list with \code{table} (spacing_sd, mean squared z, share of |z| < 2)
#'   and \code{best}.
#' @export
calibrate_spacing <- function(dates, durations = NULL, direction = c("older_up", "younger_up"),
                              candidates = c(0, 0.1, 0.2, 0.3, 0.5), lambda = NULL,
                              n_mc = 100, n_knots = 60, target = 1.05, seed = NULL, cores = 1,
                              ties = NULL) {
  direction <- match.arg(direction)
  if (!is.null(seed)) {
    set.seed(seed)
  }
  dates <- .prep_constraints(dates, "date")
  if (!is.null(durations)) {
    durations <- .prep_constraints(durations, "duration")
  }
  if (is.null(lambda)) {
    lambda <- calibrate_discrepancy(dates, durations, direction = direction, n_knots = n_knots,
        ties = ties)$best
  }
  nd <- nrow(dates)
  allx <- c(dates$x, dates$x_min, dates$x_max)
  if (!is.null(durations)) {
    allx <- c(allx, durations$x_from, durations$x_to)
  }
  if (!is.null(ties)) {
    allx <- c(allx, ties$x, ties$x_min, ties$x_max)
  }
  allx <- allx[is.finite(allx)]
  pad <- 0.02 * diff(base::range(allx))
  rng <- base::range(allx) + c(-pad, pad)
  tab <- data.frame(spacing_sd = candidates, msz = NA_real_, within2 = NA_real_)
  for (j in seq_along(candidates)) {
    z <- rep(NA_real_, nd)
    for (i in seq_len(nd)) {
      xo <- data.frame(name = dates$name[i], x = dates$x[i])
      cal <- calibrate_composite(dates[-i, ], durations, x_out = xo, direction = direction,
          n_knots = n_knots, lambda = lambda, n_mc = n_mc, spacing_sd = candidates[j],
          range = rng, cores = cores, ties = ties)
      pred_sd <- stats::sd(cal$mc[1, ])
      ## position uncertainty of the left-out date itself
      if (!is.na(dates$x_min[i])) {
        xr <- c(dates$x_min[i], dates$x_max[i])
        a <- predict(cal, xr)$age
        pred_sd <- sqrt(pred_sd^2 + (diff(a) / sqrt(12))^2)
      }
      z[i] <- (cal$summary$median[1] - dates$age[i]) / sqrt(pred_sd^2 + dates$sd[i]^2)
    }
    tab$msz[j] <- mean(z^2)
    tab$within2[j] <- mean(abs(z) < 2)
  }
  ok <- which(tab$msz <= target)
  best <- if (length(ok)) { candidates[min(ok)] } else { candidates[which.min(abs(tab$msz - 1))] }
  list(table = tab, best = best, lambda = lambda)
}

#' Choose the smoothing weight by the discrepancy principle
#'
#' Fits the model for a grid of lambda values and returns the smoothest lambda
#' (largest) for which the chi-square misfit of all constraints (dates,
#' durations and floating ties) does not exceed the number of constraints and
#' no single constraint is misfitted by more than \code{z_max} standard deviations.
#' The Monte Carlo then samples lambda between this value and 1/100 of it.
#'
#' @inheritParams calibrate_composite
#' @param lambdas grid of candidate values.
#' @param z_max largest accepted misfit of a single constraint (standard deviations); default 2,
#'   or \code{options(conopR.z_max = )}.
#' @return list with \code{table} (lambda, chi2, max_abs_z), \code{best}, \code{range}.
#' @export
calibrate_discrepancy <- function(dates, durations = NULL, direction = c("older_up", "younger_up"),
                                  n_knots = 80, range = NULL, lambdas = 10^seq(-3, 6, by = 0.5),
                                  ties = NULL, z_max = getOption("conopR.z_max", 2)) {
  direction <- match.arg(direction)
  dates <- .prep_constraints(dates, "date")
  if (!is.null(durations)) {
    durations <- .prep_constraints(durations, "duration")
    if (!nrow(durations)) {
      durations <- NULL
    }
  }
  if (!is.null(ties) && is.null(ties$sd_fit)) {
    ties <- .prep_ties(ties)
  }
  sgn <- if (direction == "older_up") { 1 } else { -1 }
  allx <- c(dates$x, dates$x_min, dates$x_max)
  if (!is.null(durations)) {
    allx <- c(allx, durations$x_from, durations$x_to)
  }
  if (!is.null(ties)) {
    allx <- c(allx, ties$x, ties$x_min, ties$x_max)
  }
  allx <- allx[is.finite(allx)]
  if (is.null(range)) {
    pad <- 0.02 * diff(base::range(allx))
    range <- base::range(allx) + c(-pad, pad)
  }
  trange <- sort(sgn * range)
  knots <- seq(trange[1], trange[2], length.out = n_knots)
  cons0 <- .make_cons(dates, durations, ties, sgn, draw = FALSE)
  obs <- c(cons0$A, cons0$D, cons0$G)
  sds <- c(cons0$sA, cons0$sD, cons0$sG)
  n <- length(obs)
  chi2 <- numeric(length(lambdas))
  zmax <- numeric(length(lambdas))
  for (j in seq_along(lambdas)) {
    p <- .fit_once(cons0, knots, lambdas[j])
    fit <- .constraint_fit(p, cons0, knots)
    z <- (fit - obs) / sds
    chi2[j] <- sum(z^2)
    zmax[j] <- max(abs(z))
  }
  # the smoothest lambda that fits the constraints within their errors as a whole (chi2 <= n) and each
  # constraint within z_max standard deviations (so a local misfit cannot hide in the total chi2)
  ok <- which(chi2 <= n & zmax <= z_max)
  if (length(ok)) {
    best <- lambdas[max(ok)]
  } else {
    ok <- which(chi2 <= n)
    if (length(ok)) {
      best <- lambdas[ok[which.min(zmax[ok])]]
    } else {
      best <- lambdas[which.min(chi2)]
    }
    warning("no smoothing weight fits every constraint within ", z_max, " sigma; the smallest maximum |z| is ",
        round(min(zmax), 2), call. = FALSE)
  }
  list(table = data.frame(lambda = lambdas, chi2 = chi2, max_abs_z = zmax, n = n), best = best,
      range = c(best / 100, best))
}
