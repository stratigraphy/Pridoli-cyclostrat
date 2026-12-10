# Standalone R functions for monotone piecewise-linear composite recalibration
# (exact active-set quadratic solver + Monte Carlo propagation of U-Pb dates,
# floating astrochronologies with free offsets, and composite spacing uncertainty).
# Sourced directly by Pridoli_analysis.R — requires only base R (stats, utils, parallel).


## ---- exact.R ----
## Exact solver for the age-model fit (solver "exact"): active-set method for the convex, piecewise-quadratic
## objective of .fit_once with lower bounds (non-negative increments).
##
## f(p) = |Aw p - bw|^2 + lambda |Dm p|^2 + sum(max(HL p - hyw, 0)^2) + sum(min(HH p - hyw, 0)^2)
##
## The fit is the quadratic program min p'Hp - 2 b'p with p_k >= 0 for the bounded
## parameters, solved with the active-set method of Lawson and Hanson (1974, NNLS) generalised to a quadratic
## objective with unbounded parameters: the unconstrained minimum over the passive set is computed with a
## Cholesky factorisation; a step that would leave the feasible region stops at the first bound, and a bound
## is released when its gradient is negative. The method ends after a finite number of steps at the exact
## minimum (Karush-Kuhn-Tucker conditions to the precision of the linear algebra).
## Hinge rows of position ranges: max(r, 0)^2 = min_{s >= 0} (r + s)^2 and min(r, 0)^2 = min_{s >= 0} (r - s)^2, so every hinge row becomes an
## ordinary least-squares row with one non-negative slack parameter, and the whole fit is one bound-constrained
## quadratic program, solved exactly by the same active-set method.
## L-BFGS-B with the tolerance of the earlier L-BFGS-B solver often stops before the minimum on this ill-conditioned problem.

.qp_dense <- function(cons, knots, lambda) {
  K <- length(knots)
  h <- diff(knots)
  sp <- .fit_spec(cons, knots)
  nF <- sp$nF
  np <- K + nF
  dense <- function(r) {
    if (!length(r)) {
      return(matrix(0, 0, np))
    }
    B <- matrix(0, length(r$y), np)
    B[, 1] <- r$c0
    B[, 2:K] <- .basis_rows_from(r$j1, r$f1, K) * r$c1 + .basis_rows_from(r$j2, r$f2, K) * r$c2
    if (nF) {
      for (i in which(r$g > 0)) {
        B[i, K + r$g[i]] <- r$cg[i]
      }
    }
    B
  }
  Aw <- dense(sp$rows) * if (length(sp$rows)) { sp$rows$w } else { 1 }
  bw <- if (length(sp$rows)) { sp$rows$y * sp$rows$w } else { numeric(0) }
  Dm <- matrix(0, max(K - 2, 0), np)
  for (k in seq_len(K - 2)) {
    Dm[k, k + 1] <- -1 / h[k]
    Dm[k, k + 2] <- 1 / h[k + 1]
  }
  Dm <- Dm * mean(h) / sp$rate0
  HL <- if (length(sp$hl)) { dense(sp$hl) * sp$hl$w } else { NULL }
  HH <- if (length(sp$hh)) { dense(sp$hh) * sp$hh$w } else { NULL }
  hyw <- if (length(sp$hl)) { sp$hl$y * sp$hl$w } else { numeric(0) }
  list(Q = crossprod(Aw) + lambda * crossprod(Dm), c = as.numeric(crossprod(Aw, bw)), bb = sum(bw^2),
      HL = HL, HH = HH, hyw = hyw, bounded = is.finite(sp$lower), np = np,
      M = rbind(Aw, sqrt(lambda) * Dm), y = c(bw, rep(0, nrow(Dm))))
}

## objective and the hinge rows violated at p
.qp_eval <- function(p, P) {
  f <- sum(p * as.numeric(P$Q %*% p)) - 2 * sum(P$c * p) + P$bb
  al <- logical(0)
  ah <- logical(0)
  if (!is.null(P$HL)) {
    rl <- as.numeric(P$HL %*% p) - P$hyw
    rh <- as.numeric(P$HH %*% p) - P$hyw
    al <- rl > 0
    ah <- rh < 0
    f <- f + sum(rl[al]^2) + sum(rh[ah]^2)
  }
  list(f = f, al = al, ah = ah)
}

## min p'Hp - 2 b'p, p[bounded] >= 0, from the start x (Lawson-Hanson active set). H = M'M and b = M'y: every
## solve over the passive set uses the Cholesky factor of H[P, P] and one refinement step from the residual
## y - M x (corrected semi-normal equations, as accurate as a QR solve of M for cond(M) < 1e8; the normal
## equations alone square the condition number, about 1e7 here at small lambda). The gradient used to release
## a bound is computed from the residual as well.
.qp_active_set <- function(H, b, bounded, x, M, y, maxit = 10 * length(b)) {
  n <- length(b)
  x[bounded] <- pmax(x[bounded], 0)
  passive <- !bounded | x > 0
  excl <- logical(n)
  scale <- max(1, max(abs(diag(H))))
  cn <- sqrt(colSums(M^2))
  solve_passive <- function(ps) {
    z <- numeric(n)
    idx <- which(ps)
    if (length(idx)) {
      Hp <- H[idx, idx, drop = FALSE]
      R <- tryCatch(chol(Hp), error = function(e) {
        chol(Hp + diag(1e-12 * scale, length(idx)))
      })
      Mp <- M[, idx, drop = FALSE]
      zi <- backsolve(R, forwardsolve(t(R), b[idx]))
      r <- y - as.numeric(Mp %*% zi)
      zi <- zi + backsolve(R, forwardsolve(t(R), as.numeric(crossprod(Mp, r))))
      z[idx] <- zi
    }
    z
  }
  it <- 0
  conv <- FALSE
  repeat {
    # inner loop: minimum over the passive set, moving back to the bounds where it is infeasible
    repeat {
      it <- it + 1
      z <- solve_passive(passive)
      bad <- passive & bounded & z <= 0
      if (!any(bad) || it > maxit) {
        x <- z
        break
      }
      k <- which(bad)
      r <- x[k] / (x[k] - z[k])
      a <- min(r)
      kb <- k[which.min(r)]                                   # the blocking bound
      x <- x + a * (z - x)
      x[kb] <- 0
      x[k[x[k] <= 1e-14 * max(1, max(abs(x)))]] <- 0
      passive <- passive & !(bounded & x <= 0)
    }
    x[bounded] <- pmax(x[bounded], 0)
    res <- y - as.numeric(M %*% x)
    w <- as.numeric(crossprod(M, res))                       # minus half the gradient
    tol <- 1e-12 * cn * max(sqrt(sum(res^2)), 1e-300)        # scale-free: column norm x residual norm
    cand <- which(!passive & bounded & w > tol & !excl)
    if (!length(cand) || it > maxit) {
      conv <- !length(cand)
      break
    }
    j <- cand[which.max(w[cand])]
    passive[j] <- TRUE
    # anti-cycling (Lawson and Hanson 1974): a parameter that is not positive right after it enters goes back
    # and is excluded until another parameter has entered
    if (solve_passive(passive)[j] <= 0) {
      passive[j] <- FALSE
      excl[j] <- TRUE
      next
    }
    excl[] <- FALSE
  }
  list(x = x, iterations = it, converged = conv)
}

.qp_solve <- function(P, p, engine = "R") {
  np <- P$np
  nh <- length(P$hyw)
  H <- P$Q
  b <- P$c
  bnd <- P$bounded
  z <- p
  M <- P$M
  y <- P$y
  if (nh) {
    # parameters (p, sl, sh): rows HL p + sl - hyw and HH p - sh - hyw, sl, sh >= 0
    HL <- P$HL
    HH <- P$HH
    H <- rbind(cbind(P$Q + crossprod(HL) + crossprod(HH), t(HL), -t(HH)),
        cbind(HL, diag(nh), matrix(0, nh, nh)),
        cbind(-HH, matrix(0, nh, nh), diag(nh)))
    b <- c(P$c + as.numeric(crossprod(HL, P$hyw)) + as.numeric(crossprod(HH, P$hyw)), P$hyw, -P$hyw)
    bnd <- c(bnd, rep(TRUE, 2 * nh))
    M <- rbind(cbind(M, matrix(0, nrow(M), 2 * nh)),
        cbind(HL, diag(nh), matrix(0, nh, nh)),
        cbind(HH, matrix(0, nh, nh), -diag(nh)))
    y <- c(y, P$hyw, P$hyw)
    p[P$bounded] <- pmax(p[P$bounded], 0)
    z <- c(p, pmax(P$hyw - as.numeric(HL %*% p), 0), pmax(as.numeric(HH %*% p) - P$hyw, 0))   # optimal slacks at p
  }
  qp <- if (engine == "cpp") { .conop_env$qp(H, b, bnd, z, M, y) } else { .qp_active_set(H, b, bnd, z, M, y) }
  par <- qp$x[seq_len(np)]
  list(par = par, value = .qp_eval(par, P)$f, iterations = qp$iterations, converged = qp$converged)
}

.fit_once_exact_R <- function(cons, knots, lambda, start = NULL) {
  P <- .qp_dense(cons, knots, lambda)
  p0 <- if (is.null(start) || length(start) != P$np) { .start_dense(cons, knots, lambda) } else { start }
  .qp_solve(P, p0)$par
}

.fit_once_exact_cpp <- function(cons, knots, lambda, start = NULL) {
  .conop_load_cpp(getOption("recal.cpp_cache", NULL))
  P <- .qp_dense(cons, knots, lambda)
  p0 <- if (is.null(start) || length(start) != P$np) { .start_dense(cons, knots, lambda) } else { start }
  .qp_solve(P, p0, engine = "cpp")$par
}


## ---- engine.R ----
## Fit engines and solvers of .fit_once.
## engine "R": dense matrices in R (default; no compiler needed). engine "cpp": the same solvers in C++
## (inst/cpp/conop_fast.cpp, compiled on first use with Rcpp::sourceCpp; needs Rcpp and a compiler, Rtools on
## Windows or the Xcode command line tools on macOS). The package itself has no compiled code.
## solver "lbfgsb": stats::optim L-BFGS-B, as in the earlier L-BFGS-B solver (the C++ engine calls lbfgsb() of the R API, the
## routine behind optim, with the same settings, on an objective that uses the ramp structure of the rows).
## solver "exact": active-set method, the exact minimum of the same objective (R/exact.R).

.conop_env <- new.env(parent = emptyenv())

#' Choose the fit engine of the recalibration script
#'
#' @param engine "R" (default; no compiler needed) or "cpp" (the same solvers in C++; compiled once per R
#'   session and loaded by every PSOCK worker when \code{cores > 1}).
#' @param solver "lbfgsb" (default; stats::optim L-BFGS-B with factr = 1e5, as in the earlier L-BFGS-B solver) or "exact"
#'   (active-set method, the exact minimum of the same convex objective; see Details).
#' @param cache_dir directory where Rcpp keeps the compiled engine between sessions and where the PSOCK
#'   workers load it from (default: the user cache directory of the recalibration script, \code{tools::R_user_dir("the recalibration script", "cache")}).
#' @return engine and solver in use, invisibly.
#' @details Engine and solver are session options (\code{options(recal.engine = , recal.solver = )}).
#'   The objective is convex and piecewise quadratic (penalised least squares with non-negative increments
#'   and one-sided hinge terms for position ranges). L-BFGS-B with the tolerance of the earlier L-BFGS-B solver often stops
#'   before the minimum on this ill-conditioned problem (260 knots): in the Silurian recalibration single
#'   knot ages were up to about 0.5 Myr from the minimum, mostly where few constraints fix the model.
#'   The "exact" solver is the active-set method of Lawson and Hanson (1974) for this quadratic program, with
#'   the hinge terms written as least-squares rows with non-negative slacks; it ends at the minimum (to about
#'   1e-5 Myr) and is 4-6 (R) or about 10 (C++) times faster than "lbfgsb" in R. With "exact" the two engines
#'   agree to about 1e-5 Myr; with "lbfgsb" only to the point where the optimiser stops, which differs between
#'   the engines because sums are taken in a different order.
#' @export
conop_engine <- function(engine = c("R", "cpp"), solver = c("lbfgsb", "exact"),
                         cache_dir = getOption("recal.cpp_cache", tools::R_user_dir("the recalibration script", "cache"))) {
  engine <- match.arg(engine)
  solver <- match.arg(solver)
  if (engine == "cpp") {
    .conop_load_cpp(cache_dir)
  }
  options(recal.engine = engine, recal.solver = solver, recal.cpp_cache = cache_dir)
  invisible(c(engine = engine, solver = solver))
}

.conop_engine <- function() {
  e <- getOption("recal.engine", "R")
  if (!e %in% c("R", "cpp")) {
    stop("option recal.engine must be 'R' or 'cpp'")
  }
  e
}

.conop_solver <- function() {
  s <- getOption("recal.solver", "lbfgsb")
  if (!s %in% c("lbfgsb", "exact")) {
    stop("option recal.solver must be 'lbfgsb' or 'exact'")
  }
  s
}

.conop_load_cpp <- function(cache_dir = NULL) {
  if (!is.null(.conop_env$fit)) {
    return(invisible(TRUE))
  }
  if (!requireNamespace("Rcpp", quietly = TRUE)) {
    stop("engine 'cpp' needs the Rcpp package (install.packages('Rcpp')) and a C++ compiler; use conop_engine('R')")
  }
  src <- system.file("cpp", "conop_fast.cpp", package = "base")
  if (!nzchar(src)) {
    stop("conop_fast.cpp not found in the the recalibration script installation")
  }
  e <- new.env()
  args <- list(file = src, env = e)
  if (!is.null(cache_dir)) {
    dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
    args$cacheDir <- cache_dir
  }
  ok <- tryCatch({
    do.call(Rcpp::sourceCpp, args)
    TRUE
  }, error = function(err) {
    stop("could not compile the C++ engine (", conditionMessage(err), "). On Windows install Rtools; ",
        "or use conop_engine('R').", call. = FALSE)
  })
  .conop_env$fit <- e$conop_fit_cpp
  .conop_env$objective <- e$conop_objective_cpp
  .conop_env$qp <- e$conop_qp_cpp
  invisible(ok)
}

## ramp description of positions t on the knots: interval j (1..K-1) and fraction f in [0, 1]
.ramp <- function(t, knots) {
  h <- diff(knots)
  j <- findInterval(t, knots, all.inside = TRUE)
  f <- pmin(pmax((t - knots[j]) / h[j], 0), 1)
  list(j = as.integer(j), f = f)
}

.rows <- function(c0, t1, c1, t2, c2, g, cg, w, y, knots) {
  n <- length(y)
  if (!n) {
    return(list())
  }
  r1 <- .ramp(t1, knots)
  r2 <- if (length(t2)) { .ramp(t2, knots) } else { list(j = rep(1L, n), f = rep(0, n)) }
  list(c0 = rep_len(as.numeric(c0), n), j1 = r1$j, f1 = r1$f, c1 = rep_len(as.numeric(c1), n),
      j2 = r2$j, f2 = r2$f, c2 = rep_len(as.numeric(c2), n), g = as.integer(rep_len(g, n)),
      cg = rep_len(as.numeric(cg), n), w = as.numeric(w), y = as.numeric(y))
}

.rbind_rows <- function(a, b) {
  if (!length(a)) {
    return(b)
  }
  if (!length(b)) {
    return(a)
  }
  out <- a
  for (nm in names(a)) {
    out[[nm]] <- c(a[[nm]], b[[nm]])
  }
  out
}

## Row sets, smoothness scale and bounds of one fit, in the order of .fit_once_R
.fit_spec <- function(cons, knots) {
  K <- length(knots)
  h <- diff(knots)
  nF <- if (length(cons$gset)) { max(cons$gset) } else { 0L }
  rows <- list()
  hl <- list()
  hh <- list()
  iv_d <- if (is.null(cons$tdl)) { rep(FALSE, length(cons$td)) } else { !is.na(cons$tdl) }
  if (any(!iv_d)) {
    k <- which(!iv_d)
    rows <- .rbind_rows(rows, .rows(1, cons$td[k], 1, numeric(0), 0, 0L, 0, 1 / cons$sA[k], cons$A[k], knots))
  }
  if (any(iv_d)) {
    k <- which(iv_d)
    hl <- .rbind_rows(hl, .rows(1, cons$tdl[k], 1, numeric(0), 0, 0L, 0, 1 / cons$sA[k], cons$A[k], knots))
    hh <- .rbind_rows(hh, .rows(1, cons$tdh[k], 1, numeric(0), 0, 0L, 0, 1 / cons$sA[k], cons$A[k], knots))
  }
  if (length(cons$tf)) {
    rows <- .rbind_rows(rows, .rows(0, cons$tt, 1, cons$tf, -1, 0L, 0, 1 / cons$sD, cons$D, knots))
  }
  if (length(cons$tg)) {
    iv_g <- if (is.null(cons$tgl)) { rep(FALSE, length(cons$tg)) } else { !is.na(cons$tgl) }
    if (any(!iv_g)) {
      k <- which(!iv_g)
      rows <- .rbind_rows(rows, .rows(1, cons$tg[k], 1, numeric(0), 0, cons$gset[k], -1, 1 / cons$sG[k], cons$G[k], knots))
    }
    if (any(iv_g)) {
      k <- which(iv_g)
      hl <- .rbind_rows(hl, .rows(1, cons$tgl[k], 1, numeric(0), 0, cons$gset[k], -1, 1 / cons$sG[k], cons$G[k], knots))
      hh <- .rbind_rows(hh, .rows(1, cons$tgh[k], 1, numeric(0), 0, cons$gset[k], -1, 1 / cons$sG[k], cons$G[k], knots))
    }
  }
  rate0 <- 1
  if (length(cons$td) >= 2 && diff(range(cons$td)) > 0) {
    rate0 <- abs(diff(range(cons$A)) / diff(range(cons$td)))
  } else if (length(cons$tf)) {
    rate0 <- sum(cons$D) / sum(abs(cons$tt - cons$tf))
  }
  if (!is.finite(rate0) || rate0 <= 0) {
    rate0 <- 1
  }
  list(K = K, nF = as.integer(nF), h = h, sD = mean(h) / rate0, rate0 = rate0, rows = rows, hl = hl, hh = hh,
      lower = c(-Inf, rep(0, K - 1), rep(-Inf, nF)))
}

## Starting values when no start is given: the unconstrained penalised least-squares solution, as in
## .fit_once_R (needs the dense normal equations once per fit; Monte Carlo draws start from the central fit)
.start_dense <- function(cons, knots, lambda) {
  K <- length(knots)
  h <- diff(knots)
  nF <- if (length(cons$gset)) { max(cons$gset) } else { 0L }
  np <- K + nF
  sp <- .fit_spec(cons, knots)
  dense <- function(r) {
    if (!length(r)) {
      return(matrix(0, 0, np))
    }
    B <- matrix(0, length(r$y), np)
    B[, 1] <- r$c0
    W1 <- .basis_rows_from(r$j1, r$f1, K) * r$c1
    W2 <- .basis_rows_from(r$j2, r$f2, K) * r$c2
    B[, 2:K] <- W1 + W2
    if (nF) {
      for (i in which(r$g > 0)) {
        B[i, K + r$g[i]] <- r$cg[i]
      }
    }
    B
  }
  Aw <- dense(sp$rows) * if (length(sp$rows)) { sp$rows$w } else { 1 }
  bw <- if (length(sp$rows)) { sp$rows$y * sp$rows$w } else { numeric(0) }
  Dm <- matrix(0, max(K - 2, 0), np)
  for (k in seq_len(K - 2)) {
    Dm[k, k + 1] <- -1 / h[k]
    Dm[k, k + 2] <- 1 / h[k + 1]
  }
  Dm <- Dm * mean(h) / sp$rate0
  H0 <- crossprod(Aw) + lambda * crossprod(Dm)
  b0 <- crossprod(Aw, bw)
  if (length(sp$hl)) {
    M <- (dense(sp$hl) * sp$hl$w + dense(sp$hh) * sp$hh$w) / 2
    H0 <- H0 + crossprod(M)
    b0 <- b0 + crossprod(M, sp$hl$y * sp$hl$w)
  }
  p0 <- tryCatch(as.numeric(solve(H0 + diag(1e-9, np), b0)), error = function(e) {
    NULL
  })
  if (is.null(p0)) {
    p0 <- c(mean(cons$A), rep(0.01, K - 1), rep(0, nF))
  }
  p0[2:K] <- pmax(p0[2:K], 1e-6)
  p0
}

.basis_rows_from <- function(j, f, K) {
  W <- matrix(0, length(j), K - 1)
  for (i in seq_along(j)) {
    if (j[i] > 1) {
      W[i, seq_len(j[i] - 1)] <- 1
    }
    W[i, j[i]] <- f[i]
  }
  W
}

.fit_once_cpp <- function(cons, knots, lambda, start = NULL) {
  if (.conop_solver() == "exact") {
    return(.fit_once_exact_cpp(cons, knots, lambda, start = start))
  }
  .conop_load_cpp(getOption("recal.cpp_cache", NULL))
  sp <- .fit_spec(cons, knots)
  np <- sp$K + sp$nF
  p0 <- if (is.null(start) || length(start) != np) { .start_dense(cons, knots, lambda) } else { start }
  fit <- .conop_env$fit(sp$K, sp$nF, sp$h, sp$sD, lambda, sp$rows, sp$hl, sp$hh, p0, sp$lower)
  if (fit$convergence == 52) {
    warning("L-BFGS-B (C++ engine): ", fit$message, call. = FALSE)
  }
  fit$par
}

## The fit of one set of constraints, by the engine chosen with conop_engine()
.fit_once <- function(cons, knots, lambda, start = NULL) {
  if (.conop_engine() == "cpp") {
    .fit_once_cpp(cons, knots, lambda, start = start)
  } else {
    if (.conop_solver() == "exact") {
      .fit_once_exact_R(cons, knots, lambda, start = start)
    } else {
      .fit_once_R(cons, knots, lambda, start = start)
    }
  }
}


## ---- calibrate.R ----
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
## Set with options(recal.position_ranges = "uniform").
.range_mode <- function() {
  m <- getOption("recal.position_ranges", "interval")
  if (!m %in% c("interval", "uniform")) {
    stop("option recal.position_ranges must be 'interval' or 'uniform'")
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
        if (isTRUE(getOption("recal.ordered_ties", TRUE))) {
          xg <- .draw_pos_ordered(ties, xg, sgn)
        }
      }
      cons$tg <- sgn * xg
      G <- ties$t
      shared_sets <- getOption("recal.shared_stretch_sets", character(0))
      orb_sd <- getOption("recal.shared_orbital_sd", 0)
      z_shared <- stats::rnorm(1)
      z_orb <- if (is.numeric(orb_sd) && length(orb_sd) == 1 && is.finite(orb_sd) && orb_sd > 0) {
        stats::rnorm(1, 0, orb_sd)
      } else {
        0
      }
      for (s in unique(ties$set_id)) {
        k <- which(ties$set_id == s)
        if (length(k) > 1) {
          set_nm <- ties$set[k[1]]
          z_s <- if (set_nm %in% shared_sets) { z_shared } else { stats::rnorm(1) }
          stretch <- 1 + ties$scale_sd[k[1]] * z_s + z_orb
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
  helper_path <- getOption("recal.helper_script", NULL)
  if (is.null(helper_path) || !file.exists(helper_path)) {
    cands <- c(
      if (exists("ROOT", inherits = TRUE)) file.path(get("ROOT", inherits = TRUE), "R", "composite_recalibration.R") else "",
      file.path("R", "composite_recalibration.R"),
      file.path("..", "R", "composite_recalibration.R")
    )
    cands <- cands[nzchar(cands) & file.exists(cands)]
    helper_path <- if (length(cands)) normalizePath(cands[1]) else stop("R/composite_recalibration.R not found for PSOCK worker")
  }
  parallel::clusterCall(cl, function(hp, eng, slv, pr, zm, ot) {
    source(hp, encoding = "UTF-8", local = FALSE)
    options(recal.helper_script = hp, recal.engine = eng, recal.solver = slv,
            recal.position_ranges = pr, recal.z_max = zm, recal.ordered_ties = ot)
  }, helper_path, .conop_engine(), .conop_solver(),
     getOption("recal.position_ranges", "interval"),
     getOption("recal.z_max", 2),
     getOption("recal.ordered_ties", TRUE))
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
#'   or \code{options(recal.z_max = )}.
#' @return list with \code{table} (lambda, chi2, max_abs_z), \code{best}, \code{range}.
#' @export
calibrate_discrepancy <- function(dates, durations = NULL, direction = c("older_up", "younger_up"),
                                  n_knots = 80, range = NULL, lambdas = 10^seq(-3, 6, by = 0.5),
                                  ties = NULL, z_max = getOption("recal.z_max", 2)) {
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


## ---- silurian.R ----
## Silurian data: GTS2020 graptolite composite boundaries, dates, durations,
## and a wrapper that recalibrates the GTS2020 composite.

.extdata <- function(file) {
  cands <- c(
    if (exists("DATA", inherits = TRUE)) file.path(get("DATA", inherits = TRUE), file) else "",
    if (exists("ROOT", inherits = TRUE)) file.path(get("ROOT", inherits = TRUE), "data", file) else "",
    file.path("data", file),
    file.path("..", "data", file)
  )
  cands <- cands[nzchar(cands) & file.exists(cands)]
  if (!length(cands)) stop("data file not found in data/: ", file)
  cands[1]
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
