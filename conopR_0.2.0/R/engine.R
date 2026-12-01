## Fit engines and solvers of .fit_once.
## engine "R": dense matrices in R (default; no compiler needed). engine "cpp": the same solvers in C++
## (inst/cpp/conop_fast.cpp, compiled on first use with Rcpp::sourceCpp; needs Rcpp and a compiler, Rtools on
## Windows or the Xcode command line tools on macOS). The package itself has no compiled code.
## solver "lbfgsb": stats::optim L-BFGS-B, as in conopR 0.1.0 (the C++ engine calls lbfgsb() of the R API, the
## routine behind optim, with the same settings, on an objective that uses the ramp structure of the rows).
## solver "exact": active-set method, the exact minimum of the same objective (R/exact.R).

.conop_env <- new.env(parent = emptyenv())

#' Choose the fit engine of conopR
#'
#' @param engine "R" (default; no compiler needed) or "cpp" (the same solvers in C++; compiled once per R
#'   session and loaded by every PSOCK worker when \code{cores > 1}).
#' @param solver "lbfgsb" (default; stats::optim L-BFGS-B with factr = 1e5, as in conopR 0.1.0) or "exact"
#'   (active-set method, the exact minimum of the same convex objective; see Details).
#' @param cache_dir directory where Rcpp keeps the compiled engine between sessions and where the PSOCK
#'   workers load it from (default: the user cache directory of conopR, \code{tools::R_user_dir("conopR", "cache")}).
#' @return engine and solver in use, invisibly.
#' @details Engine and solver are session options (\code{options(conopR.engine = , conopR.solver = )}).
#'   The objective is convex and piecewise quadratic (penalised least squares with non-negative increments
#'   and one-sided hinge terms for position ranges). L-BFGS-B with the tolerance of conopR 0.1.0 often stops
#'   before the minimum on this ill-conditioned problem (260 knots): in the Silurian recalibration single
#'   knot ages were up to about 0.5 Myr from the minimum, mostly where few constraints fix the model.
#'   The "exact" solver is the active-set method of Lawson and Hanson (1974) for this quadratic program, with
#'   the hinge terms written as least-squares rows with non-negative slacks; it ends at the minimum (to about
#'   1e-5 Myr) and is 4-6 (R) or about 10 (C++) times faster than "lbfgsb" in R. With "exact" the two engines
#'   agree to about 1e-5 Myr; with "lbfgsb" only to the point where the optimiser stops, which differs between
#'   the engines because sums are taken in a different order.
#' @export
conop_engine <- function(engine = c("R", "cpp"), solver = c("lbfgsb", "exact"),
                         cache_dir = getOption("conopR.cpp_cache", tools::R_user_dir("conopR", "cache"))) {
  engine <- match.arg(engine)
  solver <- match.arg(solver)
  if (engine == "cpp") {
    .conop_load_cpp(cache_dir)
  }
  options(conopR.engine = engine, conopR.solver = solver, conopR.cpp_cache = cache_dir)
  invisible(c(engine = engine, solver = solver))
}

.conop_engine <- function() {
  e <- getOption("conopR.engine", "R")
  if (!e %in% c("R", "cpp")) {
    stop("option conopR.engine must be 'R' or 'cpp'")
  }
  e
}

.conop_solver <- function() {
  s <- getOption("conopR.solver", "lbfgsb")
  if (!s %in% c("lbfgsb", "exact")) {
    stop("option conopR.solver must be 'lbfgsb' or 'exact'")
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
  src <- system.file("cpp", "conop_fast.cpp", package = "conopR")
  if (!nzchar(src)) {
    stop("conop_fast.cpp not found in the conopR installation")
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
  .conop_load_cpp(getOption("conopR.cpp_cache", NULL))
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
