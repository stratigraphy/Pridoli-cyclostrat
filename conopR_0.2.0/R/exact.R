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
## L-BFGS-B with the tolerance of conopR 0.1.0 often stops before the minimum on this ill-conditioned problem.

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
  .conop_load_cpp(getOption("conopR.cpp_cache", NULL))
  P <- .qp_dense(cons, knots, lambda)
  p0 <- if (is.null(start) || length(start) != P$np) { .start_dense(cons, knots, lambda) } else { start }
  .qp_solve(P, p0, engine = "cpp")$par
}
