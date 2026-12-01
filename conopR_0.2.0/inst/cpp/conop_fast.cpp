// conop_fast.cpp: C++ engine for the penalised piecewise-linear age-model fit of conopR (.fit_once).
//
// The model rows of conopR are "ramp" rows: the basis of position t on the knots is 1 for every knot
// interval below t, the fraction (t - knot_j) / h_j in the interval j that holds t and 0 above it.
// A row times the parameter vector is therefore a cumulative sum plus one fraction, and the transpose
// product is a reverse cumulative sum: O(rows + knots) instead of O(rows x knots) for the dense
// matrices of the R engine. The minimisation uses lbfgsb() of the R API, the routine behind
// stats::optim(method = "L-BFGS-B"), with the settings of the R engine (m = 5, factr = 1e5,
// pgtol = 0, maxit = 5000), so both engines run the same algorithm on the same objective.
//
// Second solver (solver = "exact"): conop_qp_cpp(), the active-set method of R/exact.R for the same fit written
// as a bound-constrained least-squares problem, with Cholesky updates instead of refactorisations (see below).
//
// Parameter vector (0-based): p[0] = intercept a0, p[1..K-1] = non-negative increments u_1..u_{K-1},
// p[K..K+nF-1] = free offsets of the floating sets.
//
// Row description (one entry per row, all vectors of equal length):
//   c0  coefficient of a0 (0 or 1)
//   j1, f1, c1   first ramp term: knot interval (1-based), fraction, coefficient (+1 or 0)
//   j2, f2, c2   second ramp term (durations: -1 x ramp of the lower position), coefficient 0 if unused
//   g, cg        floating set (1-based, 0 = none) and its coefficient (-1)
//   w, y         weight (1 / sd) and observation
// Hinge rows (constraints with a position range) come as two row sets (lower and upper end of the
// range) with common y and w; only an observation outside the two modelled ages is penalised.

#include <Rcpp.h>
#include <R_ext/Applic.h>
#include <vector>
#include <cmath>

using namespace Rcpp;

struct RowSet {
  int n = 0;
  std::vector<double> c0, f1, c1, f2, c2, cg, w, y;
  std::vector<int> j1, j2, g;
};

struct FitData {
  int K = 0;
  int nF = 0;
  int np = 0;
  double lambda = 0.0;
  double sD = 1.0;               // scale of the smoothness rows: mean(h) / rate0
  std::vector<double> h;         // knot spacing, K - 1
  RowSet R;                      // ordinary rows
  RowSet HL, HH;                 // hinge rows (lower and upper end of the position range)
  // work arrays
  std::vector<double> cs, full, gu;
};

static RowSet read_rows(List L) {
  RowSet r;
  if (L.size() == 0) {
    return r;
  }
  NumericVector c0 = L["c0"], f1 = L["f1"], c1 = L["c1"], f2 = L["f2"], c2 = L["c2"], cg = L["cg"], w = L["w"], y = L["y"];
  IntegerVector j1 = L["j1"], j2 = L["j2"], g = L["g"];
  r.n = c0.size();
  r.c0.assign(c0.begin(), c0.end());
  r.f1.assign(f1.begin(), f1.end());
  r.c1.assign(c1.begin(), c1.end());
  r.f2.assign(f2.begin(), f2.end());
  r.c2.assign(c2.begin(), c2.end());
  r.cg.assign(cg.begin(), cg.end());
  r.w.assign(w.begin(), w.end());
  r.y.assign(y.begin(), y.end());
  r.j1.assign(j1.begin(), j1.end());
  r.j2.assign(j2.begin(), j2.end());
  r.g.assign(g.begin(), g.end());
  return r;
}

// cumulative sums of the increments: cs[j] = u_1 + ... + u_{j-1} (cs[1] = 0), j = 1..K-1
static inline void cumsum_u(const double *p, FitData &d) {
  d.cs[1] = 0.0;
  for (int j = 2; j <= d.K - 1; j++) {
    d.cs[j] = d.cs[j - 1] + p[j - 1];
  }
}

// unweighted model value of row i (before the weight)
static inline double row_value(const RowSet &r, int i, const double *p, const FitData &d) {
  double v = r.c0[i] * p[0];
  if (r.c1[i] != 0.0) {
    int j = r.j1[i];
    v += r.c1[i] * (d.cs[j] + r.f1[i] * p[j]);
  }
  if (r.c2[i] != 0.0) {
    int j = r.j2[i];
    v += r.c2[i] * (d.cs[j] + r.f2[i] * p[j]);
  }
  if (r.g[i] > 0) {
    v += r.cg[i] * p[d.K - 1 + r.g[i]];
  }
  return v;
}

// add coefficient a times row i to the gradient (ramp parts collected in full[] and resolved later)
static inline void row_grad(const RowSet &r, int i, double a, double *g, FitData &d) {
  g[0] += a * r.c0[i];
  if (r.c1[i] != 0.0) {
    int j = r.j1[i];
    d.full[j] += a * r.c1[i];             // u_k, k < j, gets a * c1
    g[j] += a * r.c1[i] * r.f1[i];        // u_j gets a * c1 * f1
  }
  if (r.c2[i] != 0.0) {
    int j = r.j2[i];
    d.full[j] += a * r.c2[i];
    g[j] += a * r.c2[i] * r.f2[i];
  }
  if (r.g[i] > 0) {
    g[d.K - 1 + r.g[i]] += a * r.cg[i];
  }
}

static double objective(int n, double *p, void *ex, double *grad) {
  FitData &d = *static_cast<FitData *>(ex);
  const int K = d.K;
  cumsum_u(p, d);
  bool want_g = grad != nullptr;
  if (want_g) {
    for (int k = 0; k < n; k++) {
      grad[k] = 0.0;
    }
    for (int k = 0; k < K; k++) {
      d.full[k] = 0.0;
    }
  }
  double f = 0.0;
  // ordinary rows: sum((w * (row . p - y))^2)
  for (int i = 0; i < d.R.n; i++) {
    double r = d.R.w[i] * (row_value(d.R, i, p, d) - d.R.y[i]);
    f += r * r;
    if (want_g) {
      row_grad(d.R, i, 2.0 * r * d.R.w[i], grad, d);
    }
  }
  // hinge rows: penalise only an observation below the lower or above the upper modelled age
  for (int i = 0; i < d.HL.n; i++) {
    double rl = d.HL.w[i] * (row_value(d.HL, i, p, d) - d.HL.y[i]);
    if (rl > 0.0) {
      f += rl * rl;
      if (want_g) {
        row_grad(d.HL, i, 2.0 * rl * d.HL.w[i], grad, d);
      }
    }
    double rh = d.HH.w[i] * (row_value(d.HH, i, p, d) - d.HH.y[i]);
    if (rh < 0.0) {
      f += rh * rh;
      if (want_g) {
        row_grad(d.HH, i, 2.0 * rh * d.HH.w[i], grad, d);
      }
    }
  }
  // smoothness: lambda * sum(dk^2), dk = sD * (u_{k+1} / h_{k+1} - u_k / h_k), k = 1..K-2
  for (int k = 1; k <= K - 2; k++) {
    double dk = d.sD * (p[k + 1] / d.h[k] - p[k] / d.h[k - 1]);
    f += d.lambda * dk * dk;
    if (want_g) {
      double a = 2.0 * d.lambda * dk * d.sD;
      grad[k + 1] += a / d.h[k];
      grad[k] -= a / d.h[k - 1];
    }
  }
  if (want_g) {
    // resolve the ramp parts: u_k gets the sum of full[j] over all j > k
    double acc = 0.0;
    for (int k = K - 1; k >= 1; k--) {
      grad[k] += acc;
      acc += d.full[k];
    }
  }
  return f;
}

static double fn_c(int n, double *p, void *ex) {
  return objective(n, p, ex, nullptr);
}

static void gr_c(int n, double *p, double *g, void *ex) {
  objective(n, p, ex, g);
}

static FitData make_data(int K, int nF, NumericVector h, double sD, double lambda, List rows, List hl, List hh) {
  FitData d;
  d.K = K;
  d.nF = nF;
  d.np = K + nF;
  d.lambda = lambda;
  d.sD = sD;
  d.h.assign(h.begin(), h.end());
  d.R = read_rows(rows);
  d.HL = read_rows(hl);
  d.HH = read_rows(hh);
  d.cs.assign(K, 0.0);
  d.full.assign(K, 0.0);
  return d;
}

// [[Rcpp::export]]
List conop_fit_cpp(int K, int nF, NumericVector h, double sD, double lambda, List rows, List hl, List hh,
                   NumericVector p0, NumericVector lower, double factr = 1e5, int maxit = 5000, int lmm = 5) {
  FitData d = make_data(K, nF, h, sD, lambda, rows, hl, hh);
  int n = d.np;
  if (p0.size() != n || lower.size() != n) {
    stop("p0 and lower must have K + nF elements");
  }
  std::vector<double> x(p0.begin(), p0.end()), l(lower.begin(), lower.end()), u(n, 0.0);
  std::vector<int> nbd(n);
  for (int k = 0; k < n; k++) {
    nbd[k] = R_FINITE(l[k]) ? 1 : 0;                          // as stats::optim: lower bound only
  }
  double fmin = 0.0;
  int fail = 0, fncount = 0, grcount = 0;
  char msg[60];
  lbfgsb(n, lmm, x.data(), l.data(), u.data(), nbd.data(), &fmin, fn_c, gr_c, &fail, &d, factr, 0.0,
         &fncount, &grcount, maxit, msg, 0, 10);
  return List::create(_["par"] = NumericVector(x.begin(), x.end()), _["value"] = fmin, _["convergence"] = fail,
                      _["counts"] = IntegerVector::create(fncount, grcount), _["message"] = std::string(msg));
}

// objective and gradient at p (for the comparison with the R engine)
// [[Rcpp::export]]
List conop_objective_cpp(int K, int nF, NumericVector h, double sD, double lambda, List rows, List hl, List hh,
                         NumericVector p) {
  FitData d = make_data(K, nF, h, sD, lambda, rows, hl, hh);
  std::vector<double> x(p.begin(), p.end()), g(d.np, 0.0);
  double f = objective(d.np, x.data(), &d, g.data());
  return List::create(_["f"] = f, _["g"] = NumericVector(g.begin(), g.end()));
}

// Active-set solver of the bound-constrained quadratic program min x'Hx - 2 b'x, x[bounded] >= 0
// (translation of .qp_active_set() in R/exact.R: same steps, tolerances and choices). The R version
// refactorises the passive block at every step; here the Cholesky factor R'R = H[P, P] of the passive set
// P is updated when one parameter enters (one triangular solve) or leaves (Givens rotations), so a step
// costs O(m^2) instead of O(m^3).

struct CholSet {
  int n = 0;                       // size of the full problem
  std::vector<int> idx;            // passive parameters, in factor order
  std::vector<double> R;           // upper triangular factor, column-major, leading dimension n
  double ridge = 0.0;
  const double *H = nullptr;
  inline double &r(int i, int j) {
    return R[i + (size_t)j * n];
  }
  inline double h(int i, int j) const {
    return H[i + (size_t)j * n];
  }
  // append parameter k
  void add(int k) {
    int m = idx.size();
    std::vector<double> v(m);
    for (int i = 0; i < m; i++) {
      v[i] = h(idx[i], k);
    }
    // forward substitution R' v = H[P, k]
    for (int i = 0; i < m; i++) {
      double s = v[i];
      for (int l = 0; l < i; l++) {
        s -= r(l, i) * v[l];
      }
      v[i] = s / r(i, i);
    }
    double d = h(k, k);
    for (int i = 0; i < m; i++) {
      d -= v[i] * v[i];
    }
    if (d <= 1e-15 * std::fabs(h(k, k))) {
      d = std::max(d, 0.0) + ridge;   // numerically dependent column: small ridge, as the R version when chol() fails
    }
    for (int i = 0; i < m; i++) {
      r(i, m) = v[i];
    }
    r(m, m) = std::sqrt(d);
    idx.push_back(k);
  }
  // remove the parameter at factor position q
  void remove(int q) {
    int m = idx.size();
    // drop column q, shift the later columns left
    for (int j = q; j < m - 1; j++) {
      for (int i = 0; i <= j + 1; i++) {
        r(i, j) = r(i, j + 1);
      }
    }
    // restore triangular form with Givens rotations on rows j, j+1
    for (int j = q; j < m - 1; j++) {
      double a = r(j, j), b = r(j + 1, j);
      double rad = std::hypot(a, b);
      if (rad == 0.0) {
        continue;
      }
      double c = a / rad, s = b / rad;
      for (int l = j; l < m - 1; l++) {
        double x1 = r(j, l), x2 = r(j + 1, l);
        r(j, l) = c * x1 + s * x2;
        r(j + 1, l) = -s * x1 + c * x2;
      }
    }
    for (int j = 0; j < m; j++) {
      r(m - 1, j) = 0.0;
    }
    idx.erase(idx.begin() + q);
    // keep a positive diagonal
    for (int j = 0; j < (int)idx.size(); j++) {
      if (r(j, j) < 0.0) {
        for (int l = j; l < (int)idx.size(); l++) {
          r(j, l) = -r(j, l);
        }
      }
    }
  }
  // z[P] = H[P, P]^{-1} b[P], z elsewhere 0
  void solve(const std::vector<double> &b, std::vector<double> &z) const {
    int m = idx.size();
    std::vector<double> y(m);
    for (int i = 0; i < m; i++) {
      double s = b[idx[i]];
      for (int l = 0; l < i; l++) {
        s -= R[l + (size_t)i * n] * y[l];
      }
      y[i] = s / R[i + (size_t)i * n];
    }
    for (int i = m - 1; i >= 0; i--) {
      double s = y[i];
      for (int l = i + 1; l < m; l++) {
        s -= R[i + (size_t)l * n] * y[l];
      }
      y[i] = s / R[i + (size_t)i * n];
    }
    std::fill(z.begin(), z.end(), 0.0);
    for (int i = 0; i < m; i++) {
      z[idx[i]] = y[i];
    }
  }
};

// solve over the passive set with the factor of H[P, P] and one refinement step from the residual y - M z
// (corrected semi-normal equations)
static void refined_solve(const CholSet &C, const std::vector<double> &b, const NumericMatrix &M, const NumericVector &y,
                          std::vector<double> &z) {
  C.solve(b, z);
  int nr = M.nrow(), n = C.n;
  std::vector<double> res(nr), g(n, 0.0), dz(n, 0.0);
  for (int i = 0; i < nr; i++) {
    res[i] = y[i];
  }
  for (int k : C.idx) {
    double zk = z[k];
    if (zk != 0.0) {
      for (int i = 0; i < nr; i++) {
        res[i] -= M(i, k) * zk;
      }
    }
  }
  for (int k : C.idx) {
    double s = 0.0;
    for (int i = 0; i < nr; i++) {
      s += M(i, k) * res[i];
    }
    g[k] = s;
  }
  C.solve(g, dz);
  for (int k : C.idx) {
    z[k] += dz[k];
  }
}

// [[Rcpp::export]]
List conop_qp_cpp(NumericMatrix Hm, NumericVector bv, LogicalVector bounded_v, NumericVector x0, NumericMatrix Mm,
                  NumericVector yv, int maxit = -1) {
  int n = bv.size();
  if (maxit < 0) {
    maxit = 10 * n;
  }
  std::vector<double> b(bv.begin(), bv.end()), x(x0.begin(), x0.end()), z(n, 0.0), w(n, 0.0);
  std::vector<char> bnd(n), passive(n), excl(n, 0);
  int nupd = 0;
  double scale = 1.0;
  for (int i = 0; i < n; i++) {
    bnd[i] = bounded_v[i];
    if (bnd[i] && x[i] < 0.0) {
      x[i] = 0.0;
    }
    passive[i] = !bnd[i] || x[i] > 0.0;
    scale = std::max(scale, std::fabs(Hm(i, i)));
  }
  std::vector<double> cn(n, 0.0);              // column norms of M
  for (int j = 0; j < n; j++) {
    double s = 0.0;
    for (int i = 0; i < Mm.nrow(); i++) {
      s += Mm(i, j) * Mm(i, j);
    }
    cn[j] = std::sqrt(s);
  }
  CholSet C;
  C.n = n;
  C.H = &Hm[0];
  C.R.assign((size_t)n * n, 0.0);
  C.ridge = 1e-12 * scale;
  for (int i = 0; i < n; i++) {
    if (passive[i]) {
      C.add(i);
    }
  }
  int it = 0;
  bool conv = false;
  while (true) {
    while (true) {
      it++;
      refined_solve(C, b, Mm, yv, z);
      double amin = R_PosInf;
      int kb = -1;
      bool any_bad = false;
      for (int k = 0; k < n; k++) {
        if (passive[k] && bnd[k] && z[k] <= 0.0) {
          any_bad = true;
          double rr = x[k] / (x[k] - z[k]);
          if (rr < amin) {
            amin = rr;
            kb = k;
          }
        }
      }
      if (!any_bad || it > maxit) {
        x = z;
        break;
      }
      std::vector<double> xn(n);
      double xmax = 0.0;
      for (int k = 0; k < n; k++) {
        xn[k] = x[k] + amin * (z[k] - x[k]);
      }
      xn[kb] = 0.0;
      for (int k = 0; k < n; k++) {
        xmax = std::max(xmax, std::fabs(xn[k]));
      }
      for (int k = 0; k < n; k++) {
        if (passive[k] && bnd[k] && z[k] <= 0.0 && xn[k] <= 1e-14 * std::max(1.0, xmax)) {
          xn[k] = 0.0;
        }
      }
      x = xn;
      // leave the passive set: every bounded passive parameter at or below zero
      for (int q = (int)C.idx.size() - 1; q >= 0; q--) {
        int k = C.idx[q];
        if (bnd[k] && x[k] <= 0.0) {
          passive[k] = 0;
          C.remove(q);
        }
      }
    }
    double xmax = 0.0;
    for (int k = 0; k < n; k++) {
      if (bnd[k] && x[k] < 0.0) {
        x[k] = 0.0;
      }
      xmax = std::max(xmax, std::fabs(x[k]));
    }
    // w = M'(y - M x) (minus half the gradient), from the residual
    {
      int nr = Mm.nrow();
      std::vector<double> res(nr);
      for (int i = 0; i < nr; i++) {
        res[i] = yv[i];
      }
      for (int j = 0; j < n; j++) {
        double xj = x[j];
        if (xj != 0.0) {
          for (int i = 0; i < nr; i++) {
            res[i] -= Mm(i, j) * xj;
          }
        }
      }
      for (int j = 0; j < n; j++) {
        double s = 0.0;
        for (int i = 0; i < nr; i++) {
          s += Mm(i, j) * res[i];
        }
        w[j] = s;
      }
    }
    double rn = 0.0;
    for (int i = 0; i < Mm.nrow(); i++) {
      double ri = yv[i];
      for (int j = 0; j < n; j++) {
        ri -= Mm(i, j) * x[j];
      }
      rn += ri * ri;
    }
    rn = std::max(std::sqrt(rn), 1e-300);
    int best = -1;
    double wbest = 0.0;
    for (int k = 0; k < n; k++) {
      if (!passive[k] && bnd[k] && !excl[k] && w[k] > 1e-12 * cn[k] * rn && w[k] > wbest) {
        wbest = w[k];
        best = k;
      }
    }
    if (best < 0 || it > maxit) {
      conv = best < 0;
      break;
    }
    passive[best] = 1;
    C.add(best);
    // anti-cycling (Lawson and Hanson 1974), as in the R version
    refined_solve(C, b, Mm, yv, z);
    if (z[best] <= 0.0) {
      passive[best] = 0;
      C.remove(C.idx.size() - 1);
      excl[best] = 1;
      continue;
    }
    std::fill(excl.begin(), excl.end(), 0);
    // rebuild the factor from time to time so that rounding does not accumulate in the updates
    if (++nupd % 50 == 0) {
      std::vector<int> keep = C.idx;
      C.idx.clear();
      std::fill(C.R.begin(), C.R.end(), 0.0);
      for (int k : keep) {
        C.add(k);
      }
    }
  }
  return List::create(_["x"] = NumericVector(x.begin(), x.end()), _["iterations"] = it, _["converged"] = conv);
}
