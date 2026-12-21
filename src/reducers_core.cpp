// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp14)]]
// [[Rcpp::plugins(openmp)]]

#include <RcppArmadillo.h>
#include "perm_moments.h"
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>
#ifdef _OPENMP
  #include <omp.h>
#endif

using namespace Rcpp;
using arma::mat;
using arma::vec;
using arma::uword;

inline bool finite_(double x) { return std::isfinite(x); }

// Package-local OpenMP thread count: never mutates the process-wide OpenMP
// default via omp_set_num_threads(), so other packages in the session are
// unaffected and runtime changes to options(fmrigds.threads) take effect via
// per-pragma num_threads(...).
static int g_fmrigds_omp_threads = 2;

int fmrigds_omp_threads() {
#ifdef _OPENMP
  return g_fmrigds_omp_threads > 0 ? g_fmrigds_omp_threads : 1;
#else
  return 1;
#endif
}

// Runtime control of OpenMP threads.
//
// This is called from .onLoad, where the Rcpp namespace may not be loaded yet.
// It therefore must not touch any Rcpp runtime callable (RNGScope, or the
// `dataptr` callable used by Rcpp::as<int>): a failed callable lookup inside a
// function-local static initializer leaves its guard locked and makes every
// later Rcpp call in the session hang. Hence rng = false and a raw SEXP
// argument converted with the R API.
// [[Rcpp::export(rng = false)]]
void set_omp_threads(SEXP n) {
  const int nn = Rf_asInteger(n);
  if (nn != NA_INTEGER && nn > 0) {
    g_fmrigds_omp_threads = nn;
  }
}

// Pure-C++, exception-free diagonal-scaled pivoted Cholesky inverse for small
// symmetric positive-definite matrices. Runs safely inside OpenMP loops without
// calling LAPACK/BLAS SVD or throwing Armadillo exceptions.
inline bool inv_spd_pivoted(const arma::mat& G, arma::mat& A, double rel_tol = 1e-12) {
  const uword p = G.n_rows;
  if (p == 0 || G.n_cols != p) return false;

  std::vector<double> d(p);
  for (uword j = 0; j < p; ++j) {
    const double diag_j = G(j, j);
    if (!std::isfinite(diag_j) || !(diag_j > 0.0)) return false;
    d[j] = std::sqrt(diag_j);
  }

  std::vector<double> C(p * p, 0.0);
  for (uword i = 0; i < p; ++i) {
    C[i * p + i] = 1.0;
    for (uword j = i + 1; j < p; ++j) {
      const double gij = 0.5 * (G(i, j) + G(j, i));
      if (!std::isfinite(gij)) return false;
      const double cij = gij / (d[i] * d[j]);
      if (!std::isfinite(cij)) return false;
      C[i * p + j] = cij;
      C[j * p + i] = cij;
    }
  }

  std::vector<uword> piv(p);
  std::vector<double> diag_rem(p, 1.0);
  std::vector<double> L(p * p, 0.0);
  for (uword j = 0; j < p; ++j) piv[j] = j;

  for (uword r = 0; r < p; ++r) {
    uword q = r;
    double max_val = diag_rem[r];
    for (uword j = r + 1; j < p; ++j) {
      if (diag_rem[j] > max_val) {
        max_val = diag_rem[j];
        q = j;
      }
    }
    if (!std::isfinite(max_val) || max_val <= rel_tol) return false;

    if (q != r) {
      std::swap(piv[r], piv[q]);
      std::swap(diag_rem[r], diag_rem[q]);
      for (uword k = 0; k < r; ++k) {
        std::swap(L[r * p + k], L[q * p + k]);
      }
    }

    const double lrr = std::sqrt(diag_rem[r]);
    if (!std::isfinite(lrr) || !(lrr > 0.0)) return false;
    L[r * p + r] = lrr;

    for (uword i = r + 1; i < p; ++i) {
      double s = C[piv[i] * p + piv[r]];
      for (uword k = 0; k < r; ++k) {
        s -= L[i * p + k] * L[r * p + k];
      }
      const double lir = s / lrr;
      if (!std::isfinite(lir)) return false;
      L[i * p + r] = lir;
      diag_rem[i] -= lir * lir;
    }
  }

  // Forward substitution: L * Linv = I
  std::vector<double> Linv(p * p, 0.0);
  for (uword j = 0; j < p; ++j) {
    Linv[j * p + j] = 1.0 / L[j * p + j];
    for (uword i = j + 1; i < p; ++i) {
      double s = 0.0;
      for (uword k = j; k < i; ++k) {
        s += L[i * p + k] * Linv[k * p + j];
      }
      Linv[i * p + j] = -s / L[i * p + i];
    }
  }

  // Unpermute and unscale: A(piv[i], piv[j]) = (Linv^T * Linv)(i, j) / (d[piv[i]] * d[piv[j]])
  A.set_size(p, p);
  for (uword i = 0; i < p; ++i) {
    for (uword j = i; j < p; ++j) {
      double s = 0.0;
      for (uword k = j; k < p; ++k) {
        s += Linv[k * p + i] * Linv[k * p + j];
      }
      const uword pi = piv[i];
      const uword pj = piv[j];
      const double aij = s / (d[pi] * d[pj]);
      if (!std::isfinite(aij)) return false;
      A(pi, pj) = aij;
      A(pj, pi) = aij;
    }
  }
  return true;
}

// ----- Fixed-Effects meta (beta/var) -----

// tail: 0 = two.sided, 1 = less, 2 = greater
// [[Rcpp::export]]
Rcpp::List meta_fe_cpp(const arma::mat& beta, const arma::mat& var,
                       const int min_subj = 2,
                       const double eps = 1e-12,
                       const int tail = 0) {
  const uword S = beta.n_rows;
  const uword B = beta.n_cols;
  if (var.n_rows != S || var.n_cols != B) {
    stop("beta and var must have identical dimensions.");
  }
  if (!finite_(eps) || !(eps > 0.0)) {
    stop("eps must be positive and finite.");
  }
  NumericVector mu(B), var_mu(B), se_mu(B), z(B), p(B), Q(B), I2(B);
  #ifdef _OPENMP
  const int n_threads = fmrigds_omp_threads();
  #endif

  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(n_threads)
  #endif
  for (long b = 0; b < static_cast<long>(B); ++b) {
    double sw = 0.0, wy = 0.0;
    int k = 0;

    for (uword i = 0; i < S; ++i) {
      double y = beta(i, b);
      double v = var(i, b);
      if (finite_(y) && finite_(v) && v > 0.0) {
        double w = 1.0 / std::max(v, eps);
        sw += w; wy += w * y; ++k;
      }
    }
    if (k < min_subj || sw <= 0.0) {
      mu[b] = var_mu[b] = se_mu[b] = z[b] = p[b] = Q[b] = I2[b] = NA_REAL;
      continue;
    }

    double mu_b = wy / sw;
    double var_b = 1.0 / sw;
    double se_b  = std::sqrt(var_b);

    double Qb = 0.0;
    double I2b = 0.0;
    if (k > 1) {
      for (uword i = 0; i < S; ++i) {
        double y = beta(i, b);
        double v = var(i, b);
        if (finite_(y) && finite_(v) && v > 0.0) {
          double w = 1.0 / std::max(v, eps);
          double r = y - mu_b;
          Qb += w * r * r;
        }
      }
      I2b = (Qb > eps) ? std::max(0.0, (Qb - (k - 1.0)) / Qb) : 0.0;
    }
    double zb = (se_b > 0.0) ? (mu_b / se_b) : NA_REAL;
    double pb = NA_REAL;
    if (finite_(zb)) {
      if (tail == 0)      pb = std::erfc(std::fabs(zb) / std::sqrt(2.0));
      else if (tail == 1) pb = 0.5 * std::erfc(-zb / std::sqrt(2.0));
      else                pb = 0.5 * std::erfc(zb / std::sqrt(2.0));
    }

    mu[b]     = mu_b;
    var_mu[b] = var_b;
    se_mu[b]  = se_b;
    z[b]      = zb;
    p[b]      = pb;
    Q[b]      = Qb;
    I2[b]     = I2b;
  }

  return Rcpp::List::create(
    _["beta_g"] = mu,
    _["var_g"]  = var_mu,
    _["se_g"]   = se_mu,
    _["z_g"]    = z,
    _["p_g"]    = p,
    _["Q"]      = Q,
    _["I2"]     = I2
  );
}

// ----- Random-Effects meta (DL tau2) -----

// [[Rcpp::export]]
Rcpp::List meta_re_dl_cpp(const arma::mat& beta, const arma::mat& var,
                          const int min_subj = 2,
                          const double eps = 1e-12,
                          const int tail = 0) {
  const uword S = beta.n_rows;
  const uword B = beta.n_cols;
  if (var.n_rows != S || var.n_cols != B) {
    stop("beta and var must have identical dimensions.");
  }
  if (!finite_(eps) || !(eps > 0.0)) {
    stop("eps must be positive and finite.");
  }
  NumericVector mu(B), var_mu(B), se_mu(B), z(B), p(B), Q(B), I2(B), tau2(B);
  #ifdef _OPENMP
  const int n_threads = fmrigds_omp_threads();
  #endif

  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(n_threads)
  #endif
  for (long b = 0; b < static_cast<long>(B); ++b) {
    double sw = 0.0, wy = 0.0, sum_w2 = 0.0;
    int k = 0;

    for (uword i = 0; i < S; ++i) {
      double y = beta(i, b);
      double v = var(i, b);
      if (finite_(y) && finite_(v) && v > 0.0) {
        double w = 1.0 / std::max(v, eps);
        sw += w; wy += w * y; sum_w2 += w * w; ++k;
      }
    }
    if (k < min_subj || sw <= 0.0) {
      mu[b] = var_mu[b] = se_mu[b] = z[b] = p[b] = Q[b] = I2[b] = tau2[b] = NA_REAL;
      continue;
    }
    double mu_fe = wy / sw;

    double Qb = 0.0;
    double t2 = 0.0;
    double I2b = 0.0;
    if (k > 1) {
      for (uword i = 0; i < S; ++i) {
        double y = beta(i, b);
        double v = var(i, b);
        if (finite_(y) && finite_(v) && v > 0.0) {
          double w = 1.0 / std::max(v, eps);
          double r = y - mu_fe;
          Qb += w * r * r;
        }
      }
      double C = sw - (sum_w2 / sw);
      t2 = (C > eps) ? std::max(0.0, (Qb - (k - 1.0)) / C) : 0.0;
      I2b = (Qb > eps) ? std::max(0.0, (Qb - (k - 1.0)) / Qb) : 0.0;
    }

    double sws = 0.0, wys = 0.0;
    for (uword i = 0; i < S; ++i) {
      double y = beta(i, b);
      double v = var(i, b);
      if (finite_(y) && finite_(v) && v > 0.0) {
        double w = 1.0 / (std::max(v, eps) + t2);
        sws += w; wys += w * y;
      }
    }
    if (sws <= 0.0) {
      mu[b] = var_mu[b] = se_mu[b] = z[b] = p[b] = Q[b] = I2[b] = tau2[b] = NA_REAL;
      continue;
    }
    double mu_re = wys / sws;
    double var_re = 1.0 / sws;
    double se_re  = std::sqrt(var_re);

    double zb = (se_re > 0.0) ? (mu_re / se_re) : NA_REAL;
    double pb = NA_REAL;
    if (finite_(zb)) {
      if (tail == 0)      pb = std::erfc(std::fabs(zb) / std::sqrt(2.0));
      else if (tail == 1) pb = 0.5 * std::erfc(-zb / std::sqrt(2.0));
      else                pb = 0.5 * std::erfc(zb / std::sqrt(2.0));
    }

    mu[b]     = mu_re;
    var_mu[b] = var_re;
    se_mu[b]  = se_re;
    z[b]      = zb;
    p[b]      = pb;
    Q[b]      = Qb;
    I2[b]     = I2b;
    tau2[b]   = t2;
  }

  return Rcpp::List::create(
    _["beta_g"] = mu,
    _["var_g"]  = var_mu,
    _["se_g"]   = se_mu,
    _["z_g"]    = z,
    _["p_g"]    = p,
    _["tau2"]   = tau2,
    _["Q"]      = Q,
    _["I2"]     = I2
  );
}

// ----- Fixed-Effects meta-regression (WLS) -----

// [[Rcpp::export]]
Rcpp::List meta_fe_reg_cpp(const arma::mat& beta, const arma::mat& var,
                           const arma::mat& X,
                           const int min_subj = 2,
                           const double eps = 1e-12) {
  const uword S = beta.n_rows;
  const uword B = beta.n_cols;
  const uword p = X.n_cols;
  if (var.n_rows != S || var.n_cols != B) {
    stop("beta and var must have identical dimensions.");
  }
  if (X.n_rows != S || p == 0) {
    stop("X must have one row per subject and at least one column.");
  }
  if (!finite_(eps) || !(eps > 0.0)) {
    stop("eps must be positive and finite.");
  }

  arma::mat coef(p, B, arma::fill::value(NA_REAL));
  arma::mat se  (p, B, arma::fill::value(NA_REAL));
  NumericVector Q(B, NA_REAL), df_res(B, NA_REAL);
  const arma::mat Xt = X.t();
  std::vector<char> x_ok(S, 1);
  for (uword i = 0; i < S; ++i) {
    const double* xi = Xt.colptr(i);
    for (uword j = 0; j < p; ++j) {
      if (!finite_(xi[j])) { x_ok[i] = 0; break; }
    }
  }
  #ifdef _OPENMP
  const int n_threads = fmrigds_omp_threads();
  #endif
  bool omp_error = false;
  std::string omp_error_msg;

  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(n_threads)
  #endif
  for (long b = 0; b < static_cast<long>(B); ++b) {
    try {
      arma::mat G(p, p, arma::fill::zeros);
      arma::vec g(p, arma::fill::zeros);
      const double* bcol = beta.colptr(b);
      const double* vcol = var.colptr(b);
      int k = 0;

      for (uword i = 0; i < S; ++i) {
        if (!x_ok[i]) continue;
        const double y = bcol[i];
        const double v = vcol[i];
        if (finite_(y) && finite_(v) && v > 0.0) {
          const double w = 1.0 / std::max(v, eps);
          const double* xi = Xt.colptr(i);
          for (uword r = 0; r < p; ++r) {
            const double w_xr = w * xi[r];
            g(r) += w_xr * y;
            for (uword c = r; c < p; ++c) {
              G(r, c) += w_xr * xi[c];
            }
          }
          ++k;
        }
      }
      if (k < std::max<int>(min_subj, static_cast<int>(p) + 1)) { Q[b] = df_res[b] = NA_REAL; continue; }
      for (uword r = 0; r < p; ++r) {
        for (uword c = r + 1; c < p; ++c) G(c, r) = G(r, c);
      }
      arma::mat A;
      if (!inv_spd_pivoted(G, A)) { Q[b] = df_res[b] = NA_REAL; continue; }
      arma::vec bh = A * g;
      double Qb = 0.0;
      for (uword i = 0; i < S; ++i) {
        if (!x_ok[i]) continue;
        const double y = bcol[i];
        const double v = vcol[i];
        if (finite_(y) && finite_(v) && v > 0.0) {
          const double w = 1.0 / std::max(v, eps);
          const double* xi = Xt.colptr(i);
          double pred = 0.0;
          for (uword r = 0; r < p; ++r) pred += xi[r] * bh(r);
          const double r_val = y - pred;
          Qb += w * r_val * r_val;
        }
      }
      coef.col(b) = bh;
      for (uword j = 0; j < p; ++j) se(j, b) = std::sqrt(std::max(A(j, j), 0.0));
      Q[b] = Qb; df_res[b] = static_cast<double>(k - static_cast<int>(p));
    } catch (const std::exception& e) {
      #ifdef _OPENMP
      #pragma omp critical
      #endif
      {
        if (!omp_error) { omp_error = true; omp_error_msg = e.what(); }
      }
    } catch (...) {
      #ifdef _OPENMP
      #pragma omp critical
      #endif
      {
        if (!omp_error) { omp_error = true; omp_error_msg = "Unknown C++ exception in meta_fe_reg_cpp."; }
      }
    }
  }
  if (omp_error) stop(omp_error_msg);

  return Rcpp::List::create(
    _["coef"]   = coef,
    _["se_coef"] = se,
    _["Q"]      = Q,
    _["df_res"]  = df_res
  );
}

// ----- Random-Effects meta-regression (DL tau2) -----

// [[Rcpp::export]]
Rcpp::List meta_re_reg_dl_cpp(const arma::mat& beta, const arma::mat& var,
                              const arma::mat& X,
                              const int min_subj = 2,
                              const double eps = 1e-12) {
  const uword S = beta.n_rows;
  const uword B = beta.n_cols;
  const uword p = X.n_cols;
  if (var.n_rows != S || var.n_cols != B) {
    stop("beta and var must have identical dimensions.");
  }
  if (X.n_rows != S || p == 0) {
    stop("X must have one row per subject and at least one column.");
  }
  if (!finite_(eps) || !(eps > 0.0)) {
    stop("eps must be positive and finite.");
  }

  arma::mat coef(p, B, arma::fill::value(NA_REAL));
  arma::mat se  (p, B, arma::fill::value(NA_REAL));
  NumericVector tau2(B, NA_REAL), Q(B, NA_REAL), df_res(B, NA_REAL);
  const arma::mat Xt = X.t();
  std::vector<char> x_ok(S, 1);
  for (uword i = 0; i < S; ++i) {
    const double* xi = Xt.colptr(i);
    for (uword j = 0; j < p; ++j) {
      if (!finite_(xi[j])) { x_ok[i] = 0; break; }
    }
  }
  #ifdef _OPENMP
  const int n_threads = fmrigds_omp_threads();
  #endif
  bool omp_error = false;
  std::string omp_error_msg;

  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(n_threads)
  #endif
  for (long b = 0; b < static_cast<long>(B); ++b) {
    try {
      arma::mat G(p, p, arma::fill::zeros);
      arma::vec g(p, arma::fill::zeros);
      std::vector<double> w_save(S, 0.0);
      const double* bcol = beta.colptr(b);
      const double* vcol = var.colptr(b);
      int k = 0;

      for (uword i = 0; i < S; ++i) {
        if (!x_ok[i]) continue;
        const double y = bcol[i];
        const double v = vcol[i];
        if (finite_(y) && finite_(v) && v > 0.0) {
          const double w = 1.0 / std::max(v, eps);
          w_save[i] = w;
          const double* xi = Xt.colptr(i);
          for (uword r = 0; r < p; ++r) {
            const double w_xr = w * xi[r];
            g(r) += w_xr * y;
            for (uword c = r; c < p; ++c) {
              G(r, c) += w_xr * xi[c];
            }
          }
          ++k;
        }
      }
      if (k < std::max<int>(min_subj, static_cast<int>(p) + 1)) { tau2[b] = Q[b] = df_res[b] = NA_REAL; continue; }
      for (uword r = 0; r < p; ++r) {
        for (uword c = r + 1; c < p; ++c) G(c, r) = G(r, c);
      }
      arma::mat A;
      if (!inv_spd_pivoted(G, A)) { tau2[b] = Q[b] = df_res[b] = NA_REAL; continue; }
      arma::vec bh_fe = A * g;

      double Qb = 0.0, sw = 0.0, trace_correction = 0.0;
      for (uword i = 0; i < S; ++i) {
        const double w = w_save[i];
        if (w <= 0.0) continue;
        sw += w;
        const double* xi = Xt.colptr(i);
        double pred = 0.0;
        double xAx = 0.0;
        for (uword r = 0; r < p; ++r) {
          pred += xi[r] * bh_fe(r);
          double ax_r = 0.0;
          for (uword c = 0; c < p; ++c) ax_r += A(r, c) * xi[c];
          xAx += xi[r] * ax_r;
        }
        const double r_val = bcol[i] - pred;
        Qb += w * r_val * r_val;
        trace_correction += w * w * xAx;
      }
      // P = W - W X (X' W X)^-1 X' W, hence
      // tr(P) = sum(w_i) - sum(w_i^2 x_i' A x_i).
      double C = sw - trace_correction;
      double dfb = static_cast<double>(k - static_cast<int>(p));
      if (!finite_(C) || C <= 0.0) {
        tau2[b] = Q[b] = df_res[b] = NA_REAL;
        continue;
      }
      double t2 = std::max(0.0, (Qb - dfb) / C);

      arma::mat Gs(p, p, arma::fill::zeros);
      arma::vec gs(p, arma::fill::zeros);
      for (uword i = 0; i < S; ++i) {
        if (w_save[i] <= 0.0) continue;
        const double y = bcol[i];
        const double v = vcol[i];
        const double w = 1.0 / (std::max(v, eps) + t2);
        const double* xi = Xt.colptr(i);
        for (uword r = 0; r < p; ++r) {
          const double w_xr = w * xi[r];
          gs(r) += w_xr * y;
          for (uword c = r; c < p; ++c) {
            Gs(r, c) += w_xr * xi[c];
          }
        }
      }
      for (uword r = 0; r < p; ++r) {
        for (uword c = r + 1; c < p; ++c) Gs(c, r) = Gs(r, c);
      }
      arma::mat As;
      if (!inv_spd_pivoted(Gs, As)) { tau2[b] = Q[b] = df_res[b] = NA_REAL; continue; }
      arma::vec bh = As * gs;
      coef.col(b) = bh;
      for (uword j = 0; j < p; ++j) se(j, b) = std::sqrt(std::max(As(j, j), 0.0));
      tau2[b] = t2; Q[b] = Qb; df_res[b] = dfb;
    } catch (const std::exception& e) {
      #ifdef _OPENMP
      #pragma omp critical
      #endif
      {
        if (!omp_error) { omp_error = true; omp_error_msg = e.what(); }
      }
    } catch (...) {
      #ifdef _OPENMP
      #pragma omp critical
      #endif
      {
        if (!omp_error) { omp_error = true; omp_error_msg = "Unknown C++ exception in meta_re_reg_dl_cpp."; }
      }
    }
  }
  if (omp_error) stop(omp_error_msg);

  return Rcpp::List::create(
    _["coef"]    = coef,
    _["se_coef"] = se,
    _["tau2"]    = tau2,
    _["Q"]       = Q,
    _["df_res"]  = df_res
  );
}

// ----- Stouffer (Z-combiner) -----

// [[Rcpp::export]]
Rcpp::List stouffer_combine_cpp(const arma::mat& z,
                                Rcpp::Nullable<Rcpp::NumericVector> weights = R_NilValue,
                                const int min_subj = 1) {
  const uword S = z.n_rows, B = z.n_cols;
  NumericVector Z(B), p(B);

  std::vector<double> w(S, 1.0);
  if (weights.isNotNull()) {
    NumericVector ww(weights);
    if (static_cast<uword>(ww.size()) != S) {
      stop("weights length must equal number of subjects (rows of z).");
    }
    for (uword i = 0; i < S; ++i) w[i] = ww[i];
  }
  #ifdef _OPENMP
  const int n_threads = fmrigds_omp_threads();
  #endif

  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(n_threads)
  #endif
  for (long b = 0; b < static_cast<long>(B); ++b) {
    double num = 0.0, den2 = 0.0; int k = 0;
    for (uword i = 0; i < S; ++i) {
      double zi = z(i, b);
      double wi = w[i];
      if (finite_(zi) && finite_(wi) && wi != 0.0) {
        num += wi * zi;
        den2 += wi * wi;
        ++k;
      }
    }
    if (k < min_subj || k == 0 || den2 <= 0.0) { Z[b] = p[b] = NA_REAL; continue; }
    double Zb = num / std::sqrt(den2);
    Z[b] = Zb;
    p[b] = std::erfc(std::fabs(Zb) / std::sqrt(2.0));
  }
  return Rcpp::List::create(_["z_g"] = Z, _["p_g"] = p);
}

// ----- Fisher (p-combiner) -----

// Validate outside parallel regions. Missing entries contribute no evidence.
// Keep exact endpoints: p = 0 gives an infinite statistic and p = 1 adds zero.
inline void validate_probabilities(const arma::mat& pmat) {
  for (double p : pmat) {
    if (p < 0.0 || p > 1.0) stop("Combiner p-values must be in [0, 1] or missing.");
  }
}

// [[Rcpp::export]]
Rcpp::List fisher_combine_cpp(const arma::mat& pmat, const int min_subj = 1) {
  validate_probabilities(pmat);
  const uword S = pmat.n_rows, B = pmat.n_cols;
  NumericVector stat(B), df(B), p(B);
  #ifdef _OPENMP
  const int n_threads = fmrigds_omp_threads();
  #endif

  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(n_threads)
  #endif
  for (long b = 0; b < static_cast<long>(B); ++b) {
    double X2 = 0.0; int k = 0;
    for (uword i = 0; i < S; ++i) {
      const double pi = pmat(i, b);
      if (finite_(pi)) { X2 += -2.0 * std::log(pi); ++k; }
    }
    if (k == 0 || k < min_subj) { stat[b]=df[b]=p[b]=NA_REAL; continue; }
    stat[b] = X2;
    df[b] = 2.0 * k;
  }
  // Distribution calls may signal R warnings. Keep them on the main thread.
  for (uword b = 0; b < B; ++b)
    if (finite_(df[b])) p[b] = R::pchisq(stat[b], df[b], 0, 0);
  return Rcpp::List::create(_["chi2"] = stat, _["df"] = df, _["p_g"] = p);
}

// ----- Lancaster (weighted Fisher) -----

// [[Rcpp::export]]
Rcpp::List lancaster_combine_cpp(const arma::mat& pmat,
                                 const Rcpp::IntegerVector dfw,
                                 const int min_subj = 1) {
  validate_probabilities(pmat);
  const uword S = pmat.n_rows, B = pmat.n_cols;
  NumericVector stat(B), df(B), p(B);

  if (static_cast<uword>(dfw.size()) != S)
    stop("dfw length must equal number of subjects (rows of p).");
  for (uword i = 0; i < S; ++i) {
    if (dfw[i] == NA_INTEGER || dfw[i] < 1) {
      stop("dfw entries must be positive integers.");
    }
  }

  // qchisq and pchisq must run on the main thread.
  for (long b = 0; b < static_cast<long>(B); ++b) {
    double X2 = 0.0; double df_sum = 0; int k = 0;
    for (uword i = 0; i < S; ++i) {
      const double pi = pmat(i, b);
      if (finite_(pi)) {
        int wi = dfw[i];
        // Upper-tail quantile: qchisq(1 - p) overflows to Inf once 1 - p rounds to 1.
        double chi_i = R::qchisq(pi, 2.0 * wi, /*lower_tail*/0, /*log_p*/0);
        X2 += chi_i; df_sum += 2.0 * wi; ++k;
      }
    }
    if (k == 0 || k < min_subj || df_sum <= 0) { stat[b]=df[b]=p[b]=NA_REAL; continue; }
    double pb = R::pchisq(X2, (double)df_sum, /*lower_tail*/0, /*log_p*/0);
    stat[b] = X2; df[b] = (double)df_sum; p[b] = pb;
  }
  return Rcpp::List::create(_["chi2"] = stat, _["df"] = df, _["p_g"] = p);
}

// ----- Permutation tests ----------------------------------------------------

inline double perm_tail_p(const double obs, const double null_stat, const int tail) {
  if (!finite_(obs) || !finite_(null_stat)) return 0.0;
  const double tol = 1e-12 * std::max(1.0, std::fabs(obs));
  if (tail == 1) return null_stat <= obs + tol ? 1.0 : 0.0;       // less
  if (tail == 2) return null_stat >= obs - tol ? 1.0 : 0.0;       // greater
  return std::fabs(null_stat) >= std::fabs(obs) - tol ? 1.0 : 0.0; // two.sided
}

// Tail-specific "extremeness" of a statistic: larger is more extreme in the
// direction of the alternative. Used for max-statistic FWER control.
inline double perm_tail_extreme(const double t, const int tail) {
  if (tail == 1) return -t;          // less
  if (tail == 2) return t;           // greater
  return std::fabs(t);               // two.sided
}

// Two-pass centered two-sample t statistic from a column pointer and 0/1 group
// vector. Order-independent (matching stats::t.test) and immune to catastrophic
// cancellation even when the two groups have widely separated means.
template <typename GroupFn>
inline double t_twosample_twopass(const double* col,
                                  const uword S,
                                  GroupFn group_of,
                                  const int min_group,
                                  const bool welch,
                                  double* out_est = nullptr,
                                  double* out_se2 = nullptr,
                                  double* out_df = nullptr) {
  double s0 = 0.0, s1 = 0.0;
  int n0 = 0, n1 = 0;
  for (uword i = 0; i < S; ++i) {
    const double y = col[i];
    if (!finite_(y)) continue;
    if (group_of(i) == 1) { s1 += y; ++n1; } else { s0 += y; ++n0; }
  }
  if (n0 < min_group || n1 < min_group || n0 < 2 || n1 < 2) {
    if (out_est) *out_est = NA_REAL;
    if (out_se2) *out_se2 = NA_REAL;
    if (out_df) *out_df = NA_REAL;
    return NA_REAL;
  }
  const double m0 = s0 / static_cast<double>(n0);
  const double m1 = s1 / static_cast<double>(n1);
  double ss0 = 0.0, ss1 = 0.0;
  for (uword i = 0; i < S; ++i) {
    const double y = col[i];
    if (!finite_(y)) continue;
    if (group_of(i) == 1) {
      const double d = y - m1;
      ss1 += d * d;
    } else {
      const double d = y - m0;
      ss0 += d * d;
    }
  }
  const double v0 = ss0 / static_cast<double>(n0 - 1);
  const double v1 = ss1 / static_cast<double>(n1 - 1);
  if (!finite_(v0) || !finite_(v1)) {
    if (out_est) *out_est = m1 - m0;
    if (out_se2) *out_se2 = NA_REAL;
    if (out_df) *out_df = NA_REAL;
    return NA_REAL;
  }
  double se2 = NA_REAL;
  double dfb = NA_REAL;
  if (welch) {
    const double a = v0 / static_cast<double>(n0);
    const double c = v1 / static_cast<double>(n1);
    se2 = a + c;
    const double den = (a * a) / static_cast<double>(n0 - 1) +
                       (c * c) / static_cast<double>(n1 - 1);
    dfb = (den > 0.0 && finite_(den)) ? (se2 * se2) / den : NA_REAL;
  } else {
    const double sp2 = ((n0 - 1.0) * v0 + (n1 - 1.0) * v1) /
                       static_cast<double>(n0 + n1 - 2);
    se2 = sp2 * (1.0 / static_cast<double>(n0) + 1.0 / static_cast<double>(n1));
    dfb = static_cast<double>(n0 + n1 - 2);
  }
  if (out_est) *out_est = m1 - m0;
  if (out_se2) *out_se2 = se2;
  if (out_df) *out_df = dfb;
  if (!(se2 > 0.0) || !finite_(se2)) return NA_REAL;
  return (m1 - m0) / std::sqrt(se2);
}

inline void validate_permutation_beta(const arma::mat& beta, const char* context) {
  for (uword b = 0; b < beta.n_cols; ++b) for (uword i = 0; i < beta.n_rows; ++i) {
    const double y = beta(i, b);
    if (std::isinf(y)) stop("%s outcomes must be finite, NA or NaN.", context);
  }
}

inline void validate_sign_matrix(const arma::imat& sign_mat, const uword subjects) {
  if (sign_mat.n_rows == 0 || sign_mat.n_cols != subjects)
    stop("sign_mat must be a nonempty matrix with one column per subject.");
  for (uword p = 0; p < sign_mat.n_rows; ++p) for (uword i = 0; i < subjects; ++i)
    if (sign_mat(p, i) != -1 && sign_mat(p, i) != 1)
      stop("sign_mat entries must be -1 or 1.");
}

inline void validate_group_matrix(const arma::imat& group_mat, const uword subjects,
                                  const int min_group) {
  if (group_mat.n_rows == 0 || group_mat.n_cols != subjects)
    stop("group_mat must be a nonempty matrix with one column per subject.");
  for (uword p = 0; p < group_mat.n_rows; ++p) {
    int n0 = 0, n1 = 0;
    for (uword i = 0; i < subjects; ++i) {
      const int g = group_mat(p, i);
      if (g != 0 && g != 1) stop("group_mat entries must be 0 or 1.");
      if (g == 0) ++n0; else ++n1;
    }
    if (n0 < min_group || n1 < min_group)
      stop("each group_mat row must retain at least min_group subjects in each group.");
  }
}

// sign_mat is n_perm x subjects with entries -1/+1. The observed statistic is
// always computed from the unpermuted data. When skip_first is true, row 1 of
// sign_mat is the identity relabelling and is excluded from the null set so the
// observed statistic is not double counted. p-values use
// p = (1 + #{null >= obs}) / (1 + n_null), with "more extreme" defined by the
// requested tail (two-sided |t|, greater t, less -t), also for the max-stat FWER.
// [[Rcpp::export]]
Rcpp::List perm_onesample_t_cpp(const arma::mat& beta,
                                const arma::imat& sign_mat,
                                const int tail = 0,
                                const int min_subj = 2,
                                const bool skip_first = false) {
  const uword S = beta.n_rows, B = beta.n_cols;
  const uword P = sign_mat.n_rows;
  if (min_subj < 1 || min_subj > static_cast<int>(S)) stop("min_subj must be between 1 and the number of subjects.");
  validate_permutation_beta(beta, "perm:onesample");
  validate_sign_matrix(sign_mat, S);
  const uword first = (skip_first && P > 0) ? 1 : 0;
  if (P <= first) stop("perm:onesample needs at least one null sign flip.");
  const double n_null = static_cast<double>(P - first);

  NumericVector estimate(B), se(B), stat(B), df(B), p_perm(B), p_fwer(B);
  NumericVector max_null(P);
  const int n_threads = fmrigds_omp_threads();

  // Pass 0: observed voxelwise statistics (O(B * S))
  for (uword b = 0; b < B; ++b) {
    const double* col = beta.colptr(b);
    PermMoments m;
    for (uword i = 0; i < S; ++i) {
      if (finite_(col[i])) m.add(col[i]);
    }
    const double tobs = m.statistic(min_subj);
    estimate[b] = m.n >= min_subj ? m.mean() : NA_REAL;
    se[b] = m.n >= min_subj ? m.se() : NA_REAL;
    stat[b] = tobs;
    df[b] = m.n >= min_subj ? m.n - 1.0 : NA_REAL;
  }

  // Transpose sign_mat to [S x P] so each permutation column is contiguous.
  // Single fused O(P * B * S) pass updates both max_null[pp] and per-voxel
  // marginal counts without recomputing t_{pp, b} a second time.
  const arma::imat sign_t = sign_mat.t();
  const int n_workers = std::max(1, std::min(n_threads, static_cast<int>(P)));
  std::vector<std::vector<double>> count_tls(n_workers, std::vector<double>(B, 0.0));
  std::vector<std::vector<double>> valid_tls(n_workers, std::vector<double>(B, 0.0));

  #ifdef _OPENMP
  #pragma omp parallel num_threads(n_workers)
  #endif
  {
    int tid = 0;
    #ifdef _OPENMP
    tid = omp_get_thread_num();
    #endif
    double* c_loc = count_tls[tid].data();
    double* v_loc = valid_tls[tid].data();

    #ifdef _OPENMP
    #pragma omp for schedule(static)
    #endif
    for (long pp = 0; pp < static_cast<long>(P); ++pp) {
      const int* s_pp = sign_t.colptr(static_cast<uword>(pp));
      const bool in_null = (static_cast<uword>(pp) >= first);
      double max_ext = R_NegInf;
      for (uword b = 0; b < B; ++b) {
        const double* col = beta.colptr(b);
        PermMoments m;
        for (uword i = 0; i < S; ++i) {
          const double y = col[i];
          if (finite_(y)) m.add(s_pp[i] * y);
        }
        const double tp = m.statistic(min_subj);
        if (!finite_(tp)) continue;
        max_ext = std::max(max_ext, perm_tail_extreme(tp, tail));
        if (in_null && finite_(stat[b])) {
          v_loc[b] += 1.0;
          c_loc[b] += perm_tail_p(stat[b], tp, tail);
        }
      }
      max_null[pp] = max_ext;
    }
  }

  std::vector<double> null_sorted;
  null_sorted.reserve(P - first);
  for (uword pp = first; pp < P; ++pp) null_sorted.push_back(max_null[pp]);
  std::sort(null_sorted.begin(), null_sorted.end());

  for (uword b = 0; b < B; ++b) {
    const double tobs = stat[b];
    if (!finite_(tobs)) {
      p_perm[b] = p_fwer[b] = NA_REAL;
      continue;
    }
    double count = 0.0, valid = 0.0;
    for (int t = 0; t < n_workers; ++t) {
      count += count_tls[t][b];
      valid += valid_tls[t][b];
    }
    const double obs_ext = perm_tail_extreme(tobs, tail);
    const double cut = obs_ext - 1e-12 * std::max(1.0, std::fabs(obs_ext));
    const auto it = std::lower_bound(null_sorted.begin(), null_sorted.end(), cut);
    const double count_fwer = static_cast<double>(null_sorted.end() - it);
    p_perm[b] = (count + 1.0) / (valid + 1.0);
    p_fwer[b] = std::max(p_perm[b], (count_fwer + 1.0) / (n_null + 1.0));
  }

  return Rcpp::List::create(
    _["beta_g"] = estimate,
    _["se_g"] = se,
    _["t_g"] = stat,
    _["df"] = df,
    _["p_perm"] = p_perm,
    _["p_fwer"] = p_fwer,
    _["max_t_null"] = max_null
  );
}

// group_mat is n_perm x subjects with entries 0/1; group is the observed 0/1
// labelling (length = subjects). The observed effect
// mean(group == 1) - mean(group == 0) is always computed from `group`, never
// from a row of group_mat. When skip_first is true, row 1 of group_mat is the
// identity relabelling and is excluded from the null set.
// p = (1 + #{null >= obs}) / (1 + n_null).
// [[Rcpp::export]]
Rcpp::List perm_twosample_t_cpp(const arma::mat& beta,
                                const arma::imat& group_mat,
                                const Rcpp::IntegerVector& group,
                                const int tail = 0,
                                const bool welch = true,
                                const int min_group = 2,
                                const bool skip_first = false) {
  const uword S = beta.n_rows, B = beta.n_cols;
  const uword P = group_mat.n_rows;
  if (min_group < 2 || min_group > static_cast<int>(S)) stop("min_group must be between 2 and the number of subjects.");
  validate_permutation_beta(beta, "perm:twosample");
  validate_group_matrix(group_mat, S, min_group);
  if (static_cast<uword>(group.size()) != S) stop("group length must equal number of subjects.");
  const uword first = (skip_first && P > 0) ? 1 : 0;
  if (P <= first) stop("perm:twosample needs at least one null relabelling.");
  const double n_null = static_cast<double>(P - first);
  std::vector<int> g(S);
  int observed_n0 = 0, observed_n1 = 0;
  for (uword i = 0; i < S; ++i) {
    g[i] = group[i];
    if (g[i] != 0 && g[i] != 1) stop("group entries must be 0 or 1.");
    if (g[i] == 0) ++observed_n0; else ++observed_n1;
  }
  if (observed_n0 < min_group || observed_n1 < min_group)
    stop("group must retain at least min_group subjects in each group.");

  NumericVector estimate(B), se(B), stat(B), df(B), p_perm(B), p_fwer(B);
  NumericVector max_null(P);
  const int n_threads = fmrigds_omp_threads();

  // Pass 0: observed voxelwise statistics (O(B * S))
  for (uword b = 0; b < B; ++b) {
    const double* col = beta.colptr(b);
    double est_b = NA_REAL, se2 = NA_REAL, dfb = NA_REAL;
    const double tobs = t_twosample_twopass(
      col, S,
      [&](uword i) { return g[i]; },
      min_group, welch, &est_b, &se2, &dfb
    );
    estimate[b] = est_b;
    se[b] = (se2 > 0.0 && finite_(se2)) ? std::sqrt(se2) : NA_REAL;
    stat[b] = tobs;
    df[b] = dfb;
  }

  // Transpose group_mat to [S x P] for contiguous column access and fuse into
  // a single O(P * B * S) pass.
  const arma::imat group_t = group_mat.t();
  const int n_workers = std::max(1, std::min(n_threads, static_cast<int>(P)));
  std::vector<std::vector<double>> count_tls(n_workers, std::vector<double>(B, 0.0));
  std::vector<std::vector<double>> valid_tls(n_workers, std::vector<double>(B, 0.0));

  #ifdef _OPENMP
  #pragma omp parallel num_threads(n_workers)
  #endif
  {
    int tid = 0;
    #ifdef _OPENMP
    tid = omp_get_thread_num();
    #endif
    double* c_loc = count_tls[tid].data();
    double* v_loc = valid_tls[tid].data();

    #ifdef _OPENMP
    #pragma omp for schedule(static)
    #endif
    for (long pp = 0; pp < static_cast<long>(P); ++pp) {
      const int* g_pp = group_t.colptr(static_cast<uword>(pp));
      const bool in_null = (static_cast<uword>(pp) >= first);
      double max_ext = R_NegInf;
      for (uword b = 0; b < B; ++b) {
        const double tp = t_twosample_twopass(
          beta.colptr(b), S,
          [&](uword i) { return g_pp[i]; },
          min_group, welch
        );
        if (!finite_(tp)) continue;
        max_ext = std::max(max_ext, perm_tail_extreme(tp, tail));
        if (in_null && finite_(stat[b])) {
          v_loc[b] += 1.0;
          c_loc[b] += perm_tail_p(stat[b], tp, tail);
        }
      }
      max_null[pp] = max_ext;
    }
  }

  std::vector<double> null_sorted;
  null_sorted.reserve(P - first);
  for (uword pp = first; pp < P; ++pp) null_sorted.push_back(max_null[pp]);
  std::sort(null_sorted.begin(), null_sorted.end());

  for (uword b = 0; b < B; ++b) {
    const double tobs = stat[b];
    if (!finite_(tobs)) {
      p_perm[b] = p_fwer[b] = NA_REAL;
      continue;
    }
    double count = 0.0, valid = 0.0;
    for (int t = 0; t < n_workers; ++t) {
      count += count_tls[t][b];
      valid += valid_tls[t][b];
    }
    const double obs_ext = perm_tail_extreme(tobs, tail);
    const double cut = obs_ext - 1e-12 * std::max(1.0, std::fabs(obs_ext));
    const auto it = std::lower_bound(null_sorted.begin(), null_sorted.end(), cut);
    const double count_fwer = static_cast<double>(null_sorted.end() - it);
    p_perm[b] = (count + 1.0) / (valid + 1.0);
    p_fwer[b] = std::max(p_perm[b], (count_fwer + 1.0) / (n_null + 1.0));
  }

  return Rcpp::List::create(
    _["beta_g"] = estimate,
    _["se_g"] = se,
    _["t_g"] = stat,
    _["df"] = df,
    _["p_perm"] = p_perm,
    _["p_fwer"] = p_fwer,
    _["max_t_null"] = max_null
  );
}
