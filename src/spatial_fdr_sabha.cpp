// SABHA-style spatial FDR: structure-adaptive weighted BH (fdr:sabha).
// Ported from fmrireg src/spatial_fdr.cpp (review 2026-10 contract) so that
// results are identical to fmrireg::spatial_fdr(). Kernels are prefixed
// `sabha_` to keep them distinct from fmrigds's parcel-level fdr:spatial.
#include <Rcpp.h>
#include <algorithm>
#include <utility>
#include <vector>

using namespace Rcpp;

// Groupwise pi0 counts (#p>tau) and sizes ------------------------------------
// `group` must already hold the authoritative 1..G numbering (assigned in R
// from sorted labels / factor levels) and `G` is the number of groups, so
// that pi0, neighbor smoothing and feature weights all share one indexing.
// NA groups are skipped.
// [[Rcpp::export]]
List sabha_group_pi0_counts_cpp(NumericVector p, IntegerVector group, double tau, int G) {
  int n = p.size();
  if (group.size() != n) {
    stop("group length must match p length.");
  }
  
  // Validate tau
  if (tau <= 0.0 || tau >= 1.0) {
    stop("tau must be in (0, 1)");
  }
  
  if (G < 1) {
    stop("No valid groups found");
  }
  
  IntegerVector m_g(G);       // sizes
  IntegerVector tail_g(G);    // # p > tau
  
  for (int i = 0; i < n; ++i) {
    if (IntegerVector::is_na(group[i])) continue;
    
    int idx = group[i] - 1;
    if (idx < 0 || idx >= G) {
      stop("group ids must lie in 1..G");
    }
    
    // Only tests with a finite p-value count: missing tests are also left out
    // of the weighted BH step, and counting them here would lower pi0.
    if (!R_finite(p[i])) continue;
    ++m_g[idx];
    if (p[i] > tau) {
      ++tail_g[idx];
    }
  }
  
  NumericVector pi0_raw(G);
  for (int j = 0; j < G; ++j) {
    if (m_g[j] == 0) { 
      pi0_raw[j] = NA_REAL; 
      continue; 
    }
    
    double est = (double)tail_g[j] / ((1.0 - tau) * (double)m_g[j]);
    
    // Bound estimate to [0, 1]
    if (!R_finite(est) || est < 0.0) est = 0.0;
    if (est > 1.0) est = 1.0;
    
    pi0_raw[j] = est;
  }
  
  return List::create(
    _["G"] = G,
    _["m_g"] = m_g,
    _["tail_g"] = tail_g,
    _["pi0_raw"] = pi0_raw
  );
}

// Simple neighbor-mean smoothing of pi0 over adjacency -----------------------
// neighbors: list of integer vectors (1-based neighbor ids) length G
// [[Rcpp::export]]
NumericVector sabha_pi0_smooth_cpp(NumericVector pi0_raw, List neighbors,
                             double lambda, int iters) {
  int G = pi0_raw.size();
  
  if (neighbors.size() != G) {
    stop("neighbors list must have length G");
  }
  
  if (lambda < 0.0) {
    warning("lambda < 0 is not recommended; setting to 0");
    lambda = 0.0;
  }
  
  if (iters < 1) {
    warning("iters must be >= 1; setting to 1");
    iters = 1;
  }
  
  NumericVector cur = clone(pi0_raw);
  NumericVector nxt(G);
  
  for (int t = 0; t < iters; ++t) {
    for (int g = 0; g < G; ++g) {
      // Handle NA values
      if (!R_finite(cur[g])) {
        nxt[g] = cur[g];
        continue;
      }
      
      // Get neighbors for group g
      SEXP nb_sexp = neighbors[g];
      if (Rf_isNull(nb_sexp)) {
        nxt[g] = cur[g];
        continue;
      }
      
      double mean_nb = 0.0;
      int cnt = 0;

      if (TYPEOF(nb_sexp) == INTSXP) {
        IntegerVector nb = as<IntegerVector>(nb_sexp);
        for (int k = 0; k < nb.size(); ++k) {
          if (IntegerVector::is_na(nb[k])) continue;
          int j = nb[k] - 1;  // Convert to 0-based
          if (j >= 0 && j < G && j != g && R_finite(cur[j])) {
            mean_nb += cur[j];
            ++cnt;
          }
        }
      } else {
        NumericVector nb = as<NumericVector>(nb_sexp);
        for (int k = 0; k < nb.size(); ++k) {
          double val = nb[k];
          if (!R_finite(val)) continue;
          int j = static_cast<int>(val) - 1;  // Convert to 0-based
          if (j >= 0 && j < G && j != g && R_finite(cur[j])) {
            mean_nb += cur[j];
            ++cnt;
          }
        }
      }
      
      if (cnt > 0) {
        mean_nb /= (double)cnt;
        nxt[g] = (cur[g] + lambda * mean_nb) / (1.0 + lambda);
      } else {
        nxt[g] = cur[g];  // No valid neighbors
      }
    }
    cur = clone(nxt);
  }
  
  return cur;
}

// Weighted BH: returns reject mask + threshold + k ---------------------------
// We normalize weights inside so sum(w)=m, as required for weighted BH.
// [[Rcpp::export]]
List sabha_weighted_bh_cpp(NumericVector p, NumericVector w, double alpha) {
  int n = p.size();
  
  if (w.size() != n) {
    stop("w length must match p length.");
  }
  
  if (alpha <= 0.0 || alpha >= 1.0) {
    stop("alpha must be in (0, 1)");
  }
  
  // Clone weights to avoid modifying input
  NumericVector weights = clone(w);
  
  // Normalize weights to sum = n_valid.
  // Handle +Inf weights (e.g., min_pi0 == 0 with pi0_sm == 0) as the exact
  // limit pi0 -> 0+: all weight mass concentrates on the +Inf entries.
  int n_valid = 0;
  int n_inf = 0;
  double max_w = 0.0;

  for (int i = 0; i < n; ++i) {
    if (!R_finite(p[i])) {
      weights[i] = 0.0;  // Zero weight for NA p-values
      continue;
    }
    n_valid++;
    double wi = weights[i];
    if (std::isinf(wi) && wi > 0.0) {
      n_inf++;
    } else if (R_finite(wi) && wi > 0.0) {
      if (wi > max_w) max_w = wi;
    }
  }

  if (n_valid == 0) {
    // No valid p-values
    return List::create(
      _["reject"] = LogicalVector(n, false),
      _["threshold"] = 0.0,
      _["k"] = 0,
      _["w_norm"] = weights
    );
  }

  if (n_inf > 0) {
    const double w_inf = (double)n_valid / (double)n_inf;
    for (int i = 0; i < n; ++i) {
      if (!R_finite(p[i])) {
        weights[i] = 0.0;
      } else {
        double wi = weights[i];
        weights[i] = (std::isinf(wi) && wi > 0.0) ? w_inf : 0.0;
      }
    }
  } else {
    const double inv_max = (max_w > 0.0) ? (1.0 / max_w) : 1.0;
    double sw_scaled = 0.0;
    for (int i = 0; i < n; ++i) {
      if (!R_finite(p[i])) continue;
      double wi = weights[i];
      if (!R_finite(wi) || wi <= 0.0) {
        wi = 1e-8;
      }
      double ws = wi * inv_max;
      weights[i] = ws;
      sw_scaled += ws;
    }
    const double scale = (sw_scaled > 0.0) ? ((double)n_valid / sw_scaled) : 1.0;
    for (int i = 0; i < n; ++i) {
      if (R_finite(p[i])) {
        weights[i] *= scale;
      }
    }
  }

  // Build q = p / w and sort
  std::vector<std::pair<double, int>> arr;
  arr.reserve(n_valid);

  for (int i = 0; i < n; ++i) {
    if (!R_finite(p[i])) continue;

    double qi;
    if (weights[i] > 0.0) {
      qi = p[i] / weights[i];
      if (!R_finite(qi)) qi = R_PosInf;
    } else {
      qi = (p[i] <= 0.0) ? 0.0 : R_PosInf;
    }

    arr.emplace_back(qi, i);
  }

  std::sort(arr.begin(), arr.end(),
            [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
              return a.first < b.first;
            });

  // Find largest k with q_(k) <= alpha * k / n_valid
  int kmax = 0;
  double tstar = 0.0;

  for (int k = 1; k <= n_valid; ++k) {
    double thresh = alpha * ((double)k / (double)n_valid);
    if (arr[k-1].first <= thresh) {
      kmax = k;
      tstar = thresh;
    }
  }

  // Build rejection vector directly from the sorted scaled p-values so
  // sum(reject) is always consistent with kmax without multiplication drift.
  LogicalVector reject(n, false);

  if (kmax > 0) {
    for (int k = 0; k < kmax; ++k) {
      reject[arr[k].second] = true;
    }
    for (int k = kmax; k < n_valid; ++k) {
      if (arr[k].first <= tstar) {
        reject[arr[k].second] = true;
      } else {
        break;
      }
    }
  }
  
  return List::create(
    _["reject"] = reject,
    _["threshold"] = tstar,
    _["k"] = kmax,
    _["w_norm"] = weights
  );
}

// BH q-values on scaled p': q = p / w (step-up estimator) --------------------
// [[Rcpp::export]]
NumericVector sabha_bh_qvalues_scaled_cpp(NumericVector q) {
  int n = q.size();
  
  // Count valid values (include +Inf scaled p' from zero-weight valid tests;
  // only skip NA/NaN).
  int n_valid = 0;
  for (int i = 0; i < n; ++i) {
    if (!ISNAN(q[i])) n_valid++;
  }
  
  if (n_valid == 0) {
    return NumericVector(n, NA_REAL);
  }
  
  // Build array of valid values with indices
  std::vector<std::pair<double, int>> arr;
  arr.reserve(n_valid);
  
  for (int i = 0; i < n; ++i) {
    if (ISNAN(q[i])) continue;
    
    double qi = q[i];
    if (qi < 0.0) qi = 0.0;
    if (qi > 1.0) qi = 1.0;
    
    arr.emplace_back(qi, i);
  }
  
  // Sort by q-value
  std::sort(arr.begin(), arr.end(),
            [](const std::pair<double, int>& a, const std::pair<double, int>& b) {
              return a.first < b.first;
            });
  
  // Compute q-values
  NumericVector qv(n, NA_REAL);
  double minv = 1.0;
  
  for (int k = n_valid; k >= 1; --k) {
    double val = (double)n_valid * arr[k-1].first / (double)k;
    
    if (!R_finite(val)) val = 1.0;
    if (val < minv) minv = val;
    
    qv[arr[k-1].second] = std::min(1.0, std::max(0.0, minv));
  }
  
  return qv;
}