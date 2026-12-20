#ifndef FMRIGDS_PERM_MOMENTS_H
#define FMRIGDS_PERM_MOMENTS_H

#include <R_ext/Arith.h>
#include <cmath>

// Package-local OpenMP thread count (defined in reducers_core.cpp).
int fmrigds_omp_threads();

// Shift each signed sample by its first finite value. Translating the
// original data before a sign flip would change the null hypothesis.
struct PermMoments {
  int n = 0;
  double origin = 0, sum = 0, ss = 0;

  void add(double y) {
    if (!n) origin = y;
    const double d = y - origin;
    sum += d;
    ss += d * d;
    ++n;
  }
  double mean() const { return n ? origin + sum / n : NA_REAL; }
  double variance() const {
    if (n < 2) return NA_REAL;
    double v = (ss - sum * (sum / n)) / (n - 1);
    if (v < 0.0 && v > -1e-12 * (ss + 1.0)) v = 0.0;
    return v >= 0.0 && std::isfinite(v) ? v : NA_REAL;
  }
  double se() const {
    const double v = variance();
    return v > 0.0 && std::isfinite(v) ? std::sqrt(v / n) : NA_REAL;
  }
  double statistic(int minimum) const {
    return n >= minimum ? mean() / se() : NA_REAL;
  }
};
#endif
