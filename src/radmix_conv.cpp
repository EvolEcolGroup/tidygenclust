// Permutation-invariant Q-matrix distances for multi-start convergence
// testing (gt_radmix(n_conv = ...) and gt_admix_conv()).
//
// Origin of the code
// ------------------
// Adapted from q_distance() in src/multistart.hpp of admixer
// (https://github.com/aalbrechtsen/admixer; Copyright (c) 2026 aalbrechtsen,
// MIT licence; see inst/COPYRIGHTS). Changed: inputs are column-major R
// NumericMatrix objects (N x K), the linear assignment problem is solved
// with the shared Hungarian solver radmix::lsap() in src/radmix_lsap.h, and
// the 1-based optimal column permutation is returned alongside the three
// distance summaries.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>
#include "radmix_lsap.h"

// Compute the distance between two N x K Q matrices `a` and `b` after
// matching the columns of `b` to those of `a` to minimise the total squared
// difference sum_{i,k} (a[i, k] - b[i, perm[k]])^2.
//
// Returns list(max_abs, mean_sum, rmse, perm), where:
// - perm: 1-based integer vector of length K giving the column of `b`
//   matched to each column of `a` (so `b[, perm]` aligns `b` to `a`);
// - max_abs: max_{i,k} |a[i, k] - b[i, perm[k]]|;
// - mean_sum: mean_i sum_k |a[i, k] - b[i, perm[k]]|;
// - rmse: sqrt(mean_i sum_k (a[i, k] - b[i, perm[k]])^2).
// [[Rcpp::export]]
Rcpp::List radmix_q_distance_cpp(Rcpp::NumericMatrix a,
                                 Rcpp::NumericMatrix b) {
  const int n = a.nrow();
  const int k = a.ncol();
  if (b.nrow() != n || b.ncol() != k) {
    Rcpp::stop("'a' and 'b' must have the same dimensions");
  }
  if (n < 1 || k < 1) {
    Rcpp::stop("'a' and 'b' must have at least one row and one column");
  }
  // K x K row-major cost matrix: cost[u, v] = sum_i (a[i, u] - b[i, v])^2
  std::vector<double> cost(static_cast<size_t>(k) * k, 0.0);
  for (int u = 0; u < k; ++u) {
    const double* au = a.begin() + static_cast<size_t>(u) * n;
    for (int v = 0; v < k; ++v) {
      const double* bv = b.begin() + static_cast<size_t>(v) * n;
      double s = 0.0;
      for (int i = 0; i < n; ++i) {
        const double d = au[i] - bv[i];
        s += d * d;
      }
      cost[static_cast<size_t>(u) * k + v] = s;
    }
  }
  // optimal 0-based matching: column u of `a` <-> column col[u] of `b`
  // (also handles K == 1 and rejects non-finite costs with an R error)
  const std::vector<int> col = radmix::lsap(cost, k);
  double max_abs = 0.0;
  double sum_abs = 0.0;
  double sum_sq = 0.0;
  for (int u = 0; u < k; ++u) {
    const double* au = a.begin() + static_cast<size_t>(u) * n;
    const double* bv = b.begin() + static_cast<size_t>(col[u]) * n;
    for (int i = 0; i < n; ++i) {
      const double d = au[i] - bv[i];
      const double ad = std::fabs(d);
      if (ad > max_abs) max_abs = ad;
      sum_abs += ad;
      sum_sq += d * d;
    }
  }
  Rcpp::IntegerVector perm(k);
  for (int u = 0; u < k; ++u) {
    perm[u] = col[u] + 1;
  }
  return Rcpp::List::create(
      Rcpp::Named("max_abs") = max_abs,
      Rcpp::Named("mean_sum") = sum_abs / n,
      Rcpp::Named("rmse") = std::sqrt(sum_sq / n),
      Rcpp::Named("perm") = perm);
}
