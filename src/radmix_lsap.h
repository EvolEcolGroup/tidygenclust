#ifndef RADMIX_LSAP_H
#define RADMIX_LSAP_H

// Square linear sum assignment solver (Hungarian algorithm, O(n^3)), shared
// by clumppling cluster alignment (src/clumppling_assignment.cpp) and
// multi-start convergence testing for gt_radmix() / gt_admix_conv()
// (src/radmix_conv.cpp).
//
// Origin of the code
// ------------------
// Adapted from the O(n^3) implementation of the Hungarian algorithm
// "developed by Andrey Lopatin", in the article "Hungarian algorithm for
// solving the assignment problem" of cp-algorithms
// (https://cp-algorithms.com/graph/hungarian-algorithm.html, translated from
// https://e-maxx.ru/algo/assignment_hungary), Copyright (c) 2014-2025
// cp-algorithms contributors, licensed under CC BY-SA 4.0
// (https://creativecommons.org/licenses/by-sa/4.0/), which allows
// adaptations to be distributed under the GPL version 3 (see
// inst/COPYRIGHTS). Changed: the costs are doubles in a flat row-major
// vector, the result is the column of each row (0-based), the potentials are
// not used for the cost, and non-finite costs give an R error.

#include <Rcpp.h>
#include <algorithm>
#include <cstddef>
#include <limits>
#include <vector>

namespace radmix {

// Solve the square linear sum assignment problem (minimisation) for the
// n x n row-major cost matrix `a`; returns the 0-based column assigned to
// each row.
//
// This is the classic O(n^3) Hungarian algorithm in its shortest augmenting
// path form. It keeps dual potentials u (rows) and v (columns) such that the
// reduced cost a[i][j] - u[i] - v[j] is never negative, and is zero on every
// matched pair. Rows are added one at a time: from the new row, a
// Dijkstra-like search over reduced costs grows a tree of alternating paths
// (unmatched edge to a column, matched edge back to that column's row) until
// it reaches a free column; the matching is then flipped along that path,
// which increases its size by one while keeping it optimal for the rows
// added so far. The costs should be finite: non-finite costs can leave no
// column reachable, which raises an R error.
inline std::vector<int> lsap(const std::vector<double>& a, int n) {
  if (n <= 0) return std::vector<int>();
  const double inf = std::numeric_limits<double>::infinity();
  // 1-based potentials and matchings, with index 0 as a sentinel
  // p[j]: the row matched to column j (0 if free); p[0] is the row being
  // added. way[j]: the previous column on the shortest path to column j.
  // minv[j]: the smallest reduced cost from a row in the tree to column j.
  // used[j]: column j (and the row matched to it) is in the tree.
  std::vector<double> u(n + 1, 0.0), v(n + 1, 0.0), minv(n + 1);
  std::vector<int> p(n + 1, 0), way(n + 1, 0);
  std::vector<char> used(n + 1);
  for (int i = 1; i <= n; ++i) {
    // start the search from row i, attached to the virtual column 0
    p[0] = i;
    int j0 = 0;
    std::fill(minv.begin(), minv.end(), inf);
    std::fill(used.begin(), used.end(), 0);
    do {
      // add column j0 (and its row i0) to the tree, and update the reduced
      // costs to the columns outside the tree through row i0
      used[j0] = 1;
      const int i0 = p[j0];
      double delta = inf;
      int j1 = 0;
      for (int j = 1; j <= n; ++j) {
        if (!used[j]) {
          const double cur =
              a[static_cast<size_t>(i0 - 1) * n + (j - 1)] - u[i0] - v[j];
          if (cur < minv[j]) {
            minv[j] = cur;
            way[j] = j0;
          }
          // j1: the closest column outside the tree (first one on ties)
          if (minv[j] < delta) {
            delta = minv[j];
            j1 = j;
          }
        }
      }
      // no reachable column: only possible with infinite or NaN costs
      if (j1 == 0) {
        Rcpp::stop("the assignment problem could not be solved (non-finite costs?)");
      }
      // shift the potentials by delta, so that the edge to column j1 has a
      // zero reduced cost: reduced costs stay non-negative, and those of the
      // edges within the tree do not change
      for (int j = 0; j <= n; ++j) {
        if (used[j]) {
          u[p[j]] += delta;
          v[j] -= delta;
        } else {
          minv[j] -= delta;
        }
      }
      j0 = j1;
      // stop when the new column is free (an augmenting path was found),
      // otherwise continue from the row matched to it
    } while (p[j0] != 0);
    // augment: walk back along the path, moving each row to the next column
    do {
      const int j1 = way[j0];
      p[j0] = p[j1];
      j0 = j1;
    } while (j0 != 0);
  }
  // convert the column -> row matching into 0-based row -> column
  std::vector<int> row2col(n);
  for (int j = 1; j <= n; ++j) {
    row2col[p[j] - 1] = j - 1;
  }
  return row2col;
}

}  // namespace radmix

#endif
