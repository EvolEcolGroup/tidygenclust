// Starting values for gt_radmix() from the SVD of the genotypes
// (init = "svd"): alternating least squares (ALS) on the factors of a
// truncated SVD, following ADAMIXTURE (model/als.py) and, more loosely,
// fastmixture (factorALS() in fastmixture/utils.py).
//
// Origin of the code
// ------------------
// radmix_als_cpp(), q_step(), p_step() and map_q_col() are a C++ adaptation
// of ALS() in adamixture/model/als.py of ADAMIXTURE, version 1.8.9
// (https://github.com/AI-sandbox/ADAMIXTURE), and radmix_svd_start() in
// R/radmix_svd.R prepares its inputs as that function does.
//   Copyright (c) 2024, Ioannidis Lab
// Distributed under the BSD 3-clause licence, whose full text (with its
// conditions and disclaimer) is in inst/COPYRIGHTS. Taken from ADAMIXTURE:
// the factors augmented with the allele frequencies and a column of ones,
// the weights 1 / max(f (1 - f), 1e-3) normalised to mean one, the order of
// the steps (P from Q extrapolated with momentum 0.8, then the weighted Q),
// the clipping and normalisation of Q (its mapQ) and of P, and the stopping
// rule on the root mean square change of Q. Changed in tidygenclust: the
// bounded least squares are solved directly or by coordinate descent
// (solve_rows(); ADAMIXTURE uses block principal pivoting), the first Q is
// the bounded Q step from 1 / K (ADAMIXTURE takes an unconstrained
// solution), and the final Q is projected onto the feasible set of the fit.
// fastmixture (GPL-3) gave the idea of an ALS start; none of its code is
// used here.
//
// The factorisation
// -----------------
// Under the ADMIXTURE model, the expected frequency of the alternate allele
// in individual i at locus j is pi_ji = sum_k p_jk q_ik, i.e. Pi = P Q'
// (loci x individuals). The truncated SVD of the centred and scaled
// genotypes, computed in R (radmix_svd_factors() in R/radmix_svd.R), gives a
// low-rank approximation Pi ~ Za Ua', where Za (loci x R) and Ua
// (individuals x R) are the scaled singular vectors, plus a last column
// holding the allele frequencies (in Za) and ones (in Ua), as assembled by
// radmix_svd_start(); R is the number of components plus one. ALS looks for P
// and Q such that P Q' ~ Za Ua', solving alternately for Q given P and for
// P given Q. Each step only involves products with the factors, never the
// genotypes, so an iteration costs O((I + J) K R), against O(I J K) for a
// pass over the genotypes.
//
// As in ADAMIXTURE:
// - each individual (and each locus) is solved by least squares bounded in
//   [0, 1] (ADAMIXTURE uses scipy's BVLS; we use solve_rows(), below); Q
//   is then clipped to [1e-5, 1 - 1e-5] and its columns normalised to sum
//   to one, and P is clipped to [1e-5, 1 - 1e-5];
// - the Q step weights each locus by the inverse of its binomial variance,
//   1 / (f (1 - f)) (bounded and normalised to mean one in R), so that the
//   loci are weighted roughly as in the likelihood;
// - the P step uses Q extrapolated along its last change (momentum 0.8);
// - iterations stop when the root mean square change in Q falls below tol.
//
// Not in ADAMIXTURE: the P step can weight the individuals (v, e.g. by
// their fraction of loci with data, gt_radmix(svd_weights = TRUE)), so that
// those with few data, whose rows of the SVD are noisier (and, without a
// correction, shrunk towards the mean), weigh less on the allele
// frequencies.
//
// Layout and linear algebra
// -------------------------
// As in the kernels, q is K x I and p is K x J, column-major, so the K
// values of an individual (or a locus), which are solved for together, are
// contiguous. The products with the factors are tall and skinny matrix
// products, computed with Armadillo, hence with R's BLAS (which
// radmix_svd_start() limits to one thread: BLAS threads gain nothing on
// these products, and compete with the OpenMP threads); the small bounded
// least squares problems, one per individual or locus, are solved in
// parallel with OpenMP. Each column is solved on its own, so the results do
// not depend on the number of threads. Most of the time goes into these
// small problems (about 90% on EUR_subset), hence the direct solution in
// solve_rows().

#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <vector>
#include "radmix_projections.h"

using namespace Rcpp;

// internal code of gt_radmix() (see the note on the namespace in
// radmix_geno_access.h)
namespace radmix {

// coordinate descent: maximum number of sweeps over the K coordinates, and
// tolerance on the largest change in a sweep
static const int CD_MAX_SWEEPS = 20;
static const double CD_TOL = 1e-7;
// the weight of the last change of Q in its extrapolation (ADAMIXTURE's
// momentum)
static const double ALS_MOMENTUM = 0.8;

// v clamped to [RADMIX_EPS, 1 - RADMIX_EPS] = [1e-5, 1 - 1e-5], the bounds
// of the estimates in the rest of gt_radmix()
static inline double als_clip(double v) {
  return std::min(std::max(v, RADMIX_EPS), 1.0 - RADMIX_EPS);
}

// The x in [0, 1]^K that minimises 0.5 x' A x - b' x, with A (K x K,
// column-major) symmetric and positive semi-definite, by cyclic coordinate
// descent starting from the value in x: each coordinate in turn is set to
// its exact minimiser given the others, clamped to [0, 1]. A coordinate
// with A_kk = 0 (a flat direction) keeps its value. The objective never
// increases, and the sweeps stop when no coordinate moves by CD_TOL or more,
// or after CD_MAX_SWEEPS sweeps. b and x have K values; x is overwritten.
static void box_cd(const double* A, const double* b, double* x, int K) {
  for (int s = 0; s < CD_MAX_SWEEPS; s++) {
    double change = 0.0;
    for (int k = 0; k < K; k++) {
      // column k of A, which is also row k
      const double* a = A + (size_t) K * k;
      if (!(a[k] > 0.0)) continue;
      // the gradient of the objective along x_k is (A x)_k - b_k, so
      // r = b_k - (A x)_k is minus the gradient, and the exact minimiser
      // along x_k is x_k + r / A_kk
      double r = b[k];
      for (int l = 0; l < K; l++) r -= a[l] * x[l];
      const double xk = std::min(std::max(x[k] + r / a[k], 0.0), 1.0);
      change = std::max(change, std::fabs(xk - x[k]));
      x[k] = xk;
    }
    if (change < CD_TOL) break;
  }
}

// Solve the bounded least squares problems of all the columns of xt (K x n),
// minimising 0.5 x' A x - b' x in [0, 1]^K for each column x of xt and the
// matching column b of bt (K x n); A is K x K. Each column of xt is a row of
// Q (individuals x K) or P (loci x K) in the user layout, hence the name.
// All the problems share A, so their unconstrained solutions A^-1 b are
// obtained at once, with a single matrix product; a solution within
// [0, 1]^K is also the solution of the bounded problem (the objective is
// convex), and is used as such (this saves about half of the time of the
// ALS on EUR_subset, where 80% of the loci have interior solutions near
// convergence). The other columns are solved by coordinate descent, from
// their current value. If A is ill-conditioned (reciprocal condition number
// at most 1e-8), its inverse would be inaccurate, so all the columns use
// coordinate descent (as they do if the inversion fails).
static void solve_rows(const arma::mat& A, const arma::mat& bt,
                       arma::mat& xt, int n_cores) {
  const int K = xt.n_rows;
  arma::mat a_inv;
  const bool direct = arma::rcond(A) > 1e-8 && arma::inv(a_inv, A);
  arma::mat x_direct;
  if (direct) x_direct = a_inv * bt;
#pragma omp parallel for num_threads(n_cores) schedule(static)
  for (arma::uword i = 0; i < xt.n_cols; i++) {
    double* x = xt.colptr(i);
    // use the unconstrained solution if it lies within [0, 1]^K
    bool inside = direct;
    if (direct) {
      const double* xd = x_direct.colptr(i);
      for (int k = 0; k < K; k++) inside = inside && xd[k] >= 0.0 &&
        xd[k] <= 1.0;
      if (inside) std::copy(xd, xd + K, x);
    }
    if (!inside) box_cd(A.memptr(), bt.colptr(i), x, K);
  }
}

// Clip the K proportions of one individual to [1e-5, 1 - 1e-5] and
// normalise them to sum to one (ADAMIXTURE's map_Q). This is not the
// Euclidean projection of project_q(), and can leave entries slightly below
// 1e-5 (see the end of radmix_als_cpp()).
static void map_q_col(double* q, int K) {
  double sum = 0.0;
  for (int k = 0; k < K; k++) {
    q[k] = als_clip(q[k]);
    sum += q[k];
  }
  for (int k = 0; k < K; k++) q[k] /= sum;
}

// Q step: for each individual i, the q_i in [0, 1]^K that minimises
//   sum_j w_j (pi_ji - sum_k p_jk q_ik)^2,
// i.e. 0.5 q' A q - b_i' q with A = P' W P and b_i = P' W Za ua_i, starting
// from (and overwriting) qt; then mapped onto the simplex (map_q_col()).
// pt is P' (K x J), za and ua the factors (J x R and I x R), w the weights
// of the loci (W = diag(w)), and qt is Q' (K x I).
static void q_step(const arma::mat& pt, const arma::mat& za,
                   const arma::mat& ua, const arma::vec& w, arma::mat& qt,
                   int n_cores) {
  const int K = qt.n_rows;
  // P' W, K x J
  const arma::mat wpt = pt.each_row() % w.t();
  const arma::mat A = wpt * pt.t();
  // b_i for all the individuals, K x I
  const arma::mat bt = (wpt * za) * ua.t();
  solve_rows(A, bt, qt, n_cores);
  for (arma::uword i = 0; i < qt.n_cols; i++) map_q_col(qt.colptr(i), K);
}

// P step: for each locus j, the p_j in [0, 1]^K that minimises
//   sum_i v_i (pi_ji - sum_k p_jk q_ik)^2,
// i.e. 0.5 p' A p - b_j' p with A = Q' V Q and b_j = Q' V Ua za_j
// (V = diag(v)), starting from (and overwriting) pt; then clipped to
// [1e-5, 1 - 1e-5]. qt is Q' (K x I), za and ua the factors (J x R and
// I x R), v the weights of the individuals (empty for none, i.e. all 1, as
// in ADAMIXTURE), and pt is P' (K x J).
static void p_step(const arma::mat& qt, const arma::mat& za,
                   const arma::mat& ua, const arma::vec& v, arma::mat& pt,
                   int n_cores) {
  if (v.n_elem == 0) {
    // (kept apart from the weighted case, whose products would round
    // differently, so that unweighted starts are those of earlier versions)
    const arma::mat A = qt * qt.t();
    // b_j for all the loci, K x J
    const arma::mat bt = (qt * ua) * za.t();
    solve_rows(A, bt, pt, n_cores);
  } else {
    // Q' V, K x I
    const arma::mat vqt = qt.each_row() % v.t();
    const arma::mat A = vqt * qt.t();
    const arma::mat bt = (vqt * ua) * za.t();
    solve_rows(A, bt, pt, n_cores);
  }
  pt.transform(als_clip);
}

// Element-wise weights (not in ADAMIXTURE; experimental): the rows of xt
// (K x n_r), i.e. the individuals of Q or the loci of P, are solved one by
// one, each minimising in [0, 1]^K
//   sum_c w_rc (pi_rc - x_r' y_c)^2,
// over the columns c of yt (K x n_c, P' for the Q step, Q' for the P
// step), where pi_rc = fr_r' fc_c is the frequency predicted by the SVD
// (frt: R x n_r and fct: R x n_c, the transposed factors) and
// w_rc = 1 / max(pi (1 - pi), 1e-3), with pi clipped to [1e-5, 1 - 1e-5],
// the inverse of the binomial variance of each genotype, as in the
// likelihood (instead of the variance of the locus, 1 / f (1 - f), of the
// Q step, and no weights in the P step). Each row has its own
// A_r = sum_c w_rc y_c y_c', so every pass computes I J values of pi and
// I J K (K + 1) / 2 products: about 1e11 operations on AADR-sized data,
// against 1e9 for the unweighted steps. The rows are taken in blocks of
// ELEM_BLOCK, so that each column of yt and fct is read once per block,
// and each row is solved directly (Cholesky) when its solution lies within
// the bounds, by coordinate descent from its current value otherwise.
static const arma::uword ELEM_BLOCK = 16;

// Solves A x = b (A: K x K symmetric, column-major) by Cholesky, into x;
// false if A is not positive definite or nearly singular (a pivot below
// 1e-10 times the largest diagonal element). work: K x K values.
static bool chol_solve_full(const double* A, const double* b, double* x,
                            arma::uword K, double* work) {
  double* L = work;
  double max_diag = 0.0;
  for (arma::uword k = 0; k < K; k++) max_diag = std::max(max_diag, A[k + K * k]);
  if (!(max_diag > 0)) return false;
  for (arma::uword k = 0; k < K; k++) {
    double d = A[k + K * k];
    for (arma::uword m = 0; m < k; m++) d -= L[k + K * m] * L[k + K * m];
    if (!(d > 1e-10 * max_diag)) return false;
    d = std::sqrt(d);
    L[k + K * k] = d;
    for (arma::uword i = k + 1; i < K; i++) {
      double v = A[i + K * k];
      for (arma::uword m = 0; m < k; m++) v -= L[i + K * m] * L[k + K * m];
      L[i + K * k] = v / d;
    }
  }
  for (arma::uword i = 0; i < K; i++) {
    double v = b[i];
    for (arma::uword m = 0; m < i; m++) v -= L[i + K * m] * x[m];
    x[i] = v / L[i + K * i];
  }
  for (arma::uword i = K; i-- > 0;) {
    double v = x[i];
    for (arma::uword m = i + 1; m < K; m++) v -= L[m + K * i] * x[m];
    x[i] = v / L[i + K * i];
  }
  return true;
}

static void solve_rows_elementwise(const arma::mat& frt, const arma::mat& fct,
                                   const arma::mat& yt, arma::mat& xt,
                                   bool model_weights, int n_cores) {
  const arma::uword K = xt.n_rows, R = frt.n_rows, n_r = xt.n_cols,
    n_c = yt.n_cols;
  const arma::uword n_blocks = (n_r + ELEM_BLOCK - 1) / ELEM_BLOCK;
#pragma omp parallel num_threads(n_cores)
{
  std::vector<double> acc_a(ELEM_BLOCK * K * K), acc_b(ELEM_BLOCK * K),
    work(K * K), xd(K);
#pragma omp for schedule(dynamic, 1)
  for (arma::uword blk = 0; blk < n_blocks; blk++) {
    const arma::uword r0 = blk * ELEM_BLOCK,
      nr = std::min(ELEM_BLOCK, n_r - r0);
    std::fill(acc_a.begin(), acc_a.end(), 0.0);
    std::fill(acc_b.begin(), acc_b.end(), 0.0);
    for (arma::uword c = 0; c < n_c; c++) {
      const double* fc = fct.colptr(c);
      const double* y = yt.colptr(c);
      for (arma::uword rr = 0; rr < nr; rr++) {
        const double* fr = frt.colptr(r0 + rr);
        double pi = 0.0;
        for (arma::uword m = 0; m < R; m++) pi += fr[m] * fc[m];
        // the weight from the frequency of the current fit, x_r' y_c
        // (iteratively reweighted), or from that of the SVD
        double pw = pi;
        if (model_weights) {
          const double* xr = xt.colptr(r0 + rr);
          pw = 0.0;
          for (arma::uword k = 0; k < K; k++) pw += xr[k] * y[k];
        }
        const double pc = als_clip(pw);
        const double wt = 1.0 / std::max(pc * (1.0 - pc), 1e-3);
        const double wp = wt * pi;
        double* a = &acc_a[K * K * rr];
        double* b = &acc_b[K * rr];
        // (the upper triangle of A, column by column)
        for (arma::uword l = 0; l < K; l++) {
          b[l] += wp * y[l];
          const double wy = wt * y[l];
          double* al = a + K * l;
          for (arma::uword k = 0; k <= l; k++) al[k] += wy * y[k];
        }
      }
    }
    for (arma::uword rr = 0; rr < nr; rr++) {
      double* a = &acc_a[K * K * rr];
      for (arma::uword l = 0; l < K; l++)
        for (arma::uword k = 0; k < l; k++) a[l + K * k] = a[k + K * l];
      const double* b = &acc_b[K * rr];
      double* x = xt.colptr(r0 + rr);
      bool inside = chol_solve_full(a, b, xd.data(), K, work.data());
      for (arma::uword k = 0; inside && k < K; k++)
        inside = xd[k] >= 0.0 && xd[k] <= 1.0;
      if (inside) {
        std::copy(xd.begin(), xd.end(), x);
      } else {
        box_cd(a, b, x, (int) K);
      }
    }
  }
}
}

}  // namespace radmix

using namespace radmix;

// ALS on the factors of a truncated SVD.
//
// za: loci x R, ua: individuals x R, so that Pi ~ za ua' (see above).
// w: the weight of each locus in the Q step.
// v: the weight of each individual in the P step, or an empty vector (the
//   default) for none.
// elementwise: 0 (the default) for none; 1 or 2 to weight each individual
//   and locus by the inverse of the binomial variance of its frequency,
//   in both steps (solve_rows_elementwise(); w and v are then not used):
//   1 that predicted by the SVD, 2 that of the current fit (iteratively
//   reweighted). Experimental.
// init_p: the starting allele frequencies (loci x K, the user layout),
//   clipped to [1e-5, 1 - 1e-5]; Q starts from its Q step, from 1 / K.
// max_iter, tol: maximum number of iterations, and threshold on the root
//   mean square change in Q between iterations.
// n_cores: number of OpenMP threads for the small bounded problems (the
//   results do not depend on it).
// Returns list(q = K x I, p = K x J, n_iter, converged), in the layout of
// the kernels (e.g. radmix_loglik_cpp()), with Q projected onto the
// feasible set of the fit and P within [1e-5, 1 - 1e-5].
// [[Rcpp::export]]
List radmix_als_cpp(NumericMatrix za, NumericMatrix ua, NumericVector w,
                    NumericMatrix init_p, int max_iter, double tol,
                    int n_cores,
                    NumericVector v = NumericVector::create(),
                    int elementwise = 0) {
  // the arguments are prepared in R (radmix_svd_start()); these checks only
  // guard against misuse from within the package
  const arma::uword J = za.nrow(), I = ua.nrow(), R = za.ncol(),
    K = init_p.ncol();
  if (ua.ncol() != (int) R || w.size() != (R_xlen_t) J ||
      init_p.nrow() != (int) J || K < 1 || I == 0 || J == 0 ||
      max_iter < 1 || n_cores < 1 ||
      (v.size() != 0 && v.size() != (R_xlen_t) I))
    stop("invalid arguments to radmix_als_cpp()");
  // views of the R matrices (no copies)
  const arma::mat Za(za.begin(), J, R, false, true);
  const arma::mat Ua(ua.begin(), I, R, false, true);
  const arma::vec W(w.begin(), J, false, true);
  const arma::vec Vw(v.begin(), v.size(), false, true);
  // the estimates, in the layout of the kernels
  arma::mat pt = arma::mat(init_p.begin(), J, K, false, true).t();
  pt.transform(als_clip);
  arma::mat qt(K, I);
  qt.fill(1.0 / K);
  // the factors transposed (R x J and R x I), for the element-wise steps
  arma::mat zat, uat;
  if (elementwise) {
    zat = Za.t();
    uat = Ua.t();
  }
  // the Q step and the P step, unweighted or element-wise
  auto do_q_step = [&](arma::mat& q) {
    if (elementwise) {
      solve_rows_elementwise(uat, zat, pt, q, elementwise == 2, n_cores);
      for (arma::uword i = 0; i < I; i++) map_q_col(q.colptr(i), K);
    } else {
      q_step(pt, Za, Ua, W, q, n_cores);
    }
  };
  auto do_p_step = [&](const arma::mat& q) {
    if (elementwise) {
      solve_rows_elementwise(zat, uat, q, pt, elementwise == 2, n_cores);
      pt.transform(als_clip);
    } else {
      p_step(q, Za, Ua, Vw, pt, n_cores);
    }
  };
  do_q_step(qt);
  // the previous Q (for the extrapolation), the extrapolated Q used in the
  // P step, and the new Q
  arma::mat q_prev = qt, q_use(K, I), q_new(K, I);
  bool converged = false;
  int iter = 0;
  for (iter = 1; iter <= max_iter; iter++) {
    if (iter == 1) {
      q_use = qt;
    } else {
      q_use = qt + ALS_MOMENTUM * (qt - q_prev);
      for (arma::uword i = 0; i < I; i++) map_q_col(q_use.colptr(i), K);
    }
    do_p_step(q_use);
    // the Q step starts from the current Q (not the extrapolated one)
    q_new = qt;
    do_q_step(q_new);
    const double rmse =
      std::sqrt(arma::accu(arma::square(q_new - qt)) / (double) (K * I));
    // q_prev <- qt, qt <- q_new (the old q_prev becomes a spare buffer)
    q_prev.swap(qt);
    qt.swap(q_new);
    // (a NaN rmse is never below tol, so such a fit runs to max_iter)
    if (rmse < tol) {
      converged = true;
      break;
    }
    checkUserInterrupt();
  }
  // without convergence, the loop has left iter at max_iter + 1
  if (iter > max_iter) iter = max_iter;
  // map_q_col() keeps each column of Q on the simplex, but its
  // normalisation can take entries slightly below 1e-5 (when clipping has
  // raised the sum above one), so Q is projected onto the feasible set of
  // the fit, as are starting values given by the user (radmix_check_init())
  for (arma::uword i = 0; i < I; i++) project_q(qt.colptr(i), K);
  return List::create(
    Named("q") = wrap(qt), Named("p") = wrap(pt), Named("n_iter") = iter,
    Named("converged") = converged);
}
