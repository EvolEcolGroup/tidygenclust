// The randomised SVD of gt_radmix(init = "svd_block"), and of
// init = "svd" for genotype likelihoods (R/radmix_svd.R,
// radmix_block_svd_factors()): the products of the standardised dosages
// with blocks of vectors, computed by passes over the data of a view, for
// genotypes and genotype likelihoods alike. Only the dosage of an
// individual at a locus differs (slice_x() below).
//
// Genotypes: the observed allele count on the diploid scale, d = 2 g / n_i
// (g out of n_i trials: 2 for a diploid, 1 for a pseudohaploid, so that a
// pseudohaploid counts as a homozygote, as in tidypopgen's PCAs), and the
// frequency f_j of the alternate allele is that of the observed alleles,
// sum g / sum n_i (one allele per pseudohaploid):
//   X_ij = (d_ij - 2 f_j) / sqrt(2 f_j (1 - f_j)).
// A missing genotype has X_ij = 0, i.e. it is imputed with the mean on the
// fly, so that missing genotypes need no imputation, and no relationship
// matrix is computed (unlike gt_pca(), which compares each pair of
// individuals over the loci genotyped in both, and cannot do so for pairs
// without any).
//
// Genotype likelihoods: the genotypes are not observed, so the SVD is that
// of their standardised posterior dosages under Hardy-Weinberg proportions
// with the allele frequency of each locus, as in the first step of PCAngsd
// (Meisner and Albrechtsen 2018):
//   X_ij = (E[g_ij | D_ij, f_j] - 2 f_j) / sqrt(2 f_j (1 - f_j)),
// where g_ij is the number of copies of allele2, f_j its frequency at locus
// j, estimated from the likelihoods by EM (emMAF, Kim et al. 2011), and
// E[g | D, f] = (w1 + 2 w2) / (w0 + w1 + w2) with w0 = (1 - f)^2,
// w1 = 2 e1 f (1 - f) and w2 = e2 f^2 (the expected count g of slice_gl()
// in radmix_kernels.cpp, with qp = f). An individual without data at a
// locus has X_ij = 0 (its dosage is the prior mean 2 f_j), as a missing
// genotype imputed with the mean.
//
// X is never stored: the randomised SVD in R only needs its products with
// blocks of vectors, X B and X' B, each computed by one pass over the
// genotypes, or over the likelihoods of the source (decoded slice by
// slice, as in the kernels).
//
// Imputing with the mean shrinks the rows of the SVD of the individuals
// with few data towards 0 (by about their fraction of loci with data, as
// a simple projection), so radmix_svd_lsq_cpp() refits each of them by
// least squares on the loci at which it has data (as smartpca's
// lsqproject), and counts those loci (gt_radmix(svd_scores); "plink"
// only counts them).
// Every output value is summed by one thread in a fixed order, so the
// results do not depend on the number of threads. Like the kernels, the
// passes run in OpenMP threads and never call R.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>
#include "radmix_geno_access.h"

using namespace Rcpp;
using namespace radmix;

namespace {

// the slices of individuals read from the source at once (as the kernels)
const size_t SLICE = 64;

// E[g | D, x]: the expected number of copies of allele2 given the
// likelihoods (1, e1, e2) and a frequency x of allele2
inline double gl_dosage(double e1, double e2, double x) {
  const double y = 1.0 - x;
  const double w0 = y * y, w1 = 2.0 * e1 * x * y, w2 = e2 * x * x;
  return (w1 + 2.0 * w2) / (w0 + w1 + w2);
}

// the standard deviation of the genotypes of a locus under Hardy-Weinberg
// proportions, 1 for a monomorphic locus (whose standardised dosages are
// then 0)
inline double dosage_scale(double f) {
  const double s = std::sqrt(2.0 * f * (1.0 - f));
  return s > 0 ? s : 1.0;
}

// the likelihoods of all the individuals at locus j, slice by slice
inline void read_locus(const GenoView& geno, size_t j, double* e1,
                       double* e2, double* obs) {
  const size_t I = geno.nrow();
  for (size_t i0 = 0; i0 < I; i0 += SLICE) {
    const size_t ni = std::min(SLICE, I - i0);
    geno.gl_slice(i0, ni, j, e1 + i0, e2 + i0, obs + i0);
  }
}

// Checks, with an R error, that a view has no cross-validation mask and
// that n_cores is at least 1 (on the main thread, before any pass)
void check_svd_view(const GenoView& geno, int n_cores) {
  if (geno.cv_masked())
    stop("The SVD start does not take a cross-validation mask.");
  if (n_cores < 1) stop("'n_cores' must be at least 1.");
}

// The standardised dosages X_ij (see the top of the file) of individuals
// i0 to i0 + ni - 1 at locus j into x[0..ni), 0 for those without data;
// fj is the frequency of the locus and s its scale (dosage_scale()). e1,
// e2 and obs are buffers of ni values, for genotype likelihoods.
inline void slice_x(const GenoView& geno, size_t i0, size_t ni, size_t j,
                    double fj, double s, double* e1, double* e2,
                    double* obs, double* x) {
  if (geno.is_gl()) {
    geno.gl_slice(i0, ni, j, e1, e2, obs);
    for (size_t ii = 0; ii < ni; ii++)
      x[ii] = obs[ii] > 0 ? (gl_dosage(e1[ii], e2[ii], fj) - 2.0 * fj) / s
                          : 0.0;
  } else {
    for (size_t ii = 0; ii < ni; ii++) {
      double g;
      x[ii] = geno.get(i0 + ii, j, g)
                ? (2.0 * g / geno.n_trials(i0 + ii) - 2.0 * fj) / s
                : 0.0;
    }
  }
}

// As slice_x(), and also sets obs[ii] to 1 for the individuals with data
// at locus j and to 0 for the others (gl_slice() sets it for genotype
// likelihoods). Kept apart from slice_x(), so that the products keep their
// own loop.
inline void slice_x_obs(const GenoView& geno, size_t i0, size_t ni,
                        size_t j, double fj, double s, double* e1,
                        double* e2, double* obs, double* x) {
  if (geno.is_gl()) {
    slice_x(geno, i0, ni, j, fj, s, e1, e2, obs, x);
    return;
  }
  for (size_t ii = 0; ii < ni; ii++) {
    double g;
    if (geno.get(i0 + ii, j, g)) {
      obs[ii] = 1.0;
      x[ii] = (2.0 * g / geno.n_trials(i0 + ii) - 2.0 * fj) / s;
    } else {
      obs[ii] = 0.0;
      x[ii] = 0.0;
    }
  }
}

// Whether individuals i0 to i0 + ni - 1 have data at locus j: obs[ii] = 1
// or 0, as slice_x_obs(), without computing their dosages
inline void slice_obs(const GenoView& geno, size_t i0, size_t ni, size_t j,
                      double* e1, double* e2, double* obs) {
  if (geno.is_gl()) {
    geno.gl_slice(i0, ni, j, e1, e2, obs);
    return;
  }
  for (size_t ii = 0; ii < ni; ii++) {
    double g;
    obs[ii] = geno.get(i0 + ii, j, g) ? 1.0 : 0.0;
  }
}

// The position of element (k, l), k <= l, of a symmetric r x r matrix
// stored as its upper triangle, column by column
inline size_t packed(size_t k, size_t l) {
  return l * (l + 1) / 2 + k;
}

// Solves G u = b for u by the Cholesky decomposition G = L L', with G
// symmetric (r x r, packed as above), b and u of r values, and work a
// buffer of r * r values (L, column-major). Returns false, leaving u
// undefined, if G is not positive definite or nearly singular (a pivot
// below 1e-12 times the largest diagonal element).
bool chol_solve(const double* g, const double* b, double* u, size_t r,
                double* work) {
  double* L = work;
  double max_diag = 0.0;
  for (size_t l = 0; l < r; l++) {
    for (size_t k = 0; k <= l; k++)
      L[k + r * l] = L[l + r * k] = g[packed(k, l)];
    max_diag = std::max(max_diag, L[l + r * l]);
  }
  if (!(max_diag > 0)) return false;
  // the lower triangle of L, column by column
  for (size_t k = 0; k < r; k++) {
    double d = L[k + r * k];
    for (size_t m = 0; m < k; m++) d -= L[k + r * m] * L[k + r * m];
    if (!(d > 1e-12 * max_diag)) return false;
    d = std::sqrt(d);
    L[k + r * k] = d;
    for (size_t i = k + 1; i < r; i++) {
      double v = L[i + r * k];
      for (size_t m = 0; m < k; m++) v -= L[i + r * m] * L[k + r * m];
      L[i + r * k] = v / d;
    }
  }
  // L y = b, then L' u = y (y is stored in u)
  for (size_t i = 0; i < r; i++) {
    double v = b[i];
    for (size_t m = 0; m < i; m++) v -= L[i + r * m] * u[m];
    u[i] = v / L[i + r * i];
  }
  for (size_t i = r; i-- > 0;) {
    double v = u[i];
    for (size_t m = i + 1; m < r; m++) v -= L[m + r * i] * u[m];
    u[i] = v / L[i + r * i];
  }
  return true;
}

}  // namespace

// The frequency of the alternate allele (of allele2, for genotype
// likelihoods) at each locus. Genotypes: the frequency of the observed
// alleles, sum g / sum n_i (one allele per pseudohaploid). Genotype
// likelihoods: estimated by EM (emMAF): starting from 0.25, x is replaced
// by the mean of E[g | D, x] / 2 over the individuals with data, until it
// changes by less than tol (or after max_iter steps). A locus without data
// gets 0.5.
// [[Rcpp::export]]
NumericVector radmix_dosage_freq_cpp(List data, int n_cores,
                                     double tol = 1e-6, int max_iter = 100) {
  const GenoView geno(data);
  check_svd_view(geno, n_cores);
  const size_t I = geno.nrow(), J = geno.ncol();
  NumericVector f(J);
  double* fp = f.begin();
  if (!geno.is_gl()) {
    // genotypes: one locus per iteration, its alleles counted over the
    // individuals genotyped there
#pragma omp parallel for num_threads(n_cores) schedule(dynamic, 64)
    for (ptrdiff_t jj = 0; jj < (ptrdiff_t) J; jj++) {
      const size_t j = jj;
      double sum_g = 0.0, sum_n = 0.0;
      for (size_t i = 0; i < I; i++) {
        double g;
        if (geno.get(i, j, g)) {
          sum_g += g;
          sum_n += geno.n_trials(i);
        }
      }
      fp[j] = sum_n > 0 ? sum_g / sum_n : 0.5;
    }
    return f;
  }
  // genotype likelihoods: one locus per iteration, whose likelihoods (for
  // all the individuals, in buffers of each thread) are decoded once and
  // then used by every EM step
#pragma omp parallel num_threads(n_cores)
{
  std::vector<double> e1(I), e2(I), obs(I);
#pragma omp for schedule(dynamic, 64)
  for (ptrdiff_t jj = 0; jj < (ptrdiff_t) J; jj++) {
    const size_t j = jj;
    read_locus(geno, j, e1.data(), e2.data(), obs.data());
    // the number of individuals with data at the locus
    double n = 0.0;
    for (size_t i = 0; i < I; i++) n += obs[i];
    if (!(n > 0)) {
      fp[j] = 0.5;
      continue;
    }
    // EM from x = 0.25: x <- sum E[g | D, x] / (2 n)
    double x = 0.25;
    for (int it = 0; it < max_iter; it++) {
      double s = 0.0;
      for (size_t i = 0; i < I; i++)
        s += obs[i] * gl_dosage(e1[i], e2[i], x);
      const double x_new = s / (2.0 * n);
      const bool done = std::fabs(x_new - x) < tol;
      x = x_new;
      if (done) break;
    }
    fp[j] = x;
  }
}
  return f;
}

// The product of the standardised dosages X (individuals x loci, see the
// top of the file) with b: X b (b: loci x l, result: individuals x l) or,
// with transpose, X' b (b: individuals x l, result: loci x l). f is the
// frequency of each locus (radmix_dosage_freq_cpp()).
// [[Rcpp::export]]
NumericMatrix radmix_dosage_prod_cpp(List data, NumericVector f,
                                     NumericMatrix b, bool transpose,
                                     int n_cores) {
  const GenoView geno(data);
  check_svd_view(geno, n_cores);
  const size_t I = geno.nrow(), J = geno.ncol(), L = b.ncol();
  if ((size_t) f.size() != J)
    stop("'f' must have one value per locus.");
  if ((size_t) b.nrow() != (transpose ? I : J))
    stop("'b' must have one row per %s.",
         transpose ? "individual" : "locus");
  const double* fp = f.begin();
  NumericMatrix out(transpose ? J : I, L);
  double* op = out.begin();
  if (!transpose) {
    // X b: one task per slice of individuals, which accumulates the rows of
    // its individuals over all the loci; b is transposed first (l x J), so
    // that the l values of a locus are contiguous
    std::vector<double> bt(L * J);
    for (size_t j = 0; j < J; j++)
      for (size_t c = 0; c < L; c++) bt[c + L * j] = b(j, c);
    const ptrdiff_t n_slices = (ptrdiff_t) ((I + SLICE - 1) / SLICE);
#pragma omp parallel num_threads(n_cores)
{
    std::vector<double> e1(SLICE), e2(SLICE), obs(SLICE), x(SLICE),
      acc(SLICE * L);
#pragma omp for schedule(dynamic, 1)
    for (ptrdiff_t sl = 0; sl < n_slices; sl++) {
      const size_t i0 = sl * SLICE, ni = std::min(SLICE, I - i0);
      std::fill(acc.begin(), acc.end(), 0.0);
      for (size_t j = 0; j < J; j++) {
        const double fj = fp[j], s = dosage_scale(fj);
        slice_x(geno, i0, ni, j, fj, s, e1.data(), e2.data(), obs.data(),
                x.data());
        const double* bj = &bt[L * j];
        for (size_t ii = 0; ii < ni; ii++) {
          // (no data: x = 0, nothing to add); x is copied to a local, so
          // that the compiler need not reload it after each store to acc
          // (it cannot tell that x and acc do not overlap): reading x[ii]
          // in the inner loop made X b 20% slower
          const double xi = x[ii];
          if (xi == 0.0) continue;
          double* a = &acc[L * ii];
          for (size_t c = 0; c < L; c++) a[c] += xi * bj[c];
        }
      }
      for (size_t ii = 0; ii < ni; ii++)
        for (size_t c = 0; c < L; c++)
          op[(i0 + ii) + I * c] = acc[L * ii + c];
    }
}
  } else {
    // X' b: one task per locus, which computes the dosages of all the
    // individuals at the locus (slice by slice, into x), then the inner
    // product of x with each column of b
    const double* bp = b.begin();
#pragma omp parallel num_threads(n_cores)
{
    std::vector<double> e1(SLICE), e2(SLICE), obs(SLICE), x(I);
#pragma omp for schedule(dynamic, 64)
    for (ptrdiff_t jj = 0; jj < (ptrdiff_t) J; jj++) {
      const size_t j = jj;
      const double fj = fp[j], s = dosage_scale(fj);
      for (size_t i0 = 0; i0 < I; i0 += SLICE) {
        const size_t ni = std::min(SLICE, I - i0);
        slice_x(geno, i0, ni, j, fj, s, e1.data(), e2.data(), obs.data(),
                x.data() + i0);
      }
      for (size_t c = 0; c < L; c++) {
        const double* bc = bp + I * c;
        double sum = 0.0;
        for (size_t i = 0; i < I; i++) sum += x[i] * bc[i];
        op[j + J * c] = sum;
      }
    }
}
  }
  return out;
}

// The least squares scores of the individuals on the loadings a of the
// SVD of the standardised dosages X (loci x r: X ~ U a', i.e.
// a = W D in radmix_block_svd_factors()), each individual fitted on the
// loci at which it has data:
//   u_i = argmin_u sum_{j with data} (X_ij - a_j' u)^2 = G_i^-1 a' x_i,
//   G_i = sum_{j with data} a_j a_j',  a' x_i = sum_j a_j X_ij
// (X_ij = 0 without data), as the least squares projection of smartpca
// (lsqproject) and of tidypopgen's predict_gt_pca(). With complete data,
// u_i is the row of U given by the SVD (to the precision of the
// randomised SVD); with missing data, it is not shrunk towards 0. For
// genotype likelihoods, the loci with data are those with reads (the
// posterior dosages of an individual of low depth remain shrunk towards
// the mean at the others).
//
// f: the frequency of each locus (radmix_dosage_freq_cpp()).
// Returns list(n_obs, u): the number of loci at which each individual has
// data, and the scores (individuals x r), NaN for the individuals with r
// loci or fewer, or whose G_i is singular. With r = 0, it only counts the
// loci (one pass, without the dosages).
//
// One task per slice of individuals: it counts their loci with data (a
// first pass over the loci of the slice, without the dosages), then
// accumulates G_i and a' x_i over all the loci (a second pass), for each
// individual the rank-one terms a_j a_j' of whichever set is smaller, the
// loci with data or those without (then G_i = sum_j a_j a_j' - the sum over
// the latter), so that individuals with complete or nearly complete data
// cost little.
// The sums of each individual are in the order of the loci, so the results
// do not depend on the number of threads.
// [[Rcpp::export]]
List radmix_svd_lsq_cpp(List data, NumericVector f, NumericMatrix a,
                        int n_cores) {
  const GenoView geno(data);
  check_svd_view(geno, n_cores);
  const size_t I = geno.nrow(), J = geno.ncol(), R = a.ncol();
  if ((size_t) f.size() != J)
    stop("'f' must have one value per locus.");
  if ((size_t) a.nrow() != J)
    stop("'a' must have one row per locus.");
  const size_t P = R * (R + 1) / 2;
  const double* fp = f.begin();
  // a transposed (r x J), so that the r loadings of a locus are contiguous,
  // and the sum of a_j a_j' over all the loci (packed)
  std::vector<double> at(R * J), g_all(P, 0.0);
  for (size_t j = 0; j < J; j++) {
    for (size_t c = 0; c < R; c++) at[c + R * j] = a(j, c);
    // (a pointer, not &at[R * j]: at is empty when r = 0)
    const double* aj = at.data() + R * j;
    for (size_t l = 0; l < R; l++)
      for (size_t k = 0; k <= l; k++) g_all[packed(k, l)] += aj[k] * aj[l];
  }
  NumericVector n_obs(I);
  NumericMatrix u(I, R);
  std::fill(u.begin(), u.end(), R_NaN);
  double* np = n_obs.begin();
  double* up = u.begin();
  const ptrdiff_t n_slices = (ptrdiff_t) ((I + SLICE - 1) / SLICE);
#pragma omp parallel num_threads(n_cores)
{
  // the buffers of each thread: e1, e2, obs and x, the likelihoods, data
  // indicators and dosages of the slice at one locus (as slice_x_obs());
  // for each individual of the slice, cnt its number of loci with data,
  // use_missing whether it sums the terms of its loci without data, acc
  // that sum (packed: G_i itself, or what is subtracted from g_all to give
  // G_i) and ax its a' x_i; outer, a_j a_j' (packed); work and sol, the
  // Cholesky factor and the solution u_i
  std::vector<double> e1(SLICE), e2(SLICE), obs(SLICE), x(SLICE),
    cnt(SLICE), acc(SLICE * P), ax(SLICE * R), outer(P), work(R * R),
    sol(R);
  std::vector<char> use_missing(SLICE);
#pragma omp for schedule(dynamic, 1)
  for (ptrdiff_t sl = 0; sl < n_slices; sl++) {
    const size_t i0 = sl * SLICE, ni = std::min(SLICE, I - i0);
    // the loci with data of each individual
    std::fill(cnt.begin(), cnt.end(), 0.0);
    for (size_t j = 0; j < J; j++) {
      slice_obs(geno, i0, ni, j, e1.data(), e2.data(), obs.data());
      for (size_t ii = 0; ii < ni; ii++) cnt[ii] += obs[ii];
    }
    for (size_t ii = 0; ii < ni; ii++) np[i0 + ii] = cnt[ii];
    if (R == 0) continue;
    // sum the terms of the loci without data if they are fewer
    for (size_t ii = 0; ii < ni; ii++)
      use_missing[ii] = cnt[ii] > (double) J - cnt[ii];
    std::fill(acc.begin(), acc.end(), 0.0);
    std::fill(ax.begin(), ax.end(), 0.0);
    for (size_t j = 0; j < J; j++) {
      const double fj = fp[j], s = dosage_scale(fj);
      slice_x_obs(geno, i0, ni, j, fj, s, e1.data(), e2.data(), obs.data(),
                  x.data());
      const double* aj = at.data() + R * j;
      // a_j a_j', computed when an individual of the slice first needs it
      bool outer_done = false;
      for (size_t ii = 0; ii < ni; ii++) {
        // (x copied to a local, as in radmix_dosage_prod_cpp())
        const double xi = x[ii];
        if (xi != 0.0) {
          double* b = &ax[R * ii];
          for (size_t c = 0; c < R; c++) b[c] += xi * aj[c];
        }
        // a term of the loci with data, or of those without
        if ((obs[ii] > 0) == (bool) use_missing[ii]) continue;
        if (!outer_done) {
          for (size_t l = 0; l < R; l++)
            for (size_t k = 0; k <= l; k++)
              outer[packed(k, l)] = aj[k] * aj[l];
          outer_done = true;
        }
        double* g = &acc[P * ii];
        for (size_t q = 0; q < P; q++) g[q] += outer[q];
      }
    }
    // u_i = G_i^-1 a' x_i
    for (size_t ii = 0; ii < ni; ii++) {
      double* g = &acc[P * ii];
      if (use_missing[ii])
        for (size_t q = 0; q < P; q++) g[q] = g_all[q] - g[q];
      if (!(cnt[ii] > (double) R) ||
          !chol_solve(g, &ax[R * ii], sol.data(), R, work.data()))
        continue;
      for (size_t c = 0; c < R; c++) up[(i0 + ii) + I * c] = sol[c];
    }
  }
}
  return List::create(Named("n_obs") = n_obs, Named("u") = u);
}
