// evalAdmix correlation of residuals, corrected estimator (Garcia-Erill and
// Albrechtsen 2020; van Waaij et al. 2023), for called genotypes (diploid,
// pseudohaploid, or mixed diploid + pseudohaploid) and genotype likelihoods.
//
// Origin of the code
// ------------------
// Adapted from src/evaladmix.hpp of admixer
// (https://github.com/aalbrechtsen/admixer; Copyright (c) 2026 aalbrechtsen,
// distributed under the MIT licence, whose full text is in inst/COPYRIGHTS).
// Taken from admixer: the three-step corrected estimator (projecting out the
// column space of Q with missing entries mean-imputed inside the projection
// only; pairwise Pearson correlation of residuals over jointly observed sites
// with per-individual mean centering; subtraction of the model-implied
// residual correlation from C = (I - P_Q) D (I - P_Q)), the blockwise locus
// passes (B = 256), and the posterior expected genotype formulation for
// genotype likelihoods (evaladmix_gl).
//
// Changed in tidygenclust:
// - reads data through GenoView (supporting code256 FBM subsets,
//   pseudohaploid and mixed diploid + pseudohaploid individuals, streaming
//   prefetch, and gl_source genotype likelihoods);
// - scales pseudohaploid genotypes to the diploid expectation scale 2 * g so
//   that mixed diploid + pseudohaploid datasets share E[X_ij] = 2 h_ij while
//   retaining exact parity with admixer on all-pseudohaploid datasets;
// - uses RcppArmadillo for the small Q/P linear algebra and CRAN-safe OpenMP
//   row-strip parallelism (no openblas_set_num_threads() dependency), giving
//   bit-identical results across n_cores with ~24 N^2 bytes peak memory;
// - returns NA_REAL for pairs with zero denominator (e.g. sharing no observed
//   sites) in addition to the diagonal.

#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>
#include "radmix_geno_access.h"

using namespace Rcpp;
using namespace radmix;

namespace {

// Number of individuals read per call to gl_slice() (matches radmix_kernels
// and radmix_block_svd)
const size_t SLICE = 64;

// Number of loci processed per block (matches admixer's evaladmix.hpp)
const size_t BLOCK_LOCI = 256;

// Bounds on fitted allele frequency h_ij for genotype likelihoods (matching
// gt_radmix()'s feasible set)
const double GL_H_MIN = 1e-5;
const double GL_H_MAX = 1.0 - 1e-5;

// Compute the N x N corrected residual correlation matrix on a GenoView.
// Q is N x K; P_t (when non-empty) is K x M (the transpose of M x K P so
// locus blocks are contiguous columns).
NumericMatrix evaladmix_impl(const GenoView& geno, const arma::mat& Q_mat,
                             const arma::mat& P_t,
                             const std::vector<uint8_t>& is_hap,
                             bool has_hap, int n_cores) {
  const size_t N = geno.nrow();
  const size_t M = geno.ncol();
  const size_t K = Q_mat.n_cols;
  const bool is_gl = geno.is_gl();

  // Compute A = Q (Q'Q)^{-1} (N x K) via Armadillo; reject singular or
  // rank-deficient Q'Q (e.g. an empty or collinear ancestral cluster).
  arma::mat QtQ = Q_mat.t() * Q_mat;
  const double rc = arma::rcond(QtQ);
  arma::mat QtQ_inv;
  if (!std::isfinite(rc) || rc < 1e-12 ||
      !arma::solve(QtQ_inv, QtQ, arma::eye<arma::mat>(K, K))) {
    stop("Q'Q is singular or rank-deficient (e.g. an empty or collinear "
         "ancestral cluster).");
  }
  arma::mat A_mat = Q_mat * QtQ_inv;  // N x K

  const size_t B = std::min(BLOCK_LOCI, M);
  const bool streaming = geno.stream();
  const size_t chunk = streaming ? std::max(B, geno.chunk_loci()) : M;

  // Reusable block buffers: X_buf and H_buf are N x B column-major, so
  // column jj holds all N individuals contiguously (identical memory layout
  // to B x N row-major).
  arma::mat X_buf(N, B);
  arma::mat H_buf;
  if (is_gl || has_hap) {
    H_buf.set_size(N, B);
  }
  std::vector<uint8_t> O(B * N);

  // Fill X_buf[, 0..jn-1] and O[0..jn*N-1] for loci [j0, j0 + jn).
  // For genotype likelihoods, also fills H_buf[, 0..jn-1] with 2 * h_ij.
  auto fill_block = [&](size_t j0, size_t jn) {
    if (is_gl) {
      arma::mat H_view(H_buf.memptr(), N, jn, false, true);
      H_view = Q_mat * P_t.cols(j0, j0 + jn - 1);
#pragma omp parallel num_threads(n_cores)
      {
        double e1[SLICE], e2[SLICE], obs[SLICE];
#pragma omp for schedule(static)
        for (ptrdiff_t jj = 0; jj < (ptrdiff_t) jn; jj++) {
          const size_t j = j0 + (size_t) jj;
          double* xj = X_buf.colptr((size_t) jj);
          double* hj = H_buf.colptr((size_t) jj);
          uint8_t* oj = O.data() + (size_t) jj * N;
          for (size_t i0 = 0; i0 < N; i0 += SLICE) {
            const size_t ni = std::min(SLICE, N - i0);
            geno.gl_slice(i0, ni, j, e1, e2, obs);
            for (size_t ii = 0; ii < ni; ii++) {
              const size_t i = i0 + ii;
              const double h = std::min(std::max(hj[i], GL_H_MIN), GL_H_MAX);
              const double two_h = 2.0 * h;
              hj[i] = two_h;
              if (obs[ii] > 0.0) {
                const double a = 1.0 - h;
                const double w0 = a * a;
                const double w1 = 2.0 * e1[ii] * h * a;
                const double w2 = e2[ii] * h * h;
                const double denom = w0 + w1 + w2;
                xj[i] = denom > 0.0 ? (w1 + 2.0 * w2) / denom : two_h;
                oj[i] = 1;
              } else {
                // Unobserved GL entries take the model expectation 2h, which
                // lies in col(Q) and is projected out without imputation.
                xj[i] = two_h;
                oj[i] = 0;
              }
            }
          }
        }
      }
    } else if (has_hap) {
      // Pseudohaploids are scaled by 2 (0/2 dosage) so diploid and
      // pseudohaploid individuals share the expectation scale E[X_ij] = 2 h_ij.
#pragma omp parallel for num_threads(n_cores) schedule(static)
      for (ptrdiff_t jj = 0; jj < (ptrdiff_t) jn; jj++) {
        const size_t j = j0 + (size_t) jj;
        double* xj = X_buf.colptr((size_t) jj);
        uint8_t* oj = O.data() + (size_t) jj * N;
        for (size_t i = 0; i < N; i++) {
          double g;
          if (geno.get(i, j, g)) {
            xj[i] = is_hap[i] ? 2.0 * g : g;
            oj[i] = 1;
          } else {
            xj[i] = 0.0;
            oj[i] = 0;
          }
        }
      }
    } else {
      // Pure diploid genotypes: g in {0, 1, 2} directly.
#pragma omp parallel for num_threads(n_cores) schedule(static)
      for (ptrdiff_t jj = 0; jj < (ptrdiff_t) jn; jj++) {
        const size_t j = j0 + (size_t) jj;
        double* xj = X_buf.colptr((size_t) jj);
        uint8_t* oj = O.data() + (size_t) jj * N;
        for (size_t i = 0; i < N; i++) {
          double g;
          if (geno.get(i, j, g)) {
            xj[i] = g;
            oj[i] = 1;
          } else {
            xj[i] = 0.0;
            oj[i] = 0;
          }
        }
      }
    }
  };

  std::vector<double> mu(N, 0.0), dh(N, 0.0), mr(N, 0.0);
  std::vector<size_t> nobs(N, 0);

  // Project X_buf[, 0..jn-1] onto the orthogonal complement of col(Q):
  // R = X - Q (A' X), mean-imputing unobserved entries first when impute is
  // true (called genotypes).
  auto project_block = [&](size_t jn, bool impute) {
    if (impute) {
#pragma omp parallel for num_threads(n_cores) schedule(static)
      for (ptrdiff_t jj = 0; jj < (ptrdiff_t) jn; jj++) {
        double* xj = X_buf.colptr((size_t) jj);
        const uint8_t* oj = O.data() + (size_t) jj * N;
        for (size_t i = 0; i < N; i++) {
          if (!oj[i]) xj[i] = mu[i];
        }
      }
    }
    arma::mat X_view(X_buf.memptr(), N, jn, false, true);
    arma::mat Z = A_mat.t() * X_view;  // K x jn
    X_view -= Q_mat * Z;               // N x jn
  };

  // Helper to prefetch the next streaming chunk as a pass advances.
  auto advance_prefetch = [&](size_t j0, size_t& next_pf) {
    if (streaming && j0 + chunk >= next_pf && next_pf < M) {
      const size_t pf1 = std::min(M, next_pf + chunk);
      geno.prefetch(next_pf, pf1);
      next_pf = pf1;
    }
  };

  // Pass 1:
  // - For GLs (impute = false): compute D_i, nobs[i], and mean residual mr[i]
  //   in a single pass since projection does not depend on mu[i].
  // - For genotypes (impute = true): compute mu[i], D_i, nobs[i] in Pass 1,
  //   then mr[i] in Pass 2.
  if (is_gl) {
    if (streaming) geno.prefetch(0, std::min(M, chunk));
    size_t next_pf = chunk;
    for (size_t j0 = 0; j0 < M; j0 += B) {
      Rcpp::checkUserInterrupt();
      advance_prefetch(j0, next_pf);
      const size_t jn = std::min(B, M - j0);
      fill_block(j0, jn);
      const double* X_ptr = X_buf.memptr();
      const double* H_ptr = H_buf.memptr();
      // Accumulate D_i and nobs[i] in fixed locus order per individual so the
      // result is bit-identical across n_cores.
#pragma omp parallel for num_threads(n_cores) schedule(static)
      for (ptrdiff_t ii = 0; ii < (ptrdiff_t) N; ii++) {
        const size_t i = (size_t) ii;
        double d_acc = dh[i];
        size_t n_acc = nobs[i];
        for (size_t jj = 0; jj < jn; jj++) {
          const size_t idx = jj * N + i;
          if (O[idx]) {
            const double diff = X_ptr[idx] - H_ptr[idx];
            d_acc += diff * diff;
            n_acc++;
          }
        }
        dh[i] = d_acc;
        nobs[i] = n_acc;
      }
      project_block(jn, false);
#pragma omp parallel for num_threads(n_cores) schedule(static)
      for (ptrdiff_t ii = 0; ii < (ptrdiff_t) N; ii++) {
        const size_t i = (size_t) ii;
        double m_acc = mr[i];
        for (size_t jj = 0; jj < jn; jj++) {
          const size_t idx = jj * N + i;
          if (O[idx]) m_acc += X_ptr[idx];
        }
        mr[i] = m_acc;
      }
    }
    for (size_t i = 0; i < N; i++) {
      if (nobs[i] > 0) {
        dh[i] /= (double) nobs[i];
        mr[i] /= (double) nobs[i];
      }
    }
  } else {
    // Genotypes Pass 1: individual mean mu[i], nobs[i], and model variance D_i.
    if (streaming) geno.prefetch(0, std::min(M, chunk));
    size_t next_pf = chunk;
    for (size_t j0 = 0; j0 < M; j0 += B) {
      Rcpp::checkUserInterrupt();
      advance_prefetch(j0, next_pf);
      const size_t jn = std::min(B, M - j0);
      fill_block(j0, jn);
      if (has_hap) {
        arma::mat H_view(H_buf.memptr(), N, jn, false, true);
        H_view = Q_mat * P_t.cols(j0, j0 + jn - 1);
      }
      const double* X_ptr = X_buf.memptr();
      const double* H_ptr = has_hap ? H_buf.memptr() : nullptr;
#pragma omp parallel for num_threads(n_cores) schedule(static)
      for (ptrdiff_t ii = 0; ii < (ptrdiff_t) N; ii++) {
        const size_t i = (size_t) ii;
        double u_acc = mu[i];
        double d_acc = dh[i];
        size_t n_acc = nobs[i];
        if (has_hap && is_hap[i]) {
          for (size_t jj = 0; jj < jn; jj++) {
            const size_t idx = jj * N + i;
            if (O[idx]) {
              const double x = X_ptr[idx];
              const double diff = x - 2.0 * H_ptr[idx];
              u_acc += x;
              d_acc += diff * diff;
              n_acc++;
            }
          }
        } else {
          for (size_t jj = 0; jj < jn; jj++) {
            const size_t idx = jj * N + i;
            if (O[idx]) {
              const double x = X_ptr[idx];
              u_acc += x;
              d_acc += x * (2.0 - x);
              n_acc++;
            }
          }
        }
        mu[i] = u_acc;
        dh[i] = d_acc;
        nobs[i] = n_acc;
      }
    }
    for (size_t i = 0; i < N; i++) {
      if (nobs[i] > 0) {
        mu[i] /= (double) nobs[i];
        dh[i] /= (double) nobs[i];
      }
    }

    // Genotypes Pass 2: mean residual per individual over its observed sites.
    if (streaming) geno.prefetch(0, std::min(M, chunk));
    next_pf = chunk;
    for (size_t j0 = 0; j0 < M; j0 += B) {
      Rcpp::checkUserInterrupt();
      advance_prefetch(j0, next_pf);
      const size_t jn = std::min(B, M - j0);
      fill_block(j0, jn);
      project_block(jn, true);
      const double* R_ptr = X_buf.memptr();
#pragma omp parallel for num_threads(n_cores) schedule(static)
      for (ptrdiff_t ii = 0; ii < (ptrdiff_t) N; ii++) {
        const size_t i = (size_t) ii;
        double m_acc = mr[i];
        for (size_t jj = 0; jj < jn; jj++) {
          const size_t idx = jj * N + i;
          if (O[idx]) m_acc += R_ptr[idx];
        }
        mr[i] = m_acc;
      }
    }
    for (size_t i = 0; i < N; i++) {
      if (nobs[i] > 0) mr[i] /= (double) nobs[i];
    }
  }

  // Final data pass: accumulate num[i, l] = sum_j a_ij a_lj (upper triangle
  // l > i) and den[i, l] = sum_j a_ij^2 m_lj (all l), where
  // a_ij = m_ij * (r_ij - mr_i).
  std::vector<double> num(N * N, 0.0), den(N * N, 0.0);
  std::vector<double> Asq(B * N), Mk(B * N);

  if (streaming) geno.prefetch(0, std::min(M, chunk));
  size_t next_pf = chunk;
  for (size_t j0 = 0; j0 < M; j0 += B) {
    Rcpp::checkUserInterrupt();
    advance_prefetch(j0, next_pf);
    const size_t jn = std::min(B, M - j0);
    fill_block(j0, jn);
    project_block(jn, !is_gl);

    // Center observed residuals and populate Asq and Mk (jn x N row-major,
    // matching X_buf's layout).
#pragma omp parallel for num_threads(n_cores) schedule(static)
    for (ptrdiff_t jj = 0; jj < (ptrdiff_t) jn; jj++) {
      double* rj = X_buf.colptr((size_t) jj);
      double* aj = Asq.data() + (size_t) jj * N;
      double* mj = Mk.data() + (size_t) jj * N;
      const uint8_t* oj = O.data() + (size_t) jj * N;
      for (size_t i = 0; i < N; i++) {
        if (oj[i]) {
          const double a = rj[i] - mr[i];
          rj[i] = a;
          aj[i] = a * a;
          mj[i] = 1.0;
        } else {
          rj[i] = 0.0;
          aj[i] = 0.0;
          mj[i] = 0.0;
        }
      }
    }

    // Parallelize across disjoint rows i of num and den so each thread writes
    // exclusively to its own rows (zero extra N x N memory) and accumulates in
    // fixed locus order jj = 0..jn-1 (strictly bit-identical across n_cores).
    const double* R_ptr = X_buf.memptr();
    const double* A_ptr = Asq.data();
    const double* M_ptr = Mk.data();
#pragma omp parallel for num_threads(n_cores) schedule(static, 16)
    for (ptrdiff_t ii = 0; ii < (ptrdiff_t) N; ii++) {
      const size_t i = (size_t) ii;
      double* num_i = num.data() + i * N;
      double* den_i = den.data() + i * N;
      for (size_t jj = 0; jj < jn; jj++) {
        const size_t off = jj * N;
        const double ri = R_ptr[off + i];
        if (ri == 0.0) continue;
        const double ai = A_ptr[off + i];
        const double* rj = R_ptr + off;
        const double* mj = M_ptr + off;
#if defined(_OPENMP) && _OPENMP >= 201307
#pragma omp simd
#endif
        for (size_t l = i + 1; l < N; l++) {
          num_i[l] += ri * rj[l];
        }
#if defined(_OPENMP) && _OPENMP >= 201307
#pragma omp simd
#endif
        for (size_t l = 0; l < N; l++) {
          den_i[l] += ai * mj[l];
        }
      }
    }
  }

  // Model-implied covariance C = (I - P_Q) D (I - P_Q)
  //                            = D - D P_Q - P_Q D + A (Q' D A) Q',
  // where P_Q = A Q'. We evaluate entries of C on the fly from row-major
  // copies of Q, A, and AS = A (Q' D A) to avoid extra N x N allocations.
  arma::mat DA = A_mat;
  for (size_t i = 0; i < N; i++) {
    const double di = dh[i];
    for (size_t k = 0; k < K; k++) {
      DA(i, k) *= di;
    }
  }
  arma::mat S = Q_mat.t() * DA;  // K x K
  arma::mat AS = A_mat * S;      // N x K

  std::vector<double> Q_row(N * K), A_row(N * K), AS_row(N * K);
  for (size_t i = 0; i < N; i++) {
    for (size_t k = 0; k < K; k++) {
      Q_row[i * K + k] = Q_mat(i, k);
      A_row[i * K + k] = A_mat(i, k);
      AS_row[i * K + k] = AS(i, k);
    }
  }

  std::vector<double> c_diag(N);
  for (size_t i = 0; i < N; i++) {
    double pq_ii = 0.0, asq_ii = 0.0;
    const double* qi = Q_row.data() + i * K;
    const double* ai = A_row.data() + i * K;
    const double* asi = AS_row.data() + i * K;
    for (size_t k = 0; k < K; k++) {
      pq_ii += ai[k] * qi[k];
      asq_ii += asi[k] * qi[k];
    }
    c_diag[i] = dh[i] - 2.0 * dh[i] * pq_ii + asq_ii;
  }

  // Assemble symmetric N x N output matrix (NA on diagonal and whenever the
  // empirical denominator is non-positive, e.g. pairs sharing 0 observed loci).
  NumericMatrix cor(N, N);
  double* cor_ptr = cor.begin();
#pragma omp parallel for num_threads(n_cores) schedule(static, 16)
  for (ptrdiff_t ii = 0; ii < (ptrdiff_t) N; ii++) {
    const size_t i = (size_t) ii;
    cor_ptr[i * N + i] = NA_REAL;
    const double* ai = A_row.data() + i * K;
    const double* asi = AS_row.data() + i * K;
    const double di = dh[i];
    const double cii = c_diag[i];
    for (size_t l = i + 1; l < N; l++) {
      const double den_il = den[i * N + l];
      const double den_li = den[l * N + i];
      double val = NA_REAL;
      if (den_il > 0.0 && den_li > 0.0) {
        const double dd = std::sqrt(den_il * den_li);
        if (dd > 0.0) {
          const double b = num[i * N + l] / dd;
          const double* ql = Q_row.data() + l * K;
          double pq_il = 0.0, asq_il = 0.0;
          for (size_t k = 0; k < K; k++) {
            pq_il += ai[k] * ql[k];
            asq_il += asi[k] * ql[k];
          }
          const double c_il = -(di + dh[l]) * pq_il + asq_il;
          const double cll = c_diag[l];
          const double c_prod = cii * cll;
          const double c = (cii > 0.0 && cll > 0.0 && c_prod > 0.0)
                             ? c_il / std::sqrt(c_prod)
                             : 0.0;
          val = b - c;
        }
      }
      cor_ptr[l * N + i] = val;
      cor_ptr[i * N + l] = val;
    }
  }

  return cor;
}

}  // namespace

// Corrected evalAdmix correlation of residuals for genotypes (diploid,
// pseudohaploid, or mixed) and genotype likelihoods.
// data: prepared by gt_radmix_data() (and radmix_stream_mode()).
// q: N x K numeric matrix of ancestry proportions.
// p: optional M x K numeric matrix of alternate-allele (or allele2)
//    frequencies; required for genotype likelihoods and pseudohaploid data.
// n_cores: number of OpenMP threads (>= 1).
// [[Rcpp::export]]
NumericMatrix radmix_evaladmix_cpp(List data, NumericMatrix q,
                                   Nullable<NumericMatrix> p = R_NilValue,
                                   int n_cores = 1) {
  const GenoView geno(data);
  if (geno.cv_masked()) {
    stop("gt_evaladmix() does not take a cross-validation mask.");
  }
  const size_t N = geno.nrow();
  const size_t M = geno.ncol();
  if (N == 0 || M == 0) {
    stop("There must be at least one individual and one locus.");
  }
  const size_t K = (size_t) q.ncol();
  if (K < 1) {
    stop("'q' must have at least one column.");
  }
  if ((size_t) q.nrow() != N) {
    stop("'q' must have one row per individual (%d), not %d.",
         (int) N, q.nrow());
  }
  if (n_cores < 1) {
    stop("'n_cores' must be at least 1.");
  }

  const bool is_gl = geno.is_gl();
  std::vector<uint8_t> is_hap(N, 0);
  bool has_hap = false;
  if (!is_gl) {
    for (size_t i = 0; i < N; i++) {
      if (geno.n_trials(i) != 2.0) {
        is_hap[i] = 1;
        has_hap = true;
      }
    }
  }

  const bool needs_p = is_gl || has_hap;
  arma::mat P_t;
  if (needs_p) {
    if (p.isNull()) {
      stop("'p' is required for genotype likelihoods and pseudohaploid data.");
    }
    NumericMatrix pm(p.get());
    if ((size_t) pm.nrow() != M || (size_t) pm.ncol() != K) {
      stop("'p' must have dimensions %d x %d, not %d x %d.",
           (int) M, (int) K, pm.nrow(), pm.ncol());
    }
    arma::mat P_view(pm.begin(), M, K, false);
    P_t = P_view.t();
  }

  arma::mat Q_mat(q.begin(), N, K, false);
  return evaladmix_impl(geno, Q_mat, P_t, is_hap, has_hap, n_cores);
}
