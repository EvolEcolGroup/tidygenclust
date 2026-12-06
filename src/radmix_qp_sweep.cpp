#include "radmix_qp_sweep.h"
#include <algorithm>
#include <cmath>
#include <cstddef>

namespace radmix {

// Build an AVX2 + FMA clone alongside the baseline version on x86-64 Linux
// with GCC >= 12 (matching radmix_kernels.cpp). Both P-cores and E-cores on
// hybrid x86-64 CPUs support x86-64-v3; defining RADMIX_NO_MULTIVERSION
// builds only the baseline version.
#if defined(__GNUC__) && !defined(__clang__) && __GNUC__ >= 12 && \
    defined(__x86_64__) && defined(__linux__) && \
    !defined(RADMIX_NO_MULTIVERSION)
#define RADMIX_QP_MULTIVERSION \
  __attribute__((target_clones("arch=x86-64-v3", "default")))
#else
#define RADMIX_QP_MULTIVERSION
#endif

// Force helpers called from the multiversioned entry point inline so that
// the AVX2 clone executes AVX2 + FMA instructions throughout rather than
// calling out to baseline code.
#if defined(__GNUC__)
#define RADMIX_QP_INLINE inline __attribute__((always_inline))
#else
#define RADMIX_QP_INLINE inline
#endif

// Round a leading dimension up to a multiple of 4 doubles (32 bytes, one
// AVX2 ymm register) so that column loops have no scalar tail.
static RADMIX_QP_INLINE int pad4(int n) { return (n + 3) & ~3; }

// Stack fast-path threshold: for K <= 30, n = K + 2 <= 32, so the padded
// tableau / Cholesky factor fits in 32 * 32 doubles (8 KiB) on the stack
// with guaranteed 32-byte alignment. Larger K uses the preallocated buffers
// in QPWork with zero heap allocations inside the solver.
static constexpr int QP_STACK_MAX_K = 30;
static constexpr int QP_STACK_LD = 32;

QPWork::QPWork(int K)
  : tab(static_cast<size_t>(pad4(K + 2)) * pad4(K + 2)),
    diag(K + 2),
    swept(K + 2),
    tmp(pad4(K + 2)),
    invd(K),
    fidx(K),
    bidx(K),
    state(K),
    flip_f(K),
    flip_b(K),
    delta(K),
    hshift(static_cast<size_t>(K) * K) {}

// Sweep (or inverse sweep) the upper triangle of the symmetric n x n matrix
// a (column-major with padded leading dimension ld) on diagonal k. Only
// entries a[j + i * ld] with 0 <= j <= i < n are maintained; entries
// i < j < (i + 4) & ~3 are zero-padded scratch so the inner AVX2 loop runs
// cleanly over 4-double chunks with no scalar tail.
//
// In the symmetric tableau, sweeping row/column k replaces:
//   a[j, i] <- a[j, i] - (tmp[i] / a[k, k]) * tmp[j]   for 0 <= j <= i < n
// where tmp holds row/column k before the sweep, with tmp[k] = -1 (forward
// sweep) or +1 (inverse sweep) and row/column k zeroed beforehand.
static RADMIX_QP_INLINE void sweep_upper(double* __restrict a, int n, int ld,
                                         int k, double* __restrict tmp,
                                         bool inverse) {
  const double p = 1.0 / a[k + k * ld];
  double* __restrict colk = a + k * ld;
  for (int j = 0; j <= k; j++) {
    tmp[j] = colk[j];
    colk[j] = 0.0;
  }
  for (int i = k + 1; i < n; i++) {
    tmp[i] = a[k + i * ld];
    a[k + i * ld] = 0.0;
  }
  for (int i = n; i < ld; i++) tmp[i] = 0.0;
  tmp[k] = inverse ? 1.0 : -1.0;
  for (int i = 0; i < n; i++) {
    const double pv = p * tmp[i];
    double* __restrict col = a + i * ld;
    const int lim = (i + 4) & ~3;
#pragma omp simd
    for (int j = 0; j < lim; j++) col[j] -= pv * tmp[j];
  }
}

// Build the upper triangle of the Jennrich-Sampson tableau with padded
// leading dimension ld:
//   box     (n = K + 1): [ H,       grad ]
//   simplex (n = K + 2): [ H + mu,  1,  grad;  ..., 0, 1 - sum(par) ]
// where mu = max(0, trace(H)) / K^2 makes H + mu 11' positive definite on
// the simplex constraint hyperplane even when H is singular along 1.
static RADMIX_QP_INLINE int create_tableau_upper(const double* __restrict H,
                                                 const double* __restrict grad,
                                                 const double* __restrict par,
                                                 int K, bool simplex,
                                                 double* __restrict tab,
                                                 int& ld) {
  const int n = simplex ? K + 2 : K + 1;
  ld = pad4(n);
  const int last = n - 1;
  for (int i = 0; i < n; i++) {
    double* __restrict col = tab + i * ld;
    const int lim = (i + 4) & ~3;
    for (int j = 0; j < lim; j++) col[j] = 0.0;
  }
  for (int i = 0; i < K; i++) {
    double* __restrict col = tab + i * ld;
    const double* __restrict hcol = H + i * K;
    for (int j = 0; j <= i; j++) col[j] = hcol[j];
  }
  double* __restrict col_last = tab + last * ld;
  for (int j = 0; j < K; j++) col_last[j] = grad[j];
  if (!simplex) return n;
  double trace = 0.0;
  for (int i = 0; i < K; i++) trace += H[i + i * K];
  const double mu = std::max(0.0, trace) / (static_cast<double>(K) * K);
  for (int i = 0; i < K; i++) {
    double* __restrict col = tab + i * ld;
    for (int j = 0; j <= i; j++) col[j] += mu;
  }
  double* __restrict col_c = tab + K * ld;
  for (int j = 0; j < K; j++) col_c[j] = 1.0;
  col_c[K] = 0.0;
  double sum_par = 0.0;
  for (int i = 0; i < K; i++) sum_par += par[i];
  col_last[K] = 1.0 - sum_par;
  col_last[last] = 0.0;
  return n;
}

// Block Principal Pivoting (BPP) Cholesky solver for box QP (simplex == false):
//   minimize 0.5 * d' H d - grad' d   subject to  0 <= par + d <= 1.
//
// Starts from a 1D active-set prediction at the box bounds (a coordinate
// already near 0 or 1 is predicted bound only when the 1D gradient evaluated
// at that bound still points outside [0, 1]), solves the free-variable
// principal system H_FF d_F = g_F - H_FB d_B by lower-triangular Cholesky
// (with cached 1 / L_kk so forward/back solves use zero divisions), and flips
// all violating free and bound variables in one block step. If the violation
// count stalls for two steps, switches to Murty's single-index pivot
// (largest violating index) to break cycles.
//
// Returns 1 on exact [0, 1]^K KKT convergence, -1 if H_FF fails the positive-
// definiteness pivot check (or produces non-finite values), or 0 if the pivot
// budget is exhausted. In the latter two cases the caller falls back to the
// sweep solver (which also handles singular/indefinite H and ridge shifts).
static RADMIX_QP_INLINE int qp_box_bpp(const double* __restrict H,
                                       const double* __restrict grad,
                                       const double* __restrict par,
                                       int K,
                                       double* __restrict delta,
                                       QPWork& work,
                                       int& bpp_passes) {
  const double pmin = 0.0, pmax = 1.0;
  const double small = 1e-5, tol = 1e-8;
  for (int i = 0; i < K; i++) {
    if (!(H[i + i * K] > 0.0)) return -1;
  }

  signed char state_stack[QP_STACK_LD];
  signed char flip_f_stack[QP_STACK_LD], flip_b_stack[QP_STACK_LD];
  int fidx_stack[QP_STACK_LD], bidx_stack[QP_STACK_LD];
  const bool use_stack = K <= QP_STACK_MAX_K;
  signed char* __restrict st = use_stack ? state_stack : work.state.data();
  signed char* __restrict ff = use_stack ? flip_f_stack : work.flip_f.data();
  signed char* __restrict fb = use_stack ? flip_b_stack : work.flip_b.data();
  int* __restrict fidx = use_stack ? fidx_stack : work.fidx.data();
  int* __restrict bidx = use_stack ? bidx_stack : work.bidx.data();

  alignas(32) double L_stack[QP_STACK_LD * QP_STACK_LD];
  alignas(32) double rhs_stack[QP_STACK_LD];
  alignas(32) double dorig_stack[QP_STACK_LD];
  alignas(32) double invd_stack[QP_STACK_LD];

  // Initial active-set prediction: st[i] = 0 (free), -1 (at 0), +1 (at 1).
  for (int i = 0; i < K; i++) {
    const double pi = par[i], gi = grad[i], hii = H[i + i * K];
    if (pi <= pmin + small && gi + hii * pi <= 0.0) {
      st[i] = -1;
      delta[i] = pmin - pi;
    } else if (pi >= pmax - small && gi - hii * (pmax - pi) >= 0.0) {
      st[i] = 1;
      delta[i] = pmax - pi;
    } else {
      st[i] = 0;
      delta[i] = 0.0;
    }
  }

  int best_nflip = K + 1;
  int stall_count = 0;
  const int max_bpp = 12;

  for (int attempt = 1; attempt <= max_bpp; attempt++) {
    bpp_passes = attempt;
    int nf = 0, nb = 0;
    for (int i = 0; i < K; i++) {
      if (st[i] == 0) fidx[nf++] = i;
      else bidx[nb++] = i;
    }

    if (nf > 0) {
      const int ld_f = pad4(nf);
      double* __restrict L = use_stack ? L_stack : work.tab.data();
      double* __restrict rhs = use_stack ? rhs_stack : work.tmp.data();
      double* __restrict dorig = use_stack ? dorig_stack : work.diag.data();
      double* __restrict invd = use_stack ? invd_stack : work.invd.data();

      for (int j = 0; j < nf; j++) {
        const int fj = fidx[j];
        const double* __restrict hcol = H + fj * K;
        dorig[j] = hcol[fj];
        double* __restrict lj = L + j * ld_f;
        for (int i = j; i < nf; i++) lj[i] = hcol[fidx[i]];
        for (int i = nf; i < ld_f; i++) lj[i] = 0.0;
        double r = grad[fj];
        for (int m = 0; m < nb; m++) {
          const int bm = bidx[m];
          r -= hcol[bm] * delta[bm];
        }
        rhs[j] = r;
      }

      // Outer-product Cholesky: L * L' = H_FF (lower triangle, column-major).
      for (int k = 0; k < nf; k++) {
        double* __restrict lk = L + k * ld_f;
        const double piv = lk[k];
        if (!(piv >= dorig[k] * tol)) return -1;
        const double lkk = std::sqrt(piv);
        const double inv = 1.0 / lkk;
        lk[k] = lkk;
        invd[k] = inv;
        for (int i = k + 1; i < nf; i++) lk[i] *= inv;
        for (int j = k + 1; j < nf; j++) {
          const double ljk = lk[j];
          double* __restrict lj = L + j * ld_f;
#pragma omp simd
          for (int i = j; i < ld_f; i++) lj[i] -= ljk * lk[i];
        }
      }

      // Forward solve L * y = rhs (no divisions).
      for (int k = 0; k < nf; k++) {
        const double* __restrict lk = L + k * ld_f;
        const double yk = rhs[k] * invd[k];
        rhs[k] = yk;
        for (int i = k + 1; i < nf; i++) rhs[i] -= lk[i] * yk;
      }
      // Back solve L' * x = y (no divisions).
      for (int k = nf - 1; k >= 0; k--) {
        const double* __restrict lk = L + k * ld_f;
        double s = rhs[k];
        for (int i = k + 1; i < nf; i++) s -= lk[i] * rhs[i];
        rhs[k] = s * invd[k];
      }

      for (int a = 0; a < nf; a++) delta[fidx[a]] = rhs[a];
    }

    // Check KKT reduced gradients on bound variables and feasibility on free
    // variables simultaneously before mutating delta/state.
    int n_flip = 0;
    int last_viol_idx = -1;
    signed char last_viol_newst = 0;

    for (int m = 0; m < nb; m++) {
      const int b = bidx[m];
      const double* __restrict hb = H + b * K;
      double gn = grad[b];
#pragma omp simd reduction(-:gn)
      for (int k = 0; k < K; k++) gn -= hb[k] * delta[k];
      if (!std::isfinite(gn)) return -1;
      if ((st[b] < 0 && gn > 0.0) || (st[b] > 0 && gn < 0.0)) {
        fb[m] = 1;
        n_flip++;
        if (b > last_viol_idx) {
          last_viol_idx = b;
          last_viol_newst = 0;
        }
      } else {
        fb[m] = 0;
      }
    }

    for (int a = 0; a < nf; a++) {
      const int fa = fidx[a];
      const double est = par[fa] + delta[fa];
      if (est < pmin) {
        ff[a] = -1;
        n_flip++;
        if (fa > last_viol_idx) {
          last_viol_idx = fa;
          last_viol_newst = -1;
        }
      } else if (est > pmax) {
        ff[a] = 1;
        n_flip++;
        if (fa > last_viol_idx) {
          last_viol_idx = fa;
          last_viol_newst = 1;
        }
      } else if (!(est >= pmin)) {
        return -1;  // NaN guard
      } else {
        ff[a] = 0;
      }
    }

    if (n_flip == 0) return 1;

    if (n_flip < best_nflip) {
      best_nflip = n_flip;
      stall_count = 0;
    } else {
      stall_count++;
    }

    if (stall_count >= 2) {
      // Murty single-index rule: flip only the largest violating index.
      st[last_viol_idx] = last_viol_newst;
      if (last_viol_newst < 0) delta[last_viol_idx] = pmin - par[last_viol_idx];
      else if (last_viol_newst > 0) delta[last_viol_idx] = pmax - par[last_viol_idx];
      else delta[last_viol_idx] = 0.0;
    } else {
      for (int a = 0; a < nf; a++) {
        if (ff[a] != 0) {
          const int fa = fidx[a];
          st[fa] = ff[a];
          delta[fa] = (ff[a] < 0) ? (pmin - par[fa]) : (pmax - par[fa]);
        }
      }
      for (int m = 0; m < nb; m++) {
        if (fb[m]) {
          const int b = bidx[m];
          st[b] = 0;
          delta[b] = 0.0;
        }
      }
    }
  }
  return 0;
}

RADMIX_QP_MULTIVERSION
static int qp_solve_column_impl(const double* __restrict H,
                                const double* __restrict grad,
                                const double* __restrict par,
                                int K, bool simplex,
                                double* __restrict delta, QPWork& work) {
  const double pmin = 0.0, pmax = 1.0;
  const double small = 1e-5, tol = 1e-8;
  work.passes = 0;

  if (!simplex) {
    int cpasses = 0;
    if (qp_box_bpp(H, grad, par, K, delta, work, cpasses) > 0) {
      work.passes = cpasses;
      return cpasses;
    }
  }

  // Jennrich-Sampson active-set sweep solver on the upper-triangle tableau
  // (used for simplex problems and as fallback for box problems).
  const int p = K, c = simplex ? 1 : 0;
  int ld = 0;
  alignas(32) double tab_stack[QP_STACK_LD * QP_STACK_LD];
  alignas(32) double tmp_stack[QP_STACK_LD];
  double* __restrict tab = (K <= QP_STACK_MAX_K) ? tab_stack : work.tab.data();
  double* __restrict tmp = (K <= QP_STACK_MAX_K) ? tmp_stack : work.tmp.data();
  const int n = create_tableau_upper(H, grad, par, K, simplex, tab, ld);
  const int last = n - 1;
  double* __restrict d = work.diag.data();
  char* __restrict swept = work.swept.data();

  for (int i = 0; i < K; i++) delta[i] = 0.0;
  for (int i = 0; i < n; i++) d[i] = tab[i + i * ld];
  for (int i = 0; i < p; i++) {
    if (d[i] <= 0.0 || tab[i + i * ld] < d[i] * tol) return 0;
    sweep_upper(tab, n, ld, i, tmp, false);
  }
  for (int i = 0; i < p; i++) swept[i] = 1;
  for (int i = p; i < p + c; i++) {
    if (tab[i + i * ld] >= 0.0) return 0;
    sweep_upper(tab, n, ld, i, tmp, false);
  }

  double* __restrict col_last = tab + last * ld;
  int freed = -1;
  for (int iteration = 1; iteration <= 1000; iteration++) {
    work.passes = iteration;
    const int freed_last_pass = freed;
    freed = -1;
    // Step length a in [0, 1] to the nearest bound; compare with a * ui
    // before dividing so interior variables avoid scalar divisions.
    double a = 1.0;
    for (int i = 0; i < p; i++) {
      if (!swept[i]) continue;
      const double ui = col_last[i];
      if (ui > 1e-10) {
        const double ai = pmax - par[i] - delta[i];
        if (ai < a * ui) a = ai / ui;
      } else if (ui < -1e-10) {
        const double ai = pmin - par[i] - delta[i];
        if (ai > a * ui) a = ai / ui;
      }
    }
    if (a != 0.0) {
      const double oma = 1.0 - a;
      for (int i = 0; i < p; i++) {
        if (!swept[i]) continue;
        const double ui = col_last[i];
        delta[i] += a * ui;
        col_last[i] = oma * ui;
      }
    }
    bool cycle = false;
    for (int i = 0; i < p; i++) {
      if (!swept[i]) continue;
      const double est = par[i] + delta[i];
      const bool critical = pmin >= est - small || pmax <= est + small;
      if (critical && std::fabs(tab[i + i * ld]) > 1e-10) {
        if (i == freed_last_pass && a == 0.0) return 0;
        sweep_upper(tab, n, ld, i, tmp, true);
        swept[i] = 0;
        cycle = true;
        break;
      }
    }
    if (cycle) continue;
    for (int i = 0; i < p; i++) {
      if (swept[i]) continue;
      const double ui = col_last[i];
      const double est = par[i] + delta[i];
      const bool violation = (ui > 0.0 && pmin >= est - small) ||
        (ui < 0.0 && pmax <= est + small);
      if (violation && std::fabs(tab[i + i * ld]) > 1e-10) {
        sweep_upper(tab, n, ld, i, tmp, false);
        swept[i] = 1;
        freed = i;
        cycle = true;
        break;
      }
    }
    if (cycle) continue;
    return iteration;
  }
  return 0;
}

int qp_solve_column(const double* H, const double* grad, const double* par,
                    int K, bool simplex, double* delta, QPWork& work) {
  return qp_solve_column_impl(H, grad, par, K, simplex, delta, work);
}

int qp_solve_column_ridge(const double* H, const double* grad,
                          const double* par, int K, bool simplex,
                          double* delta, QPWork& work, bool* shifted) {
  if (shifted != nullptr) *shifted = false;
  int iter = qp_solve_column(H, grad, par, K, simplex, delta, work);
  if (work.passes > 0) return iter;
  double m = 0.0;
  for (int k = 0; k < K; k++) m += H[k + k * K];
  m /= K;
  if (!(m > 0.0)) return iter;
  double* Hs = work.hshift.data();
  for (double tau : {1e-6, 1e-4, 1e-2}) {
    std::copy(H, H + static_cast<size_t>(K) * K, Hs);
    for (int k = 0; k < K; k++) Hs[k + k * K] += tau * m;
    iter = qp_solve_column(Hs, grad, par, K, simplex, delta, work);
    if (work.passes > 0) {
      if (shifted != nullptr) *shifted = true;
      return iter;
    }
  }
  return iter;
}

}  // namespace radmix
