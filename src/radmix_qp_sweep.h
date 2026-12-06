#ifndef RADMIX_QP_SWEEP_H
#define RADMIX_QP_SWEEP_H

// The quadratic program of the Newton step of one column of q or p:
//
// For one column (an individual for q, a locus for p) with current value
// par (K values), gradient of the log-likelihood grad (K values) and negative
// Hessian H (K x K, column-major, symmetric positive semi-definite), find
//   delta = argmin 0.5 delta' H delta - grad' delta
// subject to 0 <= par + delta <= 1 and, if simplex is true (a column of q),
//   sum(delta) == 1 - sum(par).
// The objective is minus the second-order Taylor expansion of the
// log-likelihood around par, so without the constraints its minimiser is the
// Newton step H^-1 grad; the constraints keep the column a valid set of
// ancestry proportions (simplex) or allele frequencies (box).
//
// Box problems (columns of p, simplex == false) are solved first by Block
// Principal Pivoting (Portugal, Judice & Vicente 1994) using a Cholesky
// factorisation of the free-variable principal submatrix, with a Murty
// single-index anti-cycling rule. Simplex problems (columns of q) and any
// box problem whose free submatrix is not numerically positive definite or
// does not settle within the BPP pivot budget fall back to an active-set
// solver based on the symmetric upper-triangle sweep operator (Lange,
// "Numerical Analysis for Statisticians"); see radmix_qp_sweep.cpp.
//
// Called, through qp_solve_column_ridge(), by newton_column()
// (radmix_kernels.cpp) for every column of q and p, inside parallel
// regions: nothing here calls R, and all the state lives in the caller's
// QPWork. (radmix_qp_solve_cpp(), in radmix_exports.cpp, calls both
// functions from R for the tests.)

#include <vector>

namespace radmix {

// Scratch memory for qp_solve_column(), sized for the larger problem (a
// column of q), so that one object serves both blocks without allocations
// inside the solver for any K. For K <= 30 the hot arrays live on the
// stack (32-byte aligned for AVX2) and these buffers are only used as
// fallback for larger K or shared state. It is overwritten on every call,
// so each thread needs its own.
struct QPWork {
  // padded upper-triangle tableau (or Cholesky factor L for K > 30),
  // column-major with leading dimension pad4(n)
  std::vector<double> tab;
  // diagonal of the tableau before any sweep (or H_FF diagonal in BPP)
  std::vector<double> diag;
  // swept[k] != 0: parameter k is free (its row and column have been swept,
  // and it moves with the Newton step); 0: it is held on a bound
  std::vector<char> swept;
  // saved pivot column of a sweep (or BPP rhs vector for K > 30), pad4(n)
  std::vector<double> tmp;
  // reciprocal Cholesky diagonal 1 / L_{kk} (K entries, used when K > 30)
  std::vector<double> invd;
  // active-set index and state buffers for BPP (K entries each, K > 30)
  std::vector<int> fidx;
  std::vector<int> bidx;
  std::vector<signed char> state;
  std::vector<signed char> flip_f;
  std::vector<signed char> flip_b;
  // the step of the column being updated (K entries), used by
  // newton_column()
  std::vector<double> delta;
  // the number of passes of the active-set loop (or BPP Cholesky pivots) in
  // the last call, 0 if the initial sweeps failed (used by the tests; unlike
  // the return value of qp_solve_column(), it is also set when the loop
  // stops early)
  int passes = 0;
  // the shifted Hessian of qp_solve_column_ridge() (K x K)
  std::vector<double> hshift;
  // allocate the scratch for problems with K parameters
  explicit QPWork(int K);
};

// Solve the problem described above: H (K x K), grad and par (K values) are
// read only, delta (K values) receives the step, and work must have been
// built for at least K parameters.
// Returns the number of iterations of the active-set / BPP loop, or 0 if the
// initial sweeps fail (the tableau not numerically positive definite, i.e.
// H for p, or H + mu 11' for q, see radmix_qp_sweep.cpp: delta = 0), if the
// active set cycles at a vertex of the simplex (delta is then the
// solution), or if the loop does not settle within 1000 iterations (delta is
// then as far as it got, usually the solution). The kernels therefore use
// delta whatever the return value.
int qp_solve_column(const double* H, const double* grad, const double* par,
                    int K, bool simplex, double* delta, QPWork& work);

// The same, but when the initial sweeps fail (H, or the tableau of q, not
// numerically positive definite, typically a nearly singular H when a
// cluster is almost empty at a large K), the problem is solved again with
// H + tau m I, where m is the mean of the diagonal of H, for tau = 1e-6,
// 1e-4 and 1e-2 in turn (a Levenberg-Marquardt shift): the first that
// succeeds gives a shorter step in the poorly determined directions,
// rather than no step at all. A zero or negative mean diagonal still gives
// delta = 0. Sets *shifted (if not null) to whether a shift was needed.
int qp_solve_column_ridge(const double* H, const double* grad,
                          const double* par, int K, bool simplex,
                          double* delta, QPWork& work,
                          bool* shifted = nullptr);

}  // namespace radmix

#endif
