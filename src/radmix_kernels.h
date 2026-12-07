#ifndef RADMIX_KERNELS_H
#define RADMIX_KERNELS_H

// The passes over the genotypes of gt_radmix() (radmix_kernels.cpp).
//
// The model
// ---------
// For individual i and locus j, the genotype g_ij (the number of copies of
// the alternate allele) is binomial,
//   g_ij ~ Binomial(n_i, qp_ij),   qp_ij = sum_k q_ki p_kj,
// where n_i is the number of allele copies (2 for diploids, 1 for
// pseudohaploids), q_ki the proportion of the genome of individual i that
// comes from ancestral population k, and p_kj the frequency of the
// alternate allele at locus j in population k. The log-likelihood, over the
// observed genotypes and without the binomial coefficients (which do not
// depend on q or p), is
//   L(q, p) = sum_ij g_ij log(qp_ij) + (n_i - g_ij) log(1 - qp_ij).
// Each column of q lies on the simplex (q_ki >= 0, sum_k q_ki = 1), and each
// p_kj in [0, 1]. Given p, L is a sum of one term per individual, and given
// q, one term per locus, so the passes work one column at a time: Q-side
// passes sum over the loci of each individual, P-side passes over the
// individuals of each locus.
//
// With genotype likelihoods (the model of NGSadmix, Skotte et al. 2013;
// given by another package, see radmix_geno_access.h), the genotypes are
// not observed: p_kj is the frequency of allele2 (often the minor allele),
// and the log-likelihood is
//   L(q, p) = sum_ij log sum_g P(data_ij | g) P(g | qp_ij),
// with P(g | x) = (1 - x)^2, 2 x (1 - x), x^2 for 0, 1, 2 copies of
// allele2, and the likelihoods P(data_ij | g) normalised to sum to 1.
// The passes then use the expected allele counts given the data (see
// slice_gl() in radmix_kernels.cpp): the gradients are those of L, the
// Hessians those of the expected log-likelihood of the genotypes (positive
// semi-definite, as above), and the EM step is that of NGSadmix. With the
// option gl_curvature = "observed" of the data (see GenoView), the
// Hessians are instead those of L, with the curvature of each term floored
// at zero (see slice_coef()).
//
// Conventions
// -----------
// q is K x I (column i holds the K ancestry proportions of individual i) and
// p is K x J (column j holds the K allele frequencies of locus j), both
// column-major, so the K values updated together are contiguous. Hessians
// are K x K per column (K x K x I or K x K x J), and are the NEGATIVE
// second derivatives of L (positive semi-definite).
//
// Fixed individuals
// -----------------
// In a supervised analysis, the ancestry proportions of the reference
// individuals are known and kept fixed. The Q-side passes (em() and
// update_q()) then take a mask, fixed (I values, fixed[i] != 0 for an
// individual whose column of q is fixed), and copy the columns of those
// individuals into their output instead of updating them. They also skip
// the work that only serves those columns: their quadratic programs, and
// their sums over the loci wherever the block structure allows (see
// q_side()). The P-side passes use every individual, fixed or not. Without
// a mask (fixed = NULL, the default), every column is updated.
//
// Common arguments:
//   geno     the genotypes (I individuals x J loci), see radmix_geno_access.h
//   q, p     the current estimates (K x I and K x J), read only
//   K        the number of ancestral populations
//   n_cores  the number of OpenMP threads (results are identical for any)
// Outputs are allocated by the caller, with the sizes given below, and are
// overwritten; they must not overlap q or p. Nothing is checked here: the
// callers (the R wrappers in radmix_exports.cpp and the fitting loop in
// radmix_fit.cpp) check the dimensions, and require I, J >= 1. None of these
// functions calls R, and their results do not depend on the number of
// threads.

#include <cstddef>
#include "radmix_geno_access.h"

namespace radmix {

// The log-likelihood L(q, p) (-Inf if a genotype is impossible under q and
// p, i.e. qp of exactly 0 with g > 0, or of exactly 1 with g < n_i; always
// finite with genotype likelihoods).
double loglik(const GenoView& geno, const double* q, const double* p, int K,
              int n_cores);

// One EM step, updating both blocks from the same (q, p): q_new (K x I) and
// p_new (K x J). The result is not projected: each column of q_new is on
// the simplex, but p_new can be exactly 0 or 1 (see em()). If fixed is not
// NULL, the individuals i with fixed[i] != 0 keep their column of q (see
// "Fixed individuals" above).
void em(const GenoView& geno, const double* q, const double* p, int K,
        double* q_new, double* p_new, int n_cores,
        const unsigned char* fixed = nullptr);

// The gradient (K x I) and negative Hessian (K x K x I) of L with respect to
// each column of q. (Only for the tests and data-raw/radmix/profile_eur.R,
// through radmix_grad_q_cpp(): the fit uses them inside update_q(), without
// storing them.)
void grad_q(const GenoView& geno, const double* q, const double* p, int K,
            double* grad, double* hess, int n_cores);

// The gradient (K x J) and negative Hessian (K x K x J) of L with respect to
// each column of p. (Only for the tests and data-raw/radmix/profile_eur.R,
// through radmix_grad_p_cpp().)
void grad_p(const GenoView& geno, const double* q, const double* p, int K,
            double* grad, double* hess, int n_cores);

// The block update of q given p (q_new, K x I): each column takes the step
// that maximises the quadratic approximation of L subject to staying on the
// simplex, and is then projected onto {sum = 1, q >= 1e-5}. If fixed is not
// NULL, the individuals i with fixed[i] != 0 keep their column of q.
void update_q(const GenoView& geno, const double* q, const double* p, int K,
              double* q_new, int n_cores,
              const unsigned char* fixed = nullptr);

// update_q() and the log-likelihood L(q, p), which is returned, in a single
// pass over the genotypes: the Q-side pass computes qp for every genotype,
// so the log-likelihood of its input costs little more (the fitting loop
// uses it to evaluate a point and start the next iteration from it at the
// same time). q_new is identical to that of update_q(), and the
// log-likelihood equals that of loglik() up to rounding (the same terms,
// added up in another order); neither depends on the number of threads.
// With fixed individuals, their genotypes are read only for the
// log-likelihood (no sums or quadratic programs), still once each.
double update_q_loglik(const GenoView& geno, const double* q,
                       const double* p, int K, double* q_new, int n_cores,
                       const unsigned char* fixed = nullptr);

// The block update of p given q (p_new, K x J): the same, within the box
// [0, 1], then clamped to [1e-5, 1 - 1e-5].
void update_p(const GenoView& geno, const double* q, const double* p, int K,
              double* p_new, int n_cores);

// The binomial deviance of the visible genotypes (*dev) and their number
// (*count), the prediction error of cross-validation, computed with a
// held-out view of the genotypes (see radmix_geno_access.h). With genotype
// likelihoods, the deviance of the best frequency of allele2 for each
// visible individual and locus with data against qp (see deviance() in
// radmix_kernels.cpp).
void deviance(const GenoView& geno, const double* q, const double* p, int K,
              int n_cores, double* dev, double* count);

// First-order (KKT) optimality residual of (q, p) on the full problem,
// computed in a single fused pass over the genotypes (see kkt_residual()
// in radmix_kernels.cpp): *kkt_p is the maximum projected gradient entry
// for P (0 if fix_p), and *kkt_q is the maximum projected gradient entry
// for Q (0 if fix_q or all individuals are fixed). Results do not depend on
// the number of threads or on streaming.
void kkt_residual(const GenoView& geno, const double* q, const double* p,
                  int K, bool fix_q, bool fix_p,
                  const unsigned char* fixed, int n_cores, double* kkt_p,
                  double* kkt_q);

// The number of segments of loci into which the Q-side passes split their
// work for I individuals and J loci (1 = none). It depends only on the
// dimensions of the data, never on the number of threads.
size_t q_segments(size_t I, size_t J);

}  // namespace radmix

#endif
