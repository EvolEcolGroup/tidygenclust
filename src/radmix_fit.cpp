// The fitting loop of gt_radmix() for one value of K: a starting point, a
// few EM steps to prime it, then block updates accelerated by quasi-Newton
// steps until the log-likelihood stops improving. See
// dev_notes/admixture_implementation.md for the algorithm, and radmix_kernels.h
// for the model and the layout of q (K x I) and p (K x J).
//
// The whole loop runs in C++, with every estimate in a buffer allocated once
// at the start of the fit: accepting an estimate swaps buffers, so a fit
// holds a fixed number of copies of the parameters, 3 + 2 n_qn (x0, x1, x2
// and the secant pairs), whatever the number of iterations (plus the
// matrices returned to R, built at the end). Between passes over the
// genotypes, on the main thread, the loop reports progress (FitLog) and
// checks for user interrupts; nothing inside the passes calls R.
//
// Origin of the code: the loop follows init_em!() and admixture_qn!() in
// src/algorithms_outer.jl of OpenADMIXTURE.jl
// (https://github.com/OpenMendel/OpenADMIXTURE.jl, commit
// 401ac5c4056f0f6f2a7ea6ffc3af69c2b1e56fdc; Copyright (c) 2022 Seyoon Ko,
// Kenneth Lange and contributors, MIT licence, see inst/COPYRIGHTS), from
// which it was first ported: uniform random start with Q normalised,
// EM priming (5 steps by default) unless both blocks are given, starting
// values that replace their block after EM, two sweeps of block updates,
// a quasi-Newton step from the last n_qn (3) secant pairs, accepted if it
// improves on the log-likelihood of x0 (otherwise x2), and a stopping rule
// on the relative change of the log-likelihood. Written for tidygenclust:
// the fused pass (update_q_loglik(), below), the log-likelihood of x2 only
// after a rejection, the fixed set of swapped buffers, supervised analyses,
// the log and the interrupts. Step-damped quasi-Newton retries and the
// end-of-fit first-order KKT optimality check follow src/fit.hpp and
// src/model.hpp of admixer (https://github.com/aalbrechtsen/admixer;
// Copyright (c) 2026 aalbrechtsen, MIT licence, see inst/COPYRIGHTS).

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>
#include "radmix_geno_access.h"
#include "radmix_kernels.h"
#include "radmix_quasi_newton.h"

using namespace Rcpp;

namespace radmix {

// x with `digits` significant digits (printf's %g, which drops trailing
// zeros, close to what R's format(x, digits = digits) prints), and NaN, Inf
// and -Inf spelt as in R, for the log
static std::string fmt(double x, int digits) {
  if (std::isnan(x)) return "NaN";
  if (std::isinf(x)) return x > 0 ? "Inf" : "-Inf";
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%.*g", digits, x);
  return buf;
}

// The lines of the log, also reported as they come with base::message() if
// verbose (so that suppressMessages() silences them). Only called from the
// main thread, outside parallel regions, where calling R is safe.
struct FitLog {
  // whether to print the lines as they come
  bool verbose;
  // all the lines so far, returned to R as the `log` of the fit
  std::vector<std::string> lines;
  // append a line, and print it if verbose (message() is looked up in the
  // base environment, so that a function of the same name elsewhere cannot
  // be called instead)
  void add(const std::string& line) {
    lines.push_back(line);
    if (verbose) {
      Function message("message", R_BaseEnv);
      message(line);
    }
  }
};

}  // namespace radmix

using namespace radmix;

// Fit the model for one value of K.
//
// data: the genotypes, as prepared by radmix_prepare(), or a source of
//   genotype likelihoods (see radmix_geno_access.h), with an optional
//   cross-validation mask.
// k: the number of ancestral populations.
// init_q, init_p: optional starting values in the user layout (individuals
//   x K and loci x K), already validated in R; NULL to start at random.
// fix_q, fix_p: keep the corresponding block at its starting value.
// sup_q: optional I x K matrix for a supervised analysis, already validated
//   in R: the row of each reference individual holds its fixed ancestry
//   proportions (inside the feasible set), and the rows of the individuals
//   to estimate are NA. NULL for an unsupervised analysis.
// max_iter, rtol: maximum number of iterations and convergence threshold on
//   the relative change in log-likelihood.
// step_tol: a second convergence threshold, on the largest change of any
//   estimate in the first sweep of block updates of an iteration (Inf to
//   stop on rtol alone).
// n_em_iter: number of EM steps that prime a random start (skipped when both
//   init_q and init_p are given).
// n_qn: number of secant pairs used by the quasi-Newton step.
// n_cores: number of OpenMP threads of the passes over the genotypes (the
//   results do not depend on it).
// verbose: print the lines of the log as they come.
// qn_damp: maximum number of damped retries (step halved each time) when a
//   quasi-Newton extrapolation fails to improve the log-likelihood (0 = no
//   damping).
// Returns list(q = I x K, p = J x K, loglik, loglik_history, step_history,
// n_iter, converged, log, kkt), with the estimates in the user layout;
// loglik_history holds the log-likelihood of the start and of the end of
// each iteration, step_history the largest change of an estimate in the
// first sweep of each iteration (see the stopping rule below), and kkt the
// named vector c(p, q) of first-order KKT optimality residuals (NA on
// cross-validation masked views).
// [[Rcpp::export]]
List radmix_fit_cpp(List data, int k, Nullable<NumericMatrix> init_q,
                    Nullable<NumericMatrix> init_p, bool fix_q,
                    bool fix_p, int max_iter, double rtol,
                    double step_tol, int n_em_iter, int n_qn, int n_cores,
                    bool verbose, Nullable<NumericMatrix> sup_q,
                    int qn_damp = 2) {
  // The arguments have been validated in R; these checks only guard against
  // misuse from within the package. Every R error must happen here, before
  // any parallel region.
  GenoView geno(data);
  const size_t I = geno.nrow(), J = geno.ncol(), K = k;
  if (k < 1 || n_qn < 1 || n_cores < 1 || max_iter < 0 || n_em_iter < 0 ||
      qn_damp < 0)
    stop("invalid arguments to radmix_fit_cpp()");
  if (I == 0 || J == 0)
    stop("There must be at least one individual and one locus.");
  // A training view of cross-validation precomputes which genotypes it
  // hides, once for all the passes of the fit (radmix_geno_access.h).
  geno.build_cv_mask(n_cores);
  // the sizes of q (K x I) and p (K x J), and the log of the fit
  const size_t nq = K * I, np = K * J;
  FitLog log = {verbose, {}};

  // Supervised analysis: the reference individuals (fixed[i] = 1) keep the
  // ancestry proportions given in sup_q (stored in q_sup, in the K x I
  // layout) throughout the fit: they are set before EM, the Q-side passes
  // copy them instead of updating them (radmix_kernels.h, "Fixed
  // individuals"), and they are restored after each quasi-Newton step. P is
  // estimated from all the individuals. fx is NULL in an unsupervised
  // analysis, which then runs exactly as without this option.
  std::vector<unsigned char> fixed;
  std::vector<double> q_sup;
  size_t n_fixed = 0;
  if (sup_q.isNotNull()) {
    NumericMatrix sq(sup_q.get());
    if ((size_t) sq.nrow() != I || (size_t) sq.ncol() != K)
      stop("invalid arguments to radmix_fit_cpp()");
    fixed.assign(I, 0);
    q_sup.assign(nq, 0.0);
    for (size_t i = 0; i < I; i++) {
      if (ISNAN(sq(i, 0))) continue;
      fixed[i] = 1;
      n_fixed++;
      for (size_t kk = 0; kk < K; kk++) q_sup[K * i + kk] = sq(i, kk);
    }
  }
  const unsigned char* fx = n_fixed > 0 ? fixed.data() : nullptr;
  // set the columns of the reference individuals of a q (K x I) to their
  // fixed values (copying K values from the start of the column: the end
  // of the last column, &q_sup[K * I], would index past the end of q_sup,
  // which is undefined and aborts a build with _GLIBCXX_ASSERTIONS, the
  // default of GCC >= 15 at -O0, e.g. under covr)
  auto set_fixed = [&](std::vector<double>& qq) {
    for (size_t i = 0; i < I; i++)
      if (fixed[i])
        std::copy_n(q_sup.begin() + K * i, K, qq.begin() + K * i);
  };
  if (fx != nullptr) {
    log.add("Supervised analysis: " + std::to_string(n_fixed) +
            " reference individuals (fixed ancestry), " +
            std::to_string(I - n_fixed) + " individuals to estimate");
  }

  // the current estimate x0 = (q, p), and the estimates after one and two
  // sweeps of block updates, x1 = (q1, p1) and x2 = (q2, p2); q_try holds
  // the speculative Q update of a trial quasi-Newton point without
  // overwriting q1, so damped retries can extrapolate from (q1, p1) with
  // zero extra P memory
  std::vector<double> q(nq), p(np), q1(nq), p1(np), q2(nq), p2(np);
  std::vector<double> q_try(nq);
  std::vector<double> qn_coef(n_qn);

  // Random start: uniform values, each column of q rescaled to sum to one.
  // Drawn from R's random number generator (all of q, then all of p), so
  // set.seed() makes fits reproducible.
  for (size_t t = 0; t < nq; t++) q[t] = R::runif(0.0, 1.0);
  for (size_t i = 0; i < I; i++) {
    double sum = 0.0;
    for (size_t kk = 0; kk < K; kk++) sum += q[K * i + kk];
    for (size_t kk = 0; kk < K; kk++) q[K * i + kk] /= sum;
  }
  for (size_t t = 0; t < np; t++) p[t] = R::runif(0.0, 1.0);
  // the reference individuals start (and stay) at their fixed values, so
  // that EM estimates P from them (the random values drawn for them above
  // are discarded, which keeps the draws of the others in place)
  if (fx != nullptr) set_fixed(q);

  // EM priming, unless both blocks are given: a few EM steps move a random
  // start into a sensible region of the parameter space. Their
  // log-likelihoods are not needed (EM runs a fixed number of steps), and
  // each costs a pass over the genotypes, so they are only computed for a
  // verbose fit, every EM_LOG_EVERY steps.
  const int EM_LOG_EVERY = 5;
  // the log-likelihood of the current estimate, if the last EM step has
  // just computed it
  double ll_after_em = R_NaN;
  if (init_q.isNull() || init_p.isNull()) {
    for (int it = 1; it <= n_em_iter; it++) {
      em(geno, q.data(), p.data(), k, q1.data(), p1.data(), n_cores, fx);
      std::swap(q, q1);
      std::swap(p, p1);
      ll_after_em = R_NaN;
      if (verbose && it % EM_LOG_EVERY == 0) {
        ll_after_em = loglik(geno, q.data(), p.data(), k, n_cores);
        log.add("EM iteration " + std::to_string(it) +
                ": loglikelihood = " + fmt(ll_after_em, 12));
      }
      checkUserInterrupt();
    }
    if (n_em_iter > 0) {
      log.add("EM priming: " + std::to_string(n_em_iter) + " iterations");
    }
  }
  // Starting values given by the user replace their block (after EM, so that
  // when only one block is given the other one still starts from a sensible
  // value). Element (i, k) of the user's matrix is row k of column i of q.
  if (init_q.isNotNull()) {
    NumericMatrix iq(init_q.get());
    for (size_t i = 0; i < I; i++)
      for (size_t kk = 0; kk < K; kk++) q[K * i + kk] = iq(i, kk);
    // (the reference individuals keep their fixed values whatever init_q
    // says about them)
    if (fx != nullptr) set_fixed(q);
    ll_after_em = R_NaN;
  }
  if (init_p.isNotNull()) {
    NumericMatrix ip(init_p.get());
    for (size_t j = 0; j < J; j++)
      for (size_t kk = 0; kk < K; kk++) p[K * j + kk] = ip(j, kk);
    ll_after_em = R_NaN;
  }

  // Evaluating a point and starting the next iteration from it share a
  // pass: the first block update of an iteration, q1 = update of q given
  // (q, p), forms qp for every genotype, and the log-likelihood of (q, p)
  // costs little more on top (update_q_loglik()). So whenever the loop
  // needs the log-likelihood of a point from which the next iteration may
  // start (the start, the quasi-Newton point, x2), it computes q1 from that
  // point at the same time, speculatively; q1_ready records that q1 holds
  // the update of the current x0 = (q, p), so that the next iteration skips
  // its first pass. An accepted iteration then takes 4 passes over the
  // genotypes instead of 5, and a rejected one 5 instead of 6, with the same
  // estimates (q1 is identical either way) and the same log-likelihoods up
  // to rounding (the same terms, added up in another order). The update is
  // wasted only when no iteration follows (convergence, or a rejected
  // quasi-Newton point, whose update is replaced by that of x2), where the
  // pass costs a little more than the log-likelihood alone; it is not
  // computed when the iteration limit is reached, nor when q is fixed (there
  // is no update of q to compute). In a supervised analysis (fx), the pass
  // updates the individuals to estimate and computes the log-likelihood of
  // the genotypes of the references alone (update_q_loglik() with fx), so
  // that each genotype is still read once.
  bool q1_ready = false;
  double ll_new;
  if (!ISNAN(ll_after_em)) {
    // (the last EM step of a verbose fit has already computed it)
    ll_new = ll_after_em;
  } else if (!fix_q && max_iter > 0) {
    ll_new = update_q_loglik(geno, q.data(), p.data(), k, q1.data(),
                             n_cores, fx);
    q1_ready = true;
  } else {
    ll_new = loglik(geno, q.data(), p.data(), k, n_cores);
  }
  log.add("Initial loglikelihood: " + fmt(ll_new, 12));
  // the log-likelihood of the start, then at the end of every iteration
  std::vector<double> ll_history(1, ll_new);
  // the largest change of an estimate in the first sweep of each iteration
  std::vector<double> step_history;

  // the secant pairs of the last n_qn iterations (radmix_quasi_newton.h)
  SecantPairs pairs(nq + np, n_qn);
  bool converged = false;
  int iter = 0;
  int n_qn_rejected = 0;
  int n_qn_damped = 0;
  for (iter = 1; iter <= max_iter; iter++) {
    const double ll_prev = ll_new;

    // Two sweeps of block updates, x1 = F(x0) and x2 = F(x1). A sweep updates
    // all of q given p, then all of p given the new q, each column by a
    // constrained Newton step (radmix_kernels.cpp). A fixed block is copied,
    // and so are the columns of the reference individuals (fx). The first
    // update is usually already done (q1_ready, see above).
    if (fix_q) q1 = q;
    else if (!q1_ready)
      update_q(geno, q.data(), p.data(), k, q1.data(), n_cores, fx);
    q1_ready = false;
    if (fix_p) p1 = p;
    else update_p(geno, q1.data(), p.data(), k, p1.data(), n_cores);
    // How far the first sweep moves the estimates: max |x1 - x0| over every
    // value of q and p. A sweep leaves a fixed point (a KKT point of the
    // likelihood) where it is, and its constrained Newton steps are about
    // the distance to the maximum along each block, so this measures how
    // far the estimates still are from converged, in their own units (an
    // ancestry proportion or an allele frequency), at the cost of reading
    // the estimates once (no pass over the genotypes).
    double step = 0;
    for (size_t x = 0; x < nq; x++) step = std::max(step, std::fabs(q1[x] - q[x]));
    for (size_t x = 0; x < np; x++) step = std::max(step, std::fabs(p1[x] - p[x]));
    step_history.push_back(step);
    if (fix_q) q2 = q1;
    else update_q(geno, q1.data(), p1.data(), k, q2.data(), n_cores, fx);
    if (fix_p) p2 = p1;
    else update_p(geno, q2.data(), p1.data(), k, p2.data(), n_cores);

    // Quasi-Newton step (radmix_quasi_newton.cpp) from the last n_qn secant
    // pairs, kept in a circular buffer (fewer in the first iterations; their
    // order does not matter). Solve the small m x m system once, then try
    // the full extrapolation (scale = 1.0) and, if it fails to improve on
    // ll_prev, up to qn_damp damped retries with scale halved each time
    // (0.5, 0.25, ...). Each trial writes into (q, p) and evaluates the
    // speculative Q update into q_try so (q1, p1) stay intact for retries;
    // if the system is singular or every trial fails, the iteration falls
    // back to x2.
    pairs.store((iter - 1) % n_qn, q.data(), p.data(), q1.data(), p1.data(),
                q2.data(), p2.data(), nq, np);
    const size_t n_used = std::min((size_t) iter, (size_t) n_qn);
    double ll_qn = R_NegInf;
    // whether to compute the next first update of q along with the
    // log-likelihood of the point that the iteration ends at (see above):
    // not after the last iteration allowed, nor with q fixed
    const bool speculate = !fix_q && iter < max_iter;
    bool accepted = false;
    if (qn_solve(pairs.U.data(), pairs.V.data(), nq + np, n_used, q.data(),
                 p.data(), q1.data(), p1.data(), nq, qn_coef.data(),
                 n_cores)) {
      double scale = 1.0;
      for (int d = 0; d <= qn_damp && !accepted; d++, scale *= 0.5) {
        qn_extrapolate(pairs.V.data(), nq + np, n_used, q1.data(), p1.data(),
                       qn_coef.data(), scale, k, I, J, q.data(), p.data(),
                       n_cores);
        // A fixed block has u = v = 0, so the point keeps its value, but its
        // projection could move it by rounding errors: restore it exactly.
        if (fix_q) q = q1;
        if (fix_p) p = p1;
        // the same for the columns of the reference individuals
        if (fx != nullptr) set_fixed(q);
        double ll_try;
        if (speculate) {
          ll_try = update_q_loglik(geno, q.data(), p.data(), k, q_try.data(),
                                   n_cores, fx);
        } else {
          ll_try = loglik(geno, q.data(), p.data(), k, n_cores);
        }
        ll_qn = ll_try;
        if (std::isfinite(ll_try) && ll_prev < ll_try) {
          accepted = true;
          if (speculate) std::swap(q1, q_try);
          if (d > 0) n_qn_damped++;
        }
      }
    }

    // The quasi-Newton point is kept if it improves on the log-likelihood of
    // x0; otherwise the iteration ends at x2. The comparison is with x0
    // rather than x2: a point slightly worse than x2 still makes progress,
    // and tends to pay off in the following iterations. It also means that
    // L(x2) is only needed when the point is rejected, saving a pass over
    // the genotypes in most iterations. (isfinite() rejects -Inf and NaN.)
    // If all trials are rejected, the speculative update of q in q_try is
    // discarded, and that of x2 is computed into q1 instead.
    double ll_basic = R_NaN;
    if (accepted) {
      ll_new = ll_qn;
      q1_ready = speculate;
    } else {
      n_qn_rejected++;
      if (speculate) {
        ll_basic = update_q_loglik(geno, q2.data(), p2.data(), k, q1.data(),
                                   n_cores, fx);
      } else {
        ll_basic = loglik(geno, q2.data(), p2.data(), k, n_cores);
      }
      q1_ready = speculate;
      std::swap(q, q2);
      std::swap(p, p2);
      ll_new = ll_basic;
    }
    ll_history.push_back(ll_new);

    // Convergence: the relative change in log-likelihood falls below rtol,
    // and the largest change of an estimate in the first sweep below
    // step_tol (Inf by default, i.e. rtol alone). A decrease (possible when
    // the quasi-Newton point is rejected: block Newton steps without a line
    // search are not monotone) does not count, however small, unless it is
    // within rounding (DECREASE_TOL: the same log-likelihood summed in
    // another order differs by far less); the fit carries on from x2.
    // (NaN, e.g. with no observed genotype, never converges.)
    const double DECREASE_TOL = 1e-11;
    const double change = (ll_new - ll_prev) / std::fabs(ll_prev);
    const double reldiff = std::fabs(change);
    const bool decrease = change < -DECREASE_TOL;
    log.add("Iteration " + std::to_string(iter) + ": loglikelihood = " +
            fmt(ll_new, 12) + ", reldiff = " + fmt(reldiff, 4) +
            (decrease ? " (a decrease)" : "") +
            ", step = " + fmt(step, 4) + " (basic = " +
            (ISNAN(ll_basic) ? std::string("not computed") :
             fmt(ll_basic, 12)) +
            ", QN = " + fmt(ll_qn, 12) + ")");
    if (reldiff < rtol && !decrease && step < step_tol) {
      converged = true;
      break;
    }
    checkUserInterrupt();
  }
  // (a loop that runs to the end leaves iter at max_iter + 1)
  if (iter > max_iter) iter = max_iter;
  if (iter > 0) {
    log.add("Quasi-Newton: " + std::to_string(n_qn_rejected) + " of " +
            std::to_string(iter) + " extrapolations rejected, " +
            std::to_string(n_qn_damped) + " accepted after damping");
  }
  if (converged) {
    log.add("Converged in " + std::to_string(iter) + " iterations.");
  } else {
    log.add("Failed to converge after " + std::to_string(iter) +
            " iterations.");
  }
  log.add("Loglikelihood: " + fmt(ll_new, 12));
  // First-order KKT optimality check at the end of a full-data fit (skipped
  // on cross-validation masked views so fold refits pay zero overhead).
  double kkt_p = R_NaReal, kkt_q = R_NaReal;
  if (!geno.cv_masked()) {
    kkt_residual(geno, q.data(), p.data(), k, fix_q, fix_p, fx, n_cores,
                 &kkt_p, &kkt_q);
    log.add("Optimality check (max projected gradient): P " +
            fmt(kkt_p, 4) + ", Q " + fmt(kkt_q, 4));
  }

  // the estimates in the user layout (individuals x K and loci x K)
  NumericMatrix q_out(I, K), p_out(J, K);
  for (size_t i = 0; i < I; i++)
    for (size_t kk = 0; kk < K; kk++) q_out(i, kk) = q[K * i + kk];
  for (size_t j = 0; j < J; j++)
    for (size_t kk = 0; kk < K; kk++) p_out(j, kk) = p[K * j + kk];
  return List::create(
    Named("q") = q_out, Named("p") = p_out, Named("loglik") = ll_new,
    Named("loglik_history") = wrap(ll_history),
    Named("step_history") = wrap(step_history), Named("n_iter") = iter,
    Named("converged") = converged, Named("log") = wrap(log.lines),
    Named("kkt") = NumericVector::create(_["p"] = kkt_p, _["q"] = kkt_q));
}
