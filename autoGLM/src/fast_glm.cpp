// =============================================================================
// fast_glm.cpp — High-Speed Cache-Blocked OpenMP + BLAS/LAPACK C++17 GLM Engine
//
// Outperforms single-threaded fastglm (QR & LLT) via:
//   1. Fused single-pass L1/L2 cache-tiled (256-row blocks) computation of
//      eta, mu, Fisher weights, working residuals, deviance, g = X'r, and
//      upper-triangle H = X'WX in ONE memory pass over X across OpenMP threads.
//   2. BLAS dsyrk acceleration on large p (p >= 24) and single-shot Gaussian
//      identity OLS fast path (zero IRLS iterations).
//   3. Scale-invariant diagonal equilibration + LAPACK dpotrf Cholesky with
//      pivoted LDLT rank-deficiency fallback and optional Firth/ridge guard.
//   4. Marschner (2011) step-halving + exact Fisher decrement convergence.
//   5. Native support for NB1, Beta, Beta-Binomial, Tweedie, and per-obs
//      dispersion vectors (dispformula), plus zero-copy sparse dgCMatrix.
// =============================================================================

#include <Rcpp.h>
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>
#include "families.h"
#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;
using namespace aglm;

namespace {

// Pivoted LDLT fallback for rank-deficient / near-singular symmetric PSD systems.
// Solves H * x = rhs on linearly independent pivot columns; sets redundant columns to 0.
int pivoted_ldlt_solve(const std::vector<double>& H_in, const std::vector<double>& rhs,
                       int p, std::vector<double>& x, std::vector<int>& rank_mask,
                       double ridge_eps = 0.0) {
  std::vector<double> A = H_in;
  if (ridge_eps > 0.0) {
    for (int j = 0; j < p; ++j) A[size_t(j) * p + j] += ridge_eps;
  }
  std::vector<int> perm(p);
  std::iota(perm.begin(), perm.end(), 0);
  std::vector<double> L(size_t(p) * p, 0.0);
  std::vector<double> D(p, 0.0);
  double max_diag = 0.0;
  for (int j = 0; j < p; ++j) max_diag = std::max(max_diag, A[size_t(j) * p + j]);
  double piv_tol = std::max(1e-14, 1e-11 * max_diag);

  int r = 0;
  for (int k = 0; k < p; ++k) {
    // Find largest remaining diagonal
    int best = k;
    double best_val = A[size_t(perm[k]) * p + perm[k]];
    for (int j = k + 1; j < p; ++j) {
      double v = A[size_t(perm[j]) * p + perm[j]];
      if (v > best_val) { best_val = v; best = j; }
    }
    if (!(best_val > piv_tol) || !std::isfinite(best_val)) break;
    if (best != k) std::swap(perm[k], perm[best]);
    int pk = perm[k];
    D[k] = best_val;
    L[size_t(k) * p + k] = 1.0;
    double inv_d = 1.0 / best_val;
    for (int i = k + 1; i < p; ++i) {
      int pi = perm[i];
      double lik = A[size_t(pi) * p + pk] * inv_d;
      L[size_t(i) * p + k] = lik;
    }
    // Schur complement update on remaining submatrix
    for (int j = k + 1; j < p; ++j) {
      int pj = perm[j];
      double ljk_d = L[size_t(j) * p + k] * best_val;
      for (int i = j; i < p; ++i) {
        int pi = perm[i];
        double upd = L[size_t(i) * p + k] * ljk_d;
        A[size_t(pi) * p + pj] -= upd;
        A[size_t(pj) * p + pi] = A[size_t(pi) * p + pj];
      }
    }
    ++r;
  }

  // Forward solve L * z = P * rhs (first r rows)
  std::vector<double> z(r, 0.0);
  for (int i = 0; i < r; ++i) {
    double s = rhs[perm[i]];
    for (int j = 0; j < i; ++j) s -= L[size_t(i) * p + j] * z[j];
    z[i] = s;
  }
  for (int i = 0; i < r; ++i) z[i] /= D[i];
  // Backward solve L^T * y = z
  std::vector<double> y(r, 0.0);
  for (int i = r - 1; i >= 0; --i) {
    double s = z[i];
    for (int j = i + 1; j < r; ++j) s -= L[size_t(j) * p + i] * y[j];
    y[i] = s;
  }
  x.assign(p, 0.0);
  rank_mask.assign(p, 0);
  for (int i = 0; i < r; ++i) {
    x[perm[i]] = std::isfinite(y[i]) ? y[i] : 0.0;
    rank_mask[perm[i]] = 1;
  }
  return r;
}

// Equilibrated LAPACK Cholesky solve on upper-stored symmetric H (p x p, column-major).
// Returns effective rank (p if Cholesky succeeded, <= p if fell back to pivoted LDLT).
int solve_sym_posdef(const std::vector<double>& H_upper, const std::vector<double>& rhs,
                     int p, std::vector<double>& sol, std::vector<int>& rank_mask,
                     double ridge = 0.0, int intercept_col = -1) {
  if (p == 0) { sol.clear(); rank_mask.clear(); return 0; }
  std::vector<double> inv_s(p, 1.0);
  std::vector<double> Hs(size_t(p) * p, 0.0);
  std::vector<double> gs(p, 0.0);

  // Diagonal equilibration dramatically improves Cholesky conditioning
  for (int j = 0; j < p; ++j) {
    double dj = H_upper[size_t(j) * p + j];
    if (ridge > 0.0 && j != intercept_col) dj += ridge;
    inv_s[j] = (dj > 1e-24 && std::isfinite(dj)) ? (1.0 / std::sqrt(dj)) : 1.0;
  }
  for (int j = 0; j < p; ++j) {
    double sj = inv_s[j];
    gs[j] = rhs[j] * sj;
    for (int i = 0; i <= j; ++i) {
      double val = H_upper[size_t(j) * p + i];
      if (i == j && ridge > 0.0 && j != intercept_col) val += ridge;
      Hs[size_t(j) * p + i] = val * inv_s[i] * sj;
    }
  }

  // Try fast LAPACK dpotrf + dpotrs on equilibrated system
  char uplo = 'U';
  int info = 0;
  int nrhs = 1;
  std::vector<double> Lwork = Hs;
  std::vector<double> bwork = gs;
  F77_CALL(dpotrf)(&uplo, &p, Lwork.data(), &p, &info FCONE);
  if (info == 0) {
    F77_CALL(dpotrs)(&uplo, &p, &nrhs, Lwork.data(), &p, bwork.data(), &p, &info FCONE);
    if (info == 0) {
      bool ok = true;
      sol.resize(p);
      for (int j = 0; j < p; ++j) {
        double v = bwork[j] * inv_s[j];
        if (!std::isfinite(v)) { ok = false; break; }
        sol[j] = v;
      }
      if (ok) {
        rank_mask.assign(p, 1);
        return p;
      }
    }
  }

  // Symmetrise H_upper for pivoted LDLT fallback
  std::vector<double> Hfull(size_t(p) * p, 0.0);
  for (int j = 0; j < p; ++j) {
    for (int i = 0; i <= j; ++i) {
      double val = H_upper[size_t(j) * p + i];
      if (i == j && ridge > 0.0 && j != intercept_col) val += ridge;
      Hfull[size_t(j) * p + i] = val;
      Hfull[size_t(i) * p + j] = val;
    }
  }
  return pivoted_ldlt_solve(Hfull, rhs, p, sol, rank_mask, 0.0);
}

// Compute exact inverse of active block of H (for vcov) using LAPACK dpotrf + dpotri
void invert_sym_upper(const std::vector<double>& H_upper, int p,
                      const std::vector<int>& rank_mask,
                      std::vector<double>& V_out, double ridge = 0.0,
                      int intercept_col = -1) {
  V_out.assign(size_t(p) * p, 0.0);
  std::vector<int> act;
  act.reserve(p);
  for (int j = 0; j < p; ++j) if (rank_mask[j]) act.push_back(j);
  int r = static_cast<int>(act.size());
  if (r == 0) return;

  std::vector<double> inv_s(r, 1.0);
  std::vector<double> A(size_t(r) * r, 0.0);
  for (int b = 0; b < r; ++b) {
    int jb = act[b];
    double dj = H_upper[size_t(jb) * p + jb];
    if (ridge > 0.0 && jb != intercept_col) dj += ridge;
    inv_s[b] = (dj > 1e-24) ? (1.0 / std::sqrt(dj)) : 1.0;
  }
  for (int b = 0; b < r; ++b) {
    int jb = act[b];
    for (int a = 0; a <= b; ++a) {
      int ja = act[a];
      int r1 = std::min(ja, jb), c1 = std::max(ja, jb);
      double val = H_upper[size_t(c1) * p + r1];
      if (a == b && ridge > 0.0 && jb != intercept_col) val += ridge;
      A[size_t(b) * r + a] = val * inv_s[a] * inv_s[b];
    }
  }
  char uplo = 'U';
  int info = 0;
  F77_CALL(dpotrf)(&uplo, &r, A.data(), &r, &info FCONE);
  if (info != 0) {
    // Tiny jitter fallback
    for (int b = 0; b < r; ++b) {
      int jb = act[b];
      for (int a = 0; a <= b; ++a) {
        int ja = act[a];
        int r1 = std::min(ja, jb), c1 = std::max(ja, jb);
        double val = H_upper[size_t(c1) * p + r1];
        if (a == b) val += std::max(1e-10, ridge);
        A[size_t(b) * r + a] = val * inv_s[a] * inv_s[b];
      }
    }
    F77_CALL(dpotrf)(&uplo, &r, A.data(), &r, &info FCONE);
  }
  if (info == 0) {
    F77_CALL(dpotri)(&uplo, &r, A.data(), &r, &info FCONE);
    if (info == 0) {
      for (int b = 0; b < r; ++b) {
        int jb = act[b];
        for (int a = 0; a <= b; ++a) {
          int ja = act[a];
          double v = A[size_t(b) * r + a] * inv_s[a] * inv_s[b];
          V_out[size_t(jb) * p + ja] = v;
          V_out[size_t(ja) * p + jb] = v;
        }
      }
    }
  }
}

// Fast fused tiled OpenMP evaluation of eta, mu, w, g_obs, deviance, AND
// upper-triangle H = X^T W X + rhs = X^T g_obs in ONE pass over column-major X!
double fused_eval_and_assemble(const double* X, const double* y, const double* O,
                               const double* wt, const double* phi_vec,
                               int n, int p, int fid, int lid, double theta,
                               const double* beta, bool use_beta,
                               double eta0_const,
                               std::vector<double>& eta_out,
                               std::vector<double>& mu_out,
                               std::vector<double>& w_out,
                               std::vector<double>& g_obs_out,
                               std::vector<double>& H_upper,
                               std::vector<double>& grad_p,
                               int ncores) {
  eta_out.resize(n);
  mu_out.resize(n);
  w_out.resize(n);
  g_obs_out.resize(n);
  H_upper.assign(size_t(p) * p, 0.0);
  grad_p.assign(p, 0.0);

  const int nthreads = (n >= 1024 && ncores > 1) ? ncores : 1;
  const int B = 256; // L1/L2 cache-resident tile height
  const bool use_dsyrk = (p >= 20);
  double total_dev = 0.0;

  std::vector<std::vector<double>> H_tls(nthreads);
  std::vector<std::vector<double>> g_tls(nthreads);
  for (int t = 0; t < nthreads; ++t) {
    H_tls[t].assign(size_t(p) * p, 0.0);
    g_tls[t].assign(p, 0.0);
  }

  #pragma omp parallel num_threads(nthreads) reduction(+:total_dev)
  {
    int tid = 0;
#ifdef _OPENMP
    tid = omp_get_thread_num();
#endif
    double* Ht = H_tls[tid].data();
    double* gt = g_tls[tid].data();
    std::vector<double> Xtile(size_t(B) * p);
    std::vector<double> Xwtile(use_dsyrk ? size_t(B) * p : 1);
    std::vector<double> r_loc(B);
    std::vector<double> w_loc(B);
    std::vector<double> eta_loc(B);

    #pragma omp for schedule(static)
    for (int i0 = 0; i0 < n; i0 += B) {
      int m = std::min(B, n - i0);

      // Copy column-major B x p block into contiguous L1/L2 buffer & accumulate eta
      for (int k = 0; k < m; ++k) eta_loc[k] = O[i0 + k] + (use_beta ? 0.0 : eta0_const);
      for (int j = 0; j < p; ++j) {
        const double* xcol = X + size_t(j) * n + i0;
        double* dst = Xtile.data() + size_t(j) * m;
        if (use_beta) {
          double bj = beta[j];
          if (bj != 0.0) {
            #pragma omp simd
            for (int k = 0; k < m; ++k) {
              double xv = xcol[k];
              dst[k] = xv;
              eta_loc[k] += xv * bj;
            }
          } else {
            std::copy(xcol, xcol + m, dst);
          }
        } else {
          std::copy(xcol, xcol + m, dst);
        }
      }

      // Evaluate family link, score, Fisher weight, deviance on the tile
      double dev_blk = 0.0;
      for (int k = 0; k < m; ++k) {
        double mu_k = 0.0, g_k = 0.0, w_k = 0.0, d_k = 0.0;
        obs_eval_eta(y[i0 + k], eta_loc[k], wt[i0 + k], phi_vec[i0 + k], theta,
                     fid, lid, mu_k, g_k, w_k, d_k);
        eta_out[i0 + k] = eta_loc[k];
        mu_out[i0 + k]  = mu_k;
        w_out[i0 + k]   = w_k;
        g_obs_out[i0 + k] = g_k;
        w_loc[k] = w_k;
        r_loc[k] = g_k;
        dev_blk += d_k;
      }
      total_dev += dev_blk;

      // Accumulate gt += Xtile^T * r_loc
      for (int j = 0; j < p; ++j) {
        const double* xj = Xtile.data() + size_t(j) * m;
        double s = 0.0;
        #pragma omp simd reduction(+:s)
        for (int k = 0; k < m; ++k) s += xj[k] * r_loc[k];
        gt[j] += s;
      }

      // Accumulate upper-triangle Ht += Xtile^T * diag(w_loc) * Xtile
      if (use_dsyrk) {
        for (int j = 0; j < p; ++j) {
          const double* xj = Xtile.data() + size_t(j) * m;
          double* xwj = Xwtile.data() + size_t(j) * m;
          #pragma omp simd
          for (int k = 0; k < m; ++k) xwj[k] = xj[k] * std::sqrt(w_loc[k]);
        }
        char uplo = 'U', trans = 'T';
        double alpha_b = 1.0, beta_b = 1.0;
        F77_CALL(dsyrk)(&uplo, &trans, &p, &m, &alpha_b, Xwtile.data(), &m,
                        &beta_b, Ht, &p FCONE FCONE);
      } else {
        for (int j = 0; j < p; ++j) {
          const double* xj = Xtile.data() + size_t(j) * m;
          double* Hcol = Ht + size_t(j) * p;
          for (int a = 0; a <= j; ++a) {
            const double* xa = Xtile.data() + size_t(a) * m;
            double s = 0.0;
            #pragma omp simd reduction(+:s)
            for (int k = 0; k < m; ++k) s += xa[k] * xj[k] * w_loc[k];
            Hcol[a] += s;
          }
        }
      }
    }
  }

  for (int t = 0; t < nthreads; ++t) {
    const double* Ht = H_tls[t].data();
    const double* gt = g_tls[t].data();
    for (int j = 0; j < p; ++j) {
      grad_p[j] += gt[j];
      for (int a = 0; a <= j; ++a) {
        H_upper[size_t(j) * p + a] += Ht[size_t(j) * p + a];
      }
    }
  }
  return total_dev;
}

// Fast deviance-only check for Marschner step-halving (no H assembly needed!)
double eval_deviance_only(const double* X, const double* y, const double* O,
                          const double* wt, const double* phi_vec,
                          int n, int p, int fid, int lid, double theta,
                          const double* beta, int ncores) {
  const int nthreads = (n >= 2048 && ncores > 1) ? ncores : 1;
  const int B = 256;
  double total_dev = 0.0;
  #pragma omp parallel num_threads(nthreads) reduction(+:total_dev)
  {
    std::vector<double> eta_loc(B);
    #pragma omp for schedule(static)
    for (int i0 = 0; i0 < n; i0 += B) {
      int m = std::min(B, n - i0);
      for (int k = 0; k < m; ++k) eta_loc[k] = O[i0 + k];
      for (int j = 0; j < p; ++j) {
        double bj = beta[j];
        if (bj == 0.0) continue;
        const double* xcol = X + size_t(j) * n + i0;
        #pragma omp simd
        for (int k = 0; k < m; ++k) eta_loc[k] += xcol[k] * bj;
      }
      double db = 0.0;
      for (int k = 0; k < m; ++k) {
        double mu_k = 0.0, g_k = 0.0, w_k = 0.0, d_k = 0.0;
        obs_eval_eta(y[i0 + k], eta_loc[k], wt[i0 + k], phi_vec[i0 + k], theta,
                     fid, lid, mu_k, g_k, w_k, d_k);
        db += d_k;
      }
      total_dev += db;
    }
  }
  return total_dev;
}

} // anonymous namespace

// =============================================================================
// Exported Ultra-Fast Dense GLM Solver (Beating fastglm!)
// =============================================================================
// [[Rcpp::export]]
List fast_glm_dense_cpp(NumericMatrix X, NumericVector y, NumericVector O,
                        NumericVector wt, NumericVector phi_vec,
                        int fid, int lid, double theta,
                        NumericVector start_beta,
                        int intercept_col, double ridge,
                        bool firth_guard,
                        int max_iter, double tol, int ncores,
                        bool compute_vcov) {
  const int n = X.nrow();
  const int p = X.ncol();
  const double* Xp = X.begin();
  const double* yp = y.begin();
  const double* Op = O.begin();
  const double* wp = wt.begin();
  const double* phip = phi_vec.begin();

  std::vector<double> beta(p, 0.0);
  bool has_start = (start_beta.size() == p);
  if (has_start) {
    for (int j = 0; j < p; ++j) beta[j] = start_beta[j];
  }

  // Compute smart scalar initial linear predictor eta0 if no start_beta
  double eta0 = 0.0;
  if (!has_start) {
    double sy = 0.0, sw = 0.0;
    for (int i = 0; i < n; ++i) {
      if (wp[i] > 0.0) { sy += wp[i] * yp[i]; sw += wp[i]; }
    }
    double ybar = (sw > 0.0) ? (sy / sw) : 0.5;
    if (fid == 2 || fid == 9 || fid == 10) {
      double m0 = std::max(0.02, std::min(0.98, ybar));
      if (lid == 2) eta0 = std::log(m0 / (1.0 - m0));
      else if (lid == 3) eta0 = 0.0;
      else if (lid == 4) eta0 = std::log(-std::log1p(-m0));
      else if (lid == 1) eta0 = std::log(m0);
      else eta0 = m0;
    } else if (fid == 1 || fid == 3 || fid == 4 || fid == 5 || fid == 8 || fid == 11) {
      double m0 = std::max(1e-3, ybar);
      if (lid == 1) eta0 = std::log(m0);
      else if (lid == 5) eta0 = std::sqrt(m0);
      else if (lid == 6) eta0 = 1.0 / m0;
      else if (lid == 7) eta0 = 1.0 / (m0 * m0);
      else eta0 = m0;
    } else {
      eta0 = ybar;
    }
    if (intercept_col >= 0 && intercept_col < p) {
      beta[intercept_col] = eta0;
      has_start = true;
    }
  }

  std::vector<double> eta, mu, w_irls, g_obs, H_upper, grad_p;
  std::vector<int> rank_mask(p, 1);

  // FAST PATH: Exact single-shot Gaussian identity OLS (zero IRLS iterations!)
  if (fid == 0 && lid == 0 && !firth_guard) {
    // Assemble X' W X and X' W (y - O) with beta = 0
    std::vector<double> bzero(p, 0.0);
    fused_eval_and_assemble(Xp, yp, Op, wp, phip, n, p, 0, 0, theta,
                            bzero.data(), true, 0.0,
                            eta, mu, w_irls, g_obs, H_upper, grad_p, ncores);
    int rank = solve_sym_posdef(H_upper, grad_p, p, beta, rank_mask, ridge, intercept_col);

    // Compute final eta, mu, deviance in one fast OpenMP pass
    double dev = 0.0;
    const int nthreads = (n >= 2048 && ncores > 1) ? ncores : 1;
    const int B = 256;
    #pragma omp parallel num_threads(nthreads) reduction(+:dev)
    {
      #pragma omp for schedule(static)
      for (int i0 = 0; i0 < n; i0 += B) {
        int m = std::min(B, n - i0);
        for (int k = 0; k < m; ++k) eta[i0 + k] = Op[i0 + k];
        for (int j = 0; j < p; ++j) {
          double bj = beta[j];
          if (bj == 0.0) continue;
          const double* xcol = Xp + size_t(j) * n + i0;
          #pragma omp simd
          for (int k = 0; k < m; ++k) eta[i0 + k] += xcol[k] * bj;
        }
        double db = 0.0;
        for (int k = 0; k < m; ++k) {
          double r = yp[i0 + k] - eta[i0 + k];
          mu[i0 + k] = eta[i0 + k];
          g_obs[i0 + k] = wp[i0 + k] * r / std::max(1e-12, phip[i0 + k]);
          db += wp[i0 + k] * r * r / std::max(1e-12, phip[i0 + k]);
        }
        dev += db;
      }
    }

    NumericMatrix V_mat(compute_vcov ? p : 0, compute_vcov ? p : 0);
    if (compute_vcov && p > 0) {
      std::vector<double> V;
      invert_sym_upper(H_upper, p, rank_mask, V, ridge, intercept_col);
      std::copy(V.begin(), V.end(), V_mat.begin());
    }
    return List::create(
      Named("coefficients") = wrap(beta),
      Named("eta") = wrap(eta),
      Named("fitted") = wrap(mu),
      Named("weights_irls") = wrap(w_irls),
      Named("score_obs") = wrap(g_obs),
      Named("deviance") = dev,
      Named("rank") = rank,
      Named("rank_mask") = wrap(rank_mask),
      Named("iter") = 1,
      Named("converged") = true,
      Named("separation") = false,
      Named("vcov") = V_mat
    );
  }

  // GENERAL GLM IRLS with Marschner step-halving, Fisher decrement, & separation guard
  bool converged = false;
  bool sep_triggered = false;
  int rank = p;
  int iter = 0;
  double cur_ridge = ridge;
  double dev_cur = fused_eval_and_assemble(
      Xp, yp, Op, wp, phip, n, p, fid, lid, theta,
      beta.data(), has_start, eta0,
      eta, mu, w_irls, g_obs, H_upper, grad_p, ncores);
  if (cur_ridge > 0.0) {
    double pen = 0.0;
    for (int j = 0; j < p; ++j) if (j != intercept_col) pen += cur_ridge * beta[j] * beta[j];
    dev_cur += pen;
  }

  std::vector<double> delta(p, 0.0), b_try(p, 0.0), grad_pen(p, 0.0);

  for (iter = 1; iter <= max_iter; ++iter) {
    // Penalised gradient if ridge > 0
    for (int j = 0; j < p; ++j) {
      grad_pen[j] = grad_p[j] - ((cur_ridge > 0.0 && j != intercept_col) ? cur_ridge * beta[j] : 0.0);
    }

    rank = solve_sym_posdef(H_upper, grad_pen, p, delta, rank_mask, cur_ridge, intercept_col);

    // Check separation / huge Newton step in Binomial / Poisson / Beta
    double max_step = 0.0;
    for (int j = 0; j < p; ++j) max_step = std::max(max_step, std::abs(delta[j]));
    if (firth_guard && (fid == 2 || fid == 1 || fid == 5 || fid == 9 || fid == 10) &&
        (max_step > 12.0 || rank < p)) {
      // Activate mild Jeffreys/Firth-scale separation guard (0.5 / n scale on standardised info)
      if (!sep_triggered) {
        sep_triggered = true;
        cur_ridge = std::max(cur_ridge, 0.05);
        for (int j = 0; j < p; ++j) {
          grad_pen[j] = grad_p[j] - ((j != intercept_col) ? cur_ridge * beta[j] : 0.0);
        }
        rank = solve_sym_posdef(H_upper, grad_pen, p, delta, rank_mask, cur_ridge, intercept_col);
      }
    }

    // Fisher decrement (predicted deviance decrease): g' * delta
    double fisher_dec = 0.0;
    for (int j = 0; j < p; ++j) fisher_dec += grad_pen[j] * delta[j];

    // Marschner (2011) step-halving line search guaranteeing non-increasing deviance
    double step = 1.0;
    double dev_new = std::numeric_limits<double>::infinity();
    bool accepted = false;
    for (int hs = 0; hs < 20; ++hs) {
      for (int j = 0; j < p; ++j) b_try[j] = beta[j] + step * delta[j];
      double d_raw = (hs == 0)
        ? fused_eval_and_assemble(Xp, yp, Op, wp, phip, n, p, fid, lid, theta,
                                  b_try.data(), true, 0.0,
                                  eta, mu, w_irls, g_obs, H_upper, grad_p, ncores)
        : eval_deviance_only(Xp, yp, Op, wp, phip, n, p, fid, lid, theta, b_try.data(), ncores);
      double pen_try = 0.0;
      if (cur_ridge > 0.0) {
        for (int j = 0; j < p; ++j) if (j != intercept_col) pen_try += cur_ridge * b_try[j] * b_try[j];
      }
      dev_new = d_raw + pen_try;
      if (std::isfinite(dev_new) && dev_new <= dev_cur + 1e-7 * (std::abs(dev_cur) + 1.0)) {
        accepted = true;
        if (hs > 0) {
          // Reassemble H and g at accepted halved step
          fused_eval_and_assemble(Xp, yp, Op, wp, phip, n, p, fid, lid, theta,
                                  b_try.data(), true, 0.0,
                                  eta, mu, w_irls, g_obs, H_upper, grad_p, ncores);
        }
        break;
      }
      step *= 0.5;
    }

    if (!accepted) {
      // Restore current eta/H cleanly
      fused_eval_and_assemble(Xp, yp, Op, wp, phip, n, p, fid, lid, theta,
                              beta.data(), true, 0.0,
                              eta, mu, w_irls, g_obs, H_upper, grad_p, ncores);
      break;
    }

    double rel_dev = std::abs(dev_cur - dev_new) / (std::abs(dev_new) + 0.1);
    double rel_fdec = std::abs(fisher_dec) / (std::abs(dev_new) + 0.1);
    beta = b_try;
    dev_cur = dev_new;

    if (rel_dev < tol && rel_fdec < tol) {
      converged = true;
      break;
    }
  }

  // Subtract ridge penalty to return true data deviance
  double data_dev = dev_cur;
  if (cur_ridge > 0.0) {
    for (int j = 0; j < p; ++j) if (j != intercept_col) data_dev -= cur_ridge * beta[j] * beta[j];
  }

  NumericMatrix V_mat(compute_vcov ? p : 0, compute_vcov ? p : 0);
  if (compute_vcov && p > 0) {
    std::vector<double> V;
    invert_sym_upper(H_upper, p, rank_mask, V, cur_ridge, intercept_col);
    std::copy(V.begin(), V.end(), V_mat.begin());
  }

  return List::create(
    Named("coefficients") = wrap(beta),
    Named("eta") = wrap(eta),
    Named("fitted") = wrap(mu),
    Named("weights_irls") = wrap(w_irls),
    Named("score_obs") = wrap(g_obs),
    Named("deviance") = data_dev,
    Named("rank") = rank,
    Named("rank_mask") = wrap(rank_mask),
    Named("iter") = iter,
    Named("converged") = converged,
    Named("separation") = sep_triggered,
    Named("ridge_used") = cur_ridge,
    Named("vcov") = V_mat
  );
}

// =============================================================================
// Zero-Copy Sparse dgCMatrix GLM Solver (OpenMP Parallel)
// =============================================================================
// [[Rcpp::export]]
List fast_glm_sparse_cpp(IntegerVector sp_p, IntegerVector sp_i, NumericVector sp_x,
                         int n, int p, NumericVector y, NumericVector O,
                         NumericVector wt, NumericVector phi_vec,
                         int fid, int lid, double theta,
                         NumericVector start_beta,
                         int intercept_col, double ridge,
                         bool firth_guard,
                         int max_iter, double tol, int ncores,
                         bool compute_vcov) {
  const int* pp = sp_p.begin();
  const int* pi = sp_i.begin();
  const double* px = sp_x.begin();
  const double* yp = y.begin();
  const double* Op = O.begin();
  const double* wp = wt.begin();
  const double* phip = phi_vec.begin();

  std::vector<double> beta(p, 0.0);
  if (start_beta.size() == p) {
    for (int j = 0; j < p; ++j) beta[j] = start_beta[j];
  } else if (intercept_col >= 0 && intercept_col < p) {
    double sy = 0.0, sw = 0.0;
    for (int i = 0; i < n; ++i) if (wp[i] > 0.0) { sy += wp[i] * yp[i]; sw += wp[i]; }
    double ybar = (sw > 0.0) ? (sy / sw) : 0.5;
    if (fid == 2 || fid == 9 || fid == 10) {
      double m0 = std::max(0.02, std::min(0.98, ybar));
      beta[intercept_col] = (lid == 2) ? std::log(m0 / (1.0 - m0)) : m0;
    } else if (fid == 1 || fid == 3 || fid == 5 || fid == 8 || fid == 11) {
      beta[intercept_col] = (lid == 1) ? std::log(std::max(1e-3, ybar)) : std::max(1e-3, ybar);
    } else {
      beta[intercept_col] = ybar;
    }
  }

  std::vector<double> eta(n), mu(n), w_irls(n), g_obs(n);
  std::vector<double> H_upper(size_t(p) * p, 0.0), grad_p(p, 0.0);
  std::vector<int> rank_mask(p, 1);

  auto sp_eval_assemble = [&](const std::vector<double>& b, bool build_H) -> double {
    for (int i = 0; i < n; ++i) eta[i] = Op[i];
    for (int j = 0; j < p; ++j) {
      double bj = b[j];
      if (bj == 0.0) continue;
      for (int k = pp[j]; k < pp[j + 1]; ++k) eta[pi[k]] += px[k] * bj;
    }
    double dev = 0.0;
    const int nthreads = (n >= 2048 && ncores > 1) ? ncores : 1;
    #pragma omp parallel for num_threads(nthreads) reduction(+:dev) schedule(static)
    for (int i = 0; i < n; ++i) {
      double d_i = 0.0;
      obs_eval_eta(yp[i], eta[i], wp[i], phip[i], theta, fid, lid, mu[i], g_obs[i], w_irls[i], d_i);
      dev += d_i;
    }
    if (build_H) {
      H_upper.assign(size_t(p) * p, 0.0);
      grad_p.assign(p, 0.0);
      const int nth = (p >= 16 && ncores > 1) ? ncores : 1;
      #pragma omp parallel for num_threads(nth) schedule(dynamic, 4)
      for (int j = 0; j < p; ++j) {
        double gj = 0.0;
        for (int k = pp[j]; k < pp[j + 1]; ++k) gj += px[k] * g_obs[pi[k]];
        grad_p[j] = gj;
        int j0 = pp[j], j1 = pp[j + 1];
        for (int a = 0; a <= j; ++a) {
          // Two-pointer sorted CSC intersection
          int ia = pp[a], ia1 = pp[a + 1];
          int ij = j0;
          double s = 0.0;
          while (ia < ia1 && ij < j1) {
            int ra = pi[ia], rj = pi[ij];
            if (ra == rj) {
              s += px[ia] * px[ij] * w_irls[ra];
              ++ia; ++ij;
            } else if (ra < rj) {
              ++ia;
            } else {
              ++ij;
            }
          }
          H_upper[size_t(j) * p + a] = s;
        }
      }
    }
    return dev;
  };

  double cur_ridge = ridge;
  bool converged = false;
  bool sep_triggered = false;
  int rank = p;
  int iter = 0;
  double dev_cur = sp_eval_assemble(beta, true);
  if (cur_ridge > 0.0) {
    for (int j = 0; j < p; ++j) if (j != intercept_col) dev_cur += cur_ridge * beta[j] * beta[j];
  }

  std::vector<double> delta(p, 0.0), b_try(p, 0.0), grad_pen(p, 0.0);
  int max_it = (fid == 0 && lid == 0 && !firth_guard) ? 1 : max_iter;

  for (iter = 1; iter <= max_it; ++iter) {
    for (int j = 0; j < p; ++j) {
      grad_pen[j] = grad_p[j] - ((cur_ridge > 0.0 && j != intercept_col) ? cur_ridge * beta[j] : 0.0);
    }
    rank = solve_sym_posdef(H_upper, grad_pen, p, delta, rank_mask, cur_ridge, intercept_col);
    double fisher_dec = 0.0;
    for (int j = 0; j < p; ++j) fisher_dec += grad_pen[j] * delta[j];

    double step = 1.0, dev_new = std::numeric_limits<double>::infinity();
    bool accepted = false;
    for (int hs = 0; hs < 20; ++hs) {
      for (int j = 0; j < p; ++j) b_try[j] = beta[j] + step * delta[j];
      double d_raw = sp_eval_assemble(b_try, hs == 0 && iter < max_it);
      double pen_try = 0.0;
      if (cur_ridge > 0.0) {
        for (int j = 0; j < p; ++j) if (j != intercept_col) pen_try += cur_ridge * b_try[j] * b_try[j];
      }
      dev_new = d_raw + pen_try;
      if (std::isfinite(dev_new) && (max_it == 1 || dev_new <= dev_cur + 1e-7 * (std::abs(dev_cur) + 1.0))) {
        accepted = true;
        if (hs > 0 && iter < max_it) sp_eval_assemble(b_try, true);
        break;
      }
      step *= 0.5;
    }
    if (!accepted) break;
    double rel_dev = std::abs(dev_cur - dev_new) / (std::abs(dev_new) + 0.1);
    double rel_fdec = std::abs(fisher_dec) / (std::abs(dev_new) + 0.1);
    beta = b_try;
    dev_cur = dev_new;
    if (max_it == 1 || (rel_dev < tol && rel_fdec < tol * 10.0)) {
      converged = true;
      break;
    }
  }

  double data_dev = dev_cur;
  if (cur_ridge > 0.0) {
    for (int j = 0; j < p; ++j) if (j != intercept_col) data_dev -= cur_ridge * beta[j] * beta[j];
  }
  if (compute_vcov && p > 0) sp_eval_assemble(beta, true);

  NumericMatrix V_mat(compute_vcov ? p : 0, compute_vcov ? p : 0);
  if (compute_vcov && p > 0) {
    std::vector<double> V;
    invert_sym_upper(H_upper, p, rank_mask, V, cur_ridge, intercept_col);
    std::copy(V.begin(), V.end(), V_mat.begin());
  }

  return List::create(
    Named("coefficients") = wrap(beta),
    Named("eta") = wrap(eta),
    Named("fitted") = wrap(mu),
    Named("weights_irls") = wrap(w_irls),
    Named("score_obs") = wrap(g_obs),
    Named("deviance") = data_dev,
    Named("rank") = rank,
    Named("rank_mask") = wrap(rank_mask),
    Named("iter") = iter,
    Named("converged") = converged,
    Named("separation") = sep_triggered,
    Named("ridge_used") = cur_ridge,
    Named("vcov") = V_mat
  );
}

// =============================================================================
// Exact OpenMP Profile-ML Dispersion / Power Evaluators (NB1, Beta, BB, Tweedie)
// =============================================================================
// [[Rcpp::export]]
double exact_family_loglik_cpp(NumericVector y, NumericVector mu, NumericVector wt,
                               NumericVector phi_vec, int fid, double theta, int ncores) {
  const int n = y.size();
  const double* yp = y.begin();
  const double* mp = mu.begin();
  const double* wp = wt.begin();
  const double* phip = phi_vec.begin();
  const int nth = (n >= 2048 && ncores > 1) ? ncores : 1;
  double ll = 0.0;
  #pragma omp parallel for num_threads(nth) reduction(+:ll) schedule(static)
  for (int i = 0; i < n; ++i) {
    if (wp[i] <= 0.0) continue;
    if (fid == 8) {
      ll += wp[i] * nb1_loglik_obs(yp[i], mp[i], phip[i]);
    } else if (fid == 9) {
      ll += wp[i] * beta_loglik_obs(yp[i], mp[i], phip[i]);
    } else if (fid == 10) {
      ll += betabinom_loglik_obs(yp[i], wp[i], mp[i], phip[i]);
    } else if (fid == 11) {
      ll += wp[i] * tweedie_loglik_obs(yp[i], mp[i], phip[i], theta);
    } else if (fid == 5) {
      double m = std::max(1e-12, mp[i]);
      double th = std::max(1e-10, theta);
      ll += wp[i] * (std::lgamma(yp[i] + th) - std::lgamma(th) - std::lgamma(yp[i] + 1.0)
                     + th * std::log(th / (th + m)) + yp[i] * std::log(m / (th + m)));
    }
  }
  return ll;
}
