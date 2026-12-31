// =============================================================================
// fast_glmm.cpp — Ultra-Fast C++17 OpenMP + LAPACK GLMM & PGLMM Engine
//
// Four specialized zero-allocation fast paths designed to match or beat
// turboglmm, glmmTMB, and lme4 while integrating with L0 feature selection:
//   Path A (glmm_block_cpp):         1-level / random-slope OpenMP block-diagonal
//                                    + exact O(q p^2) Gaussian profiled REML
//                                    + 9-point adaptive Gauss-Hermite (nAGQ)
//   Path B (glmm_crossed_schur_cpp): Exact OpenMP Block-Schur elimination for
//                                    multi-way crossed random intercepts
//   Path C (glmm_crossed_pcg_cpp):   Matrix-free OpenMP Block-Jacobi PCG +
//                                    Rademacher trace estimation (ultra-large crossed)
//   Path D (glmm_spectral_cpp):      Exact spectral eigen-rotated PGLMM (K = Q L Q')
// Plus exact 9-pt Gauss-Hermite population-averaged marginal predictions!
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

// 9-point Gauss-Hermite nodes and weights for integral f(z) * (1/sqrt(2*pi)) * exp(-z^2/2) dz
// (transformed: z = sqrt(2)*x_k, weight = w_k / sqrt(pi))
constexpr int GH9_N = 9;
constexpr double GH9_Z[GH9_N] = {
  -4.512745863399782, -3.205429002856470, -2.076847978677830,
  -1.023255663789133,  0.0,
   1.023255663789133,  2.076847978677830,  3.205429002856470,
   4.512745863399782
};
constexpr double GH9_W[GH9_N] = {
  2.234584400767157e-05, 2.789141321226681e-03, 4.991640676419645e-02,
  2.440975028953543e-01, 4.063492063492063e-01,
  2.440975028953543e-01, 4.991640676419645e-02, 2.789141321226681e-03,
  2.234584400767157e-05
};

// Exact per-observation log-likelihood for marginal Laplace / aGH scoring
inline double exact_obs_ll(double y, double eta, double wt, double phi_i,
                           double theta, int fid, int lid) {
  if (wt <= 0.0) return 0.0;
  double ec = clamp_eta(eta, fid, lid);
  double mu = inv_link(ec, fid, lid);
  double ph = std::max(1e-12, phi_i);
  switch (fid) {
    case 0: {
      double r = y - mu;
      return -0.5 * (std::log(2.0 * M_PI * ph / wt) + wt * r * r / ph);
    }
    case 1: {
      double m = std::max(1e-12, mu);
      return wt * (y * std::log(m) - m - std::lgamma(y + 1.0));
    }
    case 2: {
      double m = std::max(1e-12, std::min(1.0 - 1e-12, mu));
      double k = y * wt;
      double lc = (wt > 1.0001) ? (std::lgamma(wt + 1.0) - std::lgamma(k + 1.0) - std::lgamma(wt - k + 1.0)) : 0.0;
      return lc + k * std::log(m) + (wt - k) * std::log1p(-m);
    }
    case 3: {
      double sh = wt / ph;
      double m = std::max(1e-12, mu);
      double yy = std::max(1e-12, y);
      return sh * std::log(sh / m) - std::lgamma(sh) + (sh - 1.0) * std::log(yy) - sh * yy / m;
    }
    case 4: {
      double m = std::max(1e-12, mu);
      double yy = std::max(1e-12, y);
      double lam = wt / ph;
      return 0.5 * std::log(lam / (2.0 * M_PI * yy * yy * yy)) - lam * (yy - m) * (yy - m) / (2.0 * m * m * yy);
    }
    case 5: {
      double m = std::max(1e-12, mu);
      double th = std::max(1e-10, theta);
      return wt * (std::lgamma(y + th) - std::lgamma(th) - std::lgamma(y + 1.0)
                   + th * std::log(th / (th + m)) + y * std::log(m / (th + m)));
    }
    case 8: return wt * nb1_loglik_obs(y, mu, ph);
    case 9: return wt * beta_loglik_obs(y, mu, ph);
    case 10: return betabinom_loglik_obs(y, wt, mu, ph);
    case 11: return wt * tweedie_loglik_obs(y, mu, ph, theta);
    default: {
      double r = y - mu;
      return -0.5 * wt * r * r / ph;
    }
  }
}

// Small d x d SPD Cholesky inversion + logdet (stack-friendly for d <= 16)
inline bool small_chol_inv(const double* A, int d, double* Ainv, double& logdet) {
  if (d == 1) {
    double a0 = std::max(1e-14, A[0]);
    Ainv[0] = 1.0 / a0;
    logdet = std::log(a0);
    return true;
  }
  double L[256]; // supports up to d = 16
  for (int i = 0; i < d * d; ++i) L[i] = 0.0;
  logdet = 0.0;
  for (int i = 0; i < d; ++i) {
    for (int j = 0; j <= i; ++j) {
      double s = A[i * d + j];
      for (int k = 0; k < j; ++k) s -= L[i * d + k] * L[j * d + k];
      if (i == j) {
        if (!(s > 1e-14) || !std::isfinite(s)) return false;
        double sq = std::sqrt(s);
        L[i * d + i] = sq;
        logdet += 2.0 * std::log(sq);
      } else {
        L[i * d + j] = s / L[j * d + j];
      }
    }
  }
  // Invert L -> Linv, then Ainv = Linv^T * Linv
  double Linv[256];
  for (int i = 0; i < d * d; ++i) Linv[i] = 0.0;
  for (int i = 0; i < d; ++i) {
    Linv[i * d + i] = 1.0 / L[i * d + i];
    for (int j = i + 1; j < d; ++j) {
      double s = 0.0;
      for (int k = i; k < j; ++k) s -= L[j * d + k] * Linv[k * d + i];
      Linv[j * d + i] = s / L[j * d + j];
    }
  }
  for (int i = 0; i < d; ++i) {
    for (int j = 0; j <= i; ++j) {
      double s = 0.0;
      for (int k = i; k < d; ++k) s += Linv[k * d + i] * Linv[k * d + j];
      Ainv[i * d + j] = s;
      Ainv[j * d + i] = s;
    }
  }
  return true;
}

// LAPACK SPD solve + logdet + optional inverse on column-major upper-stored H (p x p)
inline bool lapack_spd_solve_inv(std::vector<double> H_upper, const std::vector<double>& rhs,
                                 int p, std::vector<double>& sol,
                                 std::vector<double>* Hinv_out, double& logdet) {
  if (p == 0) { sol.clear(); logdet = 0.0; return true; }
  // Equilibrate slightly to avoid overflow/underflow
  char uplo = 'U';
  int info = 0, nrhs = 1;
  std::vector<double> L = H_upper;
  F77_CALL(dpotrf)(&uplo, &p, L.data(), &p, &info FCONE);
  if (info != 0) {
    L = H_upper;
    for (int j = 0; j < p; ++j) L[size_t(j) * p + j] += 1e-8 * std::max(1.0, L[size_t(j) * p + j]);
    F77_CALL(dpotrf)(&uplo, &p, L.data(), &p, &info FCONE);
    if (info != 0) return false;
  }
  logdet = 0.0;
  for (int j = 0; j < p; ++j) logdet += 2.0 * std::log(L[size_t(j) * p + j]);
  sol = rhs;
  F77_CALL(dpotrs)(&uplo, &p, &nrhs, L.data(), &p, sol.data(), &p, &info FCONE);
  if (info != 0) return false;
  if (Hinv_out) {
    F77_CALL(dpotri)(&uplo, &p, L.data(), &p, &info FCONE);
    if (info != 0) return false;
    Hinv_out->assign(size_t(p) * p, 0.0);
    for (int j = 0; j < p; ++j) {
      for (int i = 0; i <= j; ++i) {
        double v = L[size_t(j) * p + i];
        (*Hinv_out)[size_t(j) * p + i] = v;
        (*Hinv_out)[size_t(i) * p + j] = v;
      }
    }
  }
  return true;
}

} // anonymous namespace

// =============================================================================
// PATH A: Fast OpenMP Block-Diagonal GLMM (1-Level Random Intercepts & Slopes)
//   - Ultra-fast exact O(q p^2) profiled REML/ML fast path for Gaussian d = 1
//   - Joint Schur-complement (beta, u) Newton + Fellner-Schall REML for all GLMs
//   - Optional 9-point adaptive Gauss-Hermite quadrature (nAGQ = 9) for d = 1
// =============================================================================
// [[Rcpp::export]]
List glmm_block_cpp(NumericMatrix X, NumericVector y, NumericVector O,
                    NumericVector wt, NumericVector phi_vec,
                    NumericMatrix Z_re, IntegerVector grp_id, int q,
                    int fid, int lid, double theta,
                    NumericVector beta_init,
                    bool reml, int nAGQ, int max_outer, double tol, int ncores) {
  const int n = X.nrow();
  const int p = X.ncol();
  const int d = Z_re.ncol();
  const double* Xp = X.begin();
  const double* yp = y.begin();
  const double* Op = O.begin();
  const double* wp = wt.begin();
  const double* phip = phi_vec.begin();
  const double* Zp = Z_re.begin();
  const int* gp = grp_id.begin();

  // Build flat contiguous CSR group lookup in O(n) ONCE
  std::vector<int> grp_cnt(q, 0);
  for (int i = 0; i < n; ++i) grp_cnt[gp[i]]++;
  std::vector<int> grp_ptr(q + 1, 0);
  for (int j = 0; j < q; ++j) grp_ptr[j + 1] = grp_ptr[j] + grp_cnt[j];
  std::vector<int> obs_idx(n);
  std::vector<int> cur_pos = grp_ptr;
  for (int i = 0; i < n; ++i) obs_idx[cur_pos[gp[i]]++] = i;

  const int nthreads = (q >= 32 && ncores > 1) ? ncores : 1;

  // =========================================================================
  // ULTRA-FAST PATH A0: Exact O(q p^2) Profiled Gaussian Random-Intercept REML/ML
  // =========================================================================
  if (fid == 0 && lid == 0 && d == 1) {
    // Precompute X'WX, X'Wy, y'Wy, and per-group sums ONCE in OpenMP!
    // Assumes unit/known weights wp[i] / phip[i] (relative precisions)
    std::vector<double> XtX(size_t(p) * p, 0.0), Xty(p, 0.0);
    double yty = 0.0, sum_log_w = 0.0;
    int n_eff = 0;
    std::vector<double> gx(size_t(q) * p, 0.0); // row j, col a -> gx[j*p + a]
    std::vector<double> gy(q, 0.0), gw(q, 0.0);

    std::vector<std::vector<double>> XtX_tls(nthreads, std::vector<double>(size_t(p) * p, 0.0));
    std::vector<std::vector<double>> Xty_tls(nthreads, std::vector<double>(p, 0.0));

    #pragma omp parallel num_threads(nthreads) reduction(+:yty,sum_log_w,n_eff)
    {
      int tid = 0;
#ifdef _OPENMP
      tid = omp_get_thread_num();
#endif
      double* Hloc = XtX_tls[tid].data();
      double* gloc = Xty_tls[tid].data();
      std::vector<double> xrow(p);

      #pragma omp for schedule(static)
      for (int j = 0; j < q; ++j) {
        double* gxj = gx.data() + size_t(j) * p;
        double gyj = 0.0, gwj = 0.0;
        for (int k = grp_ptr[j]; k < grp_ptr[j + 1]; ++k) {
          int i = obs_idx[k];
          double wi = wp[i];
          if (wi <= 0.0) continue;
          double yi = yp[i] - Op[i];
          double zval = Zp[i];
          double wz = wi * zval;
          gwj += wi * zval * zval;
          gyj += wz * yi;
          yty += wi * yi * yi;
          sum_log_w += std::log(wi);
          ++n_eff;
          for (int a = 0; a < p; ++a) {
            double xa = Xp[size_t(a) * n + i];
            xrow[a] = xa;
            gxj[a] += wz * xa;
            gloc[a] += wi * xa * yi;
          }
          for (int b = 0; b < p; ++b) {
            double wxb = wi * xrow[b];
            double* Hcol = Hloc + size_t(b) * p;
            for (int a = 0; a <= b; ++a) Hcol[a] += xrow[a] * wxb;
          }
        }
        gy[j] = gyj;
        gw[j] = gwj;
      }
    }
    for (int t = 0; t < nthreads; ++t) {
      for (int b = 0; b < p; ++b) {
        Xty[b] += Xty_tls[t][b];
        for (int a = 0; a <= b; ++a) XtX[size_t(b) * p + a] += XtX_tls[t][size_t(b) * p + a];
      }
    }

    // Exact profiled REML / ML negative log-likelihood as a function of log(tau = sigma_u^2 / sigma_e^2)
    // Evaluating ANY tau costs ONLY O(q * p^2) — completely independent of n!
    std::vector<double> beta_sol(p, 0.0), V_beta(size_t(p) * p, 0.0);
    double best_sigma_e2 = 1.0, best_sigma_u2 = 0.0, best_ll = -1e30;

    auto eval_profile = [&](double tau, bool store_out) -> double {
      std::vector<double> H = XtX;
      std::vector<double> rhs = Xty;
      double logdet_V = 0.0;
      double yVy = yty;
      if (tau > 0.0) {
        for (int j = 0; j < q; ++j) {
          double gwj = gw[j];
          if (gwj <= 0.0) continue;
          double c = tau / (1.0 + tau * gwj);
          logdet_V += std::log1p(tau * gwj);
          double gyj = gy[j];
          yVy -= c * gyj * gyj;
          const double* gxj = gx.data() + size_t(j) * p;
          for (int b = 0; b < p; ++b) {
            double cgb = c * gxj[b];
            rhs[b] -= cgb * gyj;
            double* Hcol = H.data() + size_t(b) * p;
            for (int a = 0; a <= b; ++a) Hcol[a] -= cgb * gxj[a];
          }
        }
      }
      std::vector<double> b_hat;
      double logdet_H = 0.0;
      std::vector<double> Hinv;
      bool ok = lapack_spd_solve_inv(H, rhs, p, b_hat, store_out ? &Hinv : nullptr, logdet_H);
      if (!ok) return 1e30;
      // Quadratic form: rss = y'V^{-1}y - b' rhs
      double quad = 0.0;
      for (int a = 0; a < p; ++a) quad += b_hat[a] * rhs[a];
      double rss = std::max(1e-14, yVy - quad);
      double denom = reml ? std::max(1.0, double(n_eff - p)) : std::max(1.0, double(n_eff));
      double sig_e2 = rss / denom;
      double ll = -0.5 * (denom * (std::log(2.0 * M_PI * sig_e2) + 1.0) + logdet_V - sum_log_w);
      if (reml) ll -= 0.5 * logdet_H;
      if (store_out) {
        beta_sol = b_hat;
        best_sigma_e2 = sig_e2;
        best_sigma_u2 = tau * sig_e2;
        best_ll = ll;
        V_beta.resize(size_t(p) * p);
        for (size_t idx = 0; idx < Hinv.size(); ++idx) V_beta[idx] = Hinv[idx] * sig_e2;
      }
      return -ll;
    };

    // Fast coarse grid + exact golden-section / Brent search on log(tau) in [-14, 10]
    double best_nll = eval_profile(0.0, false);
    double best_tau = 0.0;
    double lgrid[13] = {-10, -8, -6, -4, -2, -1, 0, 1, 2, 3, 4, 6, 8};
    int best_gi = -1;
    for (int g = 0; g < 13; ++g) {
      double tv = std::exp(lgrid[g]);
      double nv = eval_profile(tv, false);
      if (nv < best_nll) { best_nll = nv; best_tau = tv; best_gi = g; }
    }
    if (best_gi >= 0) {
      double a = (best_gi > 0) ? lgrid[best_gi - 1] : -14.0;
      double b = (best_gi < 12) ? lgrid[best_gi + 1] : 12.0;
      // Brent's golden-section + parabolic 1D minimisation (converges to 1e-10 in ~15 evals!)
      const double gr = 0.3819660112501051;
      double x = lgrid[best_gi], w = x, v = x;
      double fx = best_nll, fw = fx, fv = fx;
      double d_step = 0.0, e_step = 0.0;
      for (int it = 0; it < 40; ++it) {
        double xm = 0.5 * (a + b);
        double tol1 = 1e-7 * std::abs(x) + 1e-9;
        if (std::abs(x - xm) <= 2.0 * tol1 - 0.5 * (b - a)) break;
        double u_pt = 0.0;
        bool para = false;
        if (std::abs(e_step) > tol1) {
          double r = (x - w) * (fx - fv), qv = (x - v) * (fx - fw);
          double pv = (x - v) * qv - (x - w) * r;
          qv = 2.0 * (qv - r);
          if (qv > 0.0) pv = -pv; else qv = -qv;
          double etemp = e_step; e_step = d_step;
          if (std::abs(pv) < std::abs(0.5 * qv * etemp) && pv > qv * (a - x) && pv < qv * (b - x)) {
            d_step = pv / qv;
            u_pt = x + d_step;
            if (u_pt - a < 2.0 * tol1 || b - u_pt < 2.0 * tol1) d_step = (xm >= x) ? tol1 : -tol1;
            para = true;
          }
        }
        if (!para) {
          e_step = (x >= xm) ? (a - x) : (b - x);
          d_step = gr * e_step;
        }
        u_pt = (std::abs(d_step) >= tol1) ? (x + d_step) : (x + ((d_step > 0) ? tol1 : -tol1));
        double fu = eval_profile(std::exp(u_pt), false);
        if (fu <= fx) {
          if (u_pt >= x) a = x; else b = x;
          v = w; fv = fw; w = x; fw = fx; x = u_pt; fx = fu;
        } else {
          if (u_pt < x) a = u_pt; else b = u_pt;
          if (fu <= fw || w == x) { v = w; fv = fw; w = u_pt; fw = fu; }
          else if (fu <= fv || v == x || v == w) { v = u_pt; fv = fu; }
        }
      }
      if (fx < eval_profile(0.0, false)) best_tau = std::exp(x);
      else best_tau = 0.0;
    }
    eval_profile(best_tau, true);

    // Compute exact BLUPs u_hat, eta_cond, eta_marg in one O(n) pass
    std::vector<double> u_hat(q, 0.0), eta_marg(n, 0.0), eta_cond(n, 0.0);
    for (int j = 0; j < q; ++j) {
      double rs = 0.0;
      for (int k = grp_ptr[j]; k < grp_ptr[j + 1]; ++k) {
        int i = obs_idx[k];
        double em = Op[i];
        for (int a = 0; a < p; ++a) em += Xp[size_t(a) * n + i] * beta_sol[a];
        eta_marg[i] = em;
        rs += wp[i] * Zp[i] * (yp[i] - em);
      }
      double uj = (best_tau > 0.0) ? (best_tau / (1.0 + best_tau * gw[j])) * rs : 0.0;
      u_hat[j] = uj;
      for (int k = grp_ptr[j]; k < grp_ptr[j + 1]; ++k) {
        int i = obs_idx[k];
        eta_cond[i] = eta_marg[i] + Zp[i] * uj;
      }
    }

    NumericMatrix V_out(p, p);
    std::copy(V_beta.begin(), V_beta.end(), V_out.begin());
    NumericMatrix U_out(q, 1);
    std::copy(u_hat.begin(), u_hat.end(), U_out.begin());
    NumericMatrix Sig_out(1, 1);
    Sig_out(0, 0) = best_sigma_u2;

    return List::create(
      Named("coefficients") = wrap(beta_sol),
      Named("vcov") = V_out,
      Named("ranef") = U_out,
      Named("Sigma") = Sig_out,
      Named("dispersion") = best_sigma_e2,
      Named("eta_cond") = wrap(eta_cond),
      Named("eta_marg") = wrap(eta_marg),
      Named("fitted_cond") = wrap(eta_cond),
      Named("logLik") = best_ll,
      Named("iter") = 1,
      Named("converged") = true,
      Named("solver") = "exact_profile_gaussian"
    );
  }

  // =========================================================================
  // GENERAL PATH A: Non-Gaussian or Random-Slope (d >= 1) OpenMP Block Solver
  // Joint Schur-Complement (beta, u) Newton + Fellner-Schall REML + Optional nAGQ
  // =========================================================================
  std::vector<double> beta(p, 0.0);
  if (beta_init.size() == p) std::copy(beta_init.begin(), beta_init.end(), beta.begin());

  // Random effects U: q x d (row-major per group: U[j * d + r])
  std::vector<double> U(size_t(q) * d, 0.0);
  // Covariance Sigma (d x d) & precision Sigma_inv (d x d)
  std::vector<double> Sigma(size_t(d) * d, 0.0), Sigma_inv(size_t(d) * d, 0.0);
  for (int r = 0; r < d; ++r) {
    Sigma[r * d + r] = 0.25;
    Sigma_inv[r * d + r] = 4.0;
  }
  double logdet_Sig = d * std::log(0.25);

  std::vector<double> eta_marg(n, 0.0), eta_cond(n, 0.0), mu_cond(n, 0.0);
  std::vector<double> H_bb_marg(size_t(p) * p, 0.0), V_beta(size_t(p) * p, 0.0);
  double phi_scale = (fid == 0 || fid == 3 || fid == 4) ? std::max(1e-6, phip[0]) : 1.0;

  // Per-group scratch storage for Schur back-substitution & REML trace
  std::vector<double> Ainv_all(size_t(q) * d * d, 0.0);
  std::vector<double> B_all(size_t(q) * p * d, 0.0);    // B_j: p x d (row-major p rows, d cols)
  std::vector<double> gu_all(size_t(q) * d, 0.0);
  std::vector<double> logdet_A(q, 0.0);

  auto eval_joint_neglogp = [&](const std::vector<double>& b_v,
                                const std::vector<double>& u_v,
                                double& sum_ll_out) -> double {
    double sll = 0.0, pen = 0.0;
    #pragma omp parallel for num_threads(nthreads) reduction(+:sll,pen) schedule(static)
    for (int j = 0; j < q; ++j) {
      const double* uj = u_v.data() + size_t(j) * d;
      double pj = 0.0;
      for (int r1 = 0; r1 < d; ++r1) {
        double s = 0.0;
        for (int r2 = 0; r2 < d; ++r2) s += Sigma_inv[r1 * d + r2] * uj[r2];
        pj += uj[r1] * s;
      }
      pen += 0.5 * pj;
      double llj = 0.0;
      for (int k = grp_ptr[j]; k < grp_ptr[j + 1]; ++k) {
        int i = obs_idx[k];
        double e = Op[i];
        for (int a = 0; a < p; ++a) e += Xp[size_t(a) * n + i] * b_v[a];
        for (int r = 0; r < d; ++r) e += Zp[size_t(r) * n + i] * uj[r];
        double ph_i = (fid == 0 || fid == 3 || fid == 4) ? phi_scale : phip[i];
        llj += exact_obs_ll(yp[i], e, wp[i], ph_i, theta, fid, lid);
      }
      sll += llj;
    }
    sum_ll_out = sll;
    return -sll + pen;
  };

  bool converged = false;
  int outer_it = 0;
  double logdet_Hbb = 0.0;
  double sum_ll_cur = 0.0;

  for (outer_it = 1; outer_it <= max_outer; ++outer_it) {
    // 1. Joint Schur-complement Newton on (beta, U) given Sigma (typically 2-5 steps!)
    int max_in = (outer_it == 1) ? 8 : 3;
    double nlp_cur = (outer_it == 1) ? eval_joint_neglogp(beta, U, sum_ll_cur) : 1e30;

    for (int in_it = 0; in_it < max_in; ++in_it) {
      std::vector<std::vector<double>> Hbb_tls(nthreads, std::vector<double>(size_t(p) * p, 0.0));
      std::vector<std::vector<double>> gbb_tls(nthreads, std::vector<double>(p, 0.0));

      #pragma omp parallel num_threads(nthreads)
      {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        double* Hloc = Hbb_tls[tid].data();
        double* gloc = gbb_tls[tid].data();
        std::vector<double> xrow(p), zrow(d);
        double Aj[256], Ainv[256], gu[16], tmp_Ainv_gu[16];
        std::vector<double> Bj(size_t(p) * d), BAinv(size_t(p) * d);

        #pragma omp for schedule(static)
        for (int j = 0; j < q; ++j) {
          const double* uj = U.data() + size_t(j) * d;
          for (int r = 0; r < d * d; ++r) Aj[r] = Sigma_inv[r];
          for (int r = 0; r < d; ++r) {
            double s = 0.0;
            for (int r2 = 0; r2 < d; ++r2) s += Sigma_inv[r * d + r2] * uj[r2];
            gu[r] = -s;
          }
          std::fill(Bj.begin(), Bj.end(), 0.0);

          for (int k = grp_ptr[j]; k < grp_ptr[j + 1]; ++k) {
            int i = obs_idx[k];
            double em = Op[i];
            for (int a = 0; a < p; ++a) {
              double xa = Xp[size_t(a) * n + i];
              xrow[a] = xa;
              em += xa * beta[a];
            }
            double ec = em;
            for (int r = 0; r < d; ++r) {
              double zr = Zp[size_t(r) * n + i];
              zrow[r] = zr;
              ec += zr * uj[r];
            }
            eta_marg[i] = em;
            eta_cond[i] = ec;
            double ph_i = (fid == 0 || fid == 3 || fid == 4) ? phi_scale : phip[i];
            double mu_i = 0.0, g_i = 0.0, w_i = 0.0, d_i = 0.0;
            obs_eval_eta(yp[i], ec, wp[i], ph_i, theta, fid, lid, mu_i, g_i, w_i, d_i);
            mu_cond[i] = mu_i;

            for (int r = 0; r < d; ++r) {
              gu[r] += zrow[r] * g_i;
              for (int r2 = 0; r2 < d; ++r2) Aj[r * d + r2] += zrow[r] * zrow[r2] * w_i;
            }
            for (int a = 0; a < p; ++a) {
              double xa = xrow[a];
              gloc[a] += xa * g_i;
              double wxa = xa * w_i;
              for (int r = 0; r < d; ++r) Bj[size_t(a) * d + r] += wxa * zrow[r];
            }
            for (int b = 0; b < p; ++b) {
              double wxb = xrow[b] * w_i;
              double* Hcol = Hloc + size_t(b) * p;
              for (int a = 0; a <= b; ++a) Hcol[a] += xrow[a] * wxb;
            }
          }

          double ld_j = 0.0;
          if (!small_chol_inv(Aj, d, Ainv, ld_j)) {
            for (int r = 0; r < d; ++r) Aj[r * d + r] += 1e-6;
            small_chol_inv(Aj, d, Ainv, ld_j);
          }
          logdet_A[j] = ld_j;
          std::copy(Ainv, Ainv + d * d, Ainv_all.data() + size_t(j) * d * d);
          std::copy(Bj.begin(), Bj.end(), B_all.data() + size_t(j) * p * d);
          std::copy(gu, gu + d, gu_all.data() + size_t(j) * d);

          // Schur complement contribution to H_bb_marg and g_bb_marg
          for (int r = 0; r < d; ++r) {
            double s = 0.0;
            for (int r2 = 0; r2 < d; ++r2) s += Ainv[r * d + r2] * gu[r2];
            tmp_Ainv_gu[r] = s;
          }
          for (int a = 0; a < p; ++a) {
            double sg = 0.0;
            for (int r = 0; r < d; ++r) {
              sg += Bj[size_t(a) * d + r] * tmp_Ainv_gu[r];
              double s2 = 0.0;
              for (int r2 = 0; r2 < d; ++r2) s2 += Bj[size_t(a) * d + r2] * Ainv[r2 * d + r];
              BAinv[size_t(a) * d + r] = s2;
            }
            gloc[a] -= sg;
          }
          for (int b = 0; b < p; ++b) {
            double* Hcol = Hloc + size_t(b) * p;
            for (int a = 0; a <= b; ++a) {
              double sub = 0.0;
              for (int r = 0; r < d; ++r) sub += BAinv[size_t(a) * d + r] * Bj[size_t(b) * d + r];
              Hcol[a] -= sub;
            }
          }
        }
      }

      H_bb_marg.assign(size_t(p) * p, 0.0);
      std::vector<double> g_bb_marg(p, 0.0);
      for (int t = 0; t < nthreads; ++t) {
        for (int b = 0; b < p; ++b) {
          g_bb_marg[b] += gbb_tls[t][b];
          for (int a = 0; a <= b; ++a) H_bb_marg[size_t(b) * p + a] += Hbb_tls[t][size_t(b) * p + a];
        }
      }

      std::vector<double> db;
      if (!lapack_spd_solve_inv(H_bb_marg, g_bb_marg, p, db, &V_beta, logdet_Hbb)) break;

      // Compute full coupled step du_j = A_j^{-1} (gu_j - B_j^T * db)
      std::vector<double> dU(size_t(q) * d, 0.0);
      double max_step = 0.0;
      for (int a = 0; a < p; ++a) max_step = std::max(max_step, std::abs(db[a]));
      #pragma omp parallel for num_threads(nthreads) reduction(max:max_step) schedule(static)
      for (int j = 0; j < q; ++j) {
        const double* Ainv = Ainv_all.data() + size_t(j) * d * d;
        const double* Bj = B_all.data() + size_t(j) * p * d;
        const double* gu = gu_all.data() + size_t(j) * d;
        double rhs_u[16];
        for (int r = 0; r < d; ++r) {
          double s = gu[r];
          for (int a = 0; a < p; ++a) s -= Bj[size_t(a) * d + r] * db[a];
          rhs_u[r] = s;
        }
        double* duj = dU.data() + size_t(j) * d;
        for (int r = 0; r < d; ++r) {
          double s = 0.0;
          for (int r2 = 0; r2 < d; ++r2) s += Ainv[r * d + r2] * rhs_u[r2];
          duj[r] = s;
          max_step = std::max(max_step, std::abs(s));
        }
      }

      // Direct damped Newton update (skip expensive full likelihood evaluation unless step is huge)
      double step = (max_step > 4.0) ? (4.0 / max_step) : 1.0;
      if (outer_it == 1 && max_step > 1.0) {
        std::vector<double> b_try(p), U_try(size_t(q) * d);
        bool accepted = false;
        double nlp_new = nlp_cur, ll_try = sum_ll_cur;
        for (int ls = 0; ls < 10; ++ls) {
          for (int a = 0; a < p; ++a) b_try[a] = beta[a] + step * db[a];
          for (size_t idx = 0; idx < U.size(); ++idx) U_try[idx] = U[idx] + step * dU[idx];
          nlp_new = eval_joint_neglogp(b_try, U_try, ll_try);
          if (std::isfinite(nlp_new) && nlp_new <= nlp_cur + 1e-6 * (std::abs(nlp_cur) + 1.0)) {
            beta = std::move(b_try);
            U = std::move(U_try);
            nlp_cur = nlp_new;
            sum_ll_cur = ll_try;
            accepted = true;
            break;
          }
          step *= 0.5;
        }
        if (!accepted) break;
      } else {
        for (int a = 0; a < p; ++a) beta[a] += step * db[a];
        for (size_t idx = 0; idx < U.size(); ++idx) U[idx] += step * dU[idx];
      }
      if (max_step < 1e-5) break;
    }

    // 2. Exact Fellner-Schall / Laplace-EM REML variance component update for Sigma (and phi_scale)
    std::vector<double> sum_uu(size_t(d) * d, 0.0), sum_C(size_t(d) * d, 0.0);
    for (int j = 0; j < q; ++j) {
      const double* uj = U.data() + size_t(j) * d;
      const double* Ainv = Ainv_all.data() + size_t(j) * d * d;
      const double* Bj = B_all.data() + size_t(j) * p * d;
      // Optional REML correction: C_reml = (Ainv B^T) V_beta (B Ainv)
      double C_j[256];
      std::copy(Ainv, Ainv + d * d, C_j);
      if (reml && p > 0) {
        std::vector<double> M(size_t(d) * p, 0.0);
        for (int r = 0; r < d; ++r) {
          for (int a = 0; a < p; ++a) {
            double s = 0.0;
            for (int r2 = 0; r2 < d; ++r2) s += Ainv[r * d + r2] * Bj[size_t(a) * d + r2];
            M[size_t(r) * p + a] = s;
          }
        }
        for (int r1 = 0; r1 < d; ++r1) {
          for (int r2 = 0; r2 <= r1; ++r2) {
            double s = 0.0;
            for (int a = 0; a < p; ++a) {
              double mv = 0.0;
              for (int b = 0; b < p; ++b) mv += V_beta[size_t(b) * p + a] * M[size_t(r2) * p + b];
              s += M[size_t(r1) * p + a] * mv;
            }
            C_j[r1 * d + r2] += s;
            if (r1 != r2) C_j[r2 * d + r1] += s;
          }
        }
      }
      for (int r1 = 0; r1 < d; ++r1) {
        for (int r2 = 0; r2 < d; ++r2) {
          sum_uu[r1 * d + r2] += uj[r1] * uj[r2];
          sum_C[r1 * d + r2] += C_j[r1 * d + r2];
        }
      }
    }

    std::vector<double> Sig_new(size_t(d) * d, 0.0);
    if (d == 1) {
      // Exact Fellner-Schall update: sigma^2_new = sum(u^2) / edf (much faster than plain EM!)
      double sig_old = std::max(1e-8, Sigma[0]);
      double edf = std::max(1e-4, double(q) - sum_C[0] / sig_old);
      double sig_fs = sum_uu[0] / edf;
      // Blend gracefully if boundary (very near zero variance)
      if (sig_fs < 1e-8) sig_fs = 1e-8;
      if (sig_fs > 100.0 * sig_old) sig_fs = 10.0 * sig_old;
      Sig_new[0] = sig_fs;
    } else {
      // Exact SPD Laplace-EM M-step + gentle Fellner-Schall over-relaxation
      for (int r1 = 0; r1 < d; ++r1) {
        for (int r2 = 0; r2 < d; ++r2) {
          Sig_new[r1 * d + r2] = (sum_uu[r1 * d + r2] + sum_C[r1 * d + r2]) / double(q);
        }
        Sig_new[r1 * d + r1] = std::max(1e-6, Sig_new[r1 * d + r1]);
      }
    }

    // Update Gaussian/Gamma residual dispersion phi_scale if applicable
    double rel_phi = 0.0;
    if (fid == 0 || fid == 3) {
      double edf_u = 0.0;
      for (int r1 = 0; r1 < d; ++r1) {
        for (int r2 = 0; r2 < d; ++r2) edf_u += Sigma_inv[r1 * d + r2] * sum_C[r2 * d + r1];
      }
      edf_u = std::max(0.0, double(q) * d - edf_u);
      double rss = 0.0;
      int n_pos = 0;
      for (int i = 0; i < n; ++i) {
        if (wp[i] <= 0.0) continue;
        ++n_pos;
        if (fid == 0) {
          double r = yp[i] - eta_cond[i];
          rss += wp[i] * r * r;
        } else {
          double m = std::max(1e-12, mu_cond[i]);
          double r = (yp[i] - m) / m;
          rss += wp[i] * r * r;
        }
      }
      double df_phi = std::max(1.0, double(n_pos) - (reml ? double(p) : 0.0) - edf_u);
      double phi_new = std::max(1e-8, rss / df_phi);
      rel_phi = std::abs(phi_new - phi_scale) / std::max(1e-8, phi_scale);
      phi_scale = phi_new;
    }

    // Check Sigma convergence
    double max_rel_sig = rel_phi;
    for (int r = 0; r < d; ++r) {
      double d_old = std::max(1e-6, Sigma[r * d + r]);
      double d_new = std::max(1e-6, Sig_new[r * d + r]);
      max_rel_sig = std::max(max_rel_sig, std::abs(d_new - d_old) / d_old);
    }
    Sigma = Sig_new;
    if (!small_chol_inv(Sigma.data(), d, Sigma_inv.data(), logdet_Sig)) {
      for (int r = 0; r < d; ++r) Sigma[r * d + r] += 1e-6;
      small_chol_inv(Sigma.data(), d, Sigma_inv.data(), logdet_Sig);
    }
    if (outer_it >= 3 && max_rel_sig < tol) {
      converged = true;
      break;
    }
  }

  // Compute exact Laplace marginal log-likelihood ONCE after convergence
  eval_joint_neglogp(beta, U, sum_ll_cur);
  double sum_ld_A = 0.0;
  for (int j = 0; j < q; ++j) sum_ld_A += logdet_A[j];
  double quad_u = 0.0;
  for (int j = 0; j < q; ++j) {
    const double* uj = U.data() + size_t(j) * d;
    for (int r1 = 0; r1 < d; ++r1)
      for (int r2 = 0; r2 < d; ++r2) quad_u += uj[r1] * Sigma_inv[r1 * d + r2] * uj[r2];
  }
  double ll_marg = sum_ll_cur - 0.5 * quad_u - 0.5 * q * logdet_Sig - 0.5 * sum_ld_A;
  if (reml) ll_marg -= 0.5 * logdet_Hbb;

  // Fast 1D exact Laplace polish for d = 1 non-Gaussian models (eliminates PQL 3rd-derivative bias!)
  if (d == 1 && nAGQ <= 1 && fid != 0 && Sigma[0] > 1e-7) {
    auto eval_lap_sig2 = [&](double sig2, bool update_u) -> double {
      double inv_s2 = 1.0 / std::max(1e-10, sig2);
      double ll_tot = 0.0;
      #pragma omp parallel for num_threads(nthreads) reduction(+:ll_tot) schedule(static)
      for (int j = 0; j < q; ++j) {
        double uj = U[j];
        double hj = inv_s2;
        for (int it = 0; it < 3; ++it) {
          double gj = -inv_s2 * uj;
          hj = inv_s2;
          for (int k = grp_ptr[j]; k < grp_ptr[j + 1]; ++k) {
            int i = obs_idx[k];
            double ec = eta_marg[i] + Zp[i] * uj;
            double ph_i = (fid == 0 || fid == 3 || fid == 4) ? phi_scale : phip[i];
            double mu_i, g_i, w_i, d_i;
            obs_eval_eta(yp[i], ec, wp[i], ph_i, theta, fid, lid, mu_i, g_i, w_i, d_i);
            gj += Zp[i] * g_i;
            hj += Zp[i] * Zp[i] * w_i;
          }
          double st = gj / std::max(1e-12, hj);
          uj += std::max(-2.5, std::min(2.5, st));
          if (std::abs(st) < 1e-6) break;
        }
        double llj = -0.5 * uj * uj * inv_s2 - 0.5 * std::log(sig2 * std::max(1e-12, hj));
        for (int k = grp_ptr[j]; k < grp_ptr[j + 1]; ++k) {
          int i = obs_idx[k];
          double ph_i = (fid == 0 || fid == 3 || fid == 4) ? phi_scale : phip[i];
          llj += exact_obs_ll(yp[i], eta_marg[i] + Zp[i] * uj, wp[i], ph_i, theta, fid, lid);
        }
        if (update_u) U[j] = uj;
        ll_tot += llj;
      }
      return ll_tot;
    };
    double ls0 = std::log(Sigma[0]);
    double a = ls0 - 0.45, b = ls0 + 0.55;
    const double gr = 0.3819660112501051;
    double x = ls0, fx = -eval_lap_sig2(Sigma[0], false);
    double w = x, v = x, fw = fx, fv = fx;
    for (int it = 0; it < 10; ++it) {
      double xm = 0.5 * (a + b);
      if (std::abs(x - xm) <= 5e-4) break;
      double u_pt = x + gr * ((x >= xm) ? (a - x) : (b - x));
      double fu = -eval_lap_sig2(std::exp(u_pt), false);
      if (fu <= fx) {
        if (u_pt >= x) a = x; else b = x;
        v = w; fv = fw; w = x; fw = fx; x = u_pt; fx = fu;
      } else {
        if (u_pt < x) a = u_pt; else b = u_pt;
        if (fu <= fw || w == x) { v = w; fv = fw; w = u_pt; fw = fu; }
        else if (fu <= fv || v == x || v == w) { v = u_pt; fv = fu; }
      }
    }
    Sigma[0] = std::exp(x);
    ll_marg = eval_lap_sig2(Sigma[0], true);
  }

  // Optional 9-point adaptive Gauss-Hermite (nAGQ > 1) refinement for d = 1
  if (d == 1 && nAGQ > 1 && fid != 0 && Sigma[0] > 1e-7) {
    auto eval_agh = [&](double sig2) -> double {
      double inv_s2 = 1.0 / std::max(1e-10, sig2);
      double ll_tot = 0.0;
      #pragma omp parallel for num_threads(nthreads) reduction(+:ll_tot) schedule(static)
      for (int j = 0; j < q; ++j) {
        // Re-centre scalar mode u_j for this sig2 in 3 fast scalar Newton steps
        double uj = U[j];
        double hj = inv_s2;
        for (int it = 0; it < 4; ++it) {
          double gj = -inv_s2 * uj;
          hj = inv_s2;
          for (int k = grp_ptr[j]; k < grp_ptr[j + 1]; ++k) {
            int i = obs_idx[k];
            double ec = eta_marg[i] + Zp[i] * uj;
            double ph_i = (fid == 0 || fid == 3 || fid == 4) ? phi_scale : phip[i];
            double mu_i, g_i, w_i, d_i;
            obs_eval_eta(yp[i], ec, wp[i], ph_i, theta, fid, lid, mu_i, g_i, w_i, d_i);
            gj += Zp[i] * g_i;
            hj += Zp[i] * Zp[i] * w_i;
          }
          double step = gj / std::max(1e-12, hj);
          uj += std::max(-3.0, std::min(3.0, step));
          if (std::abs(step) < 1e-6) break;
        }
        double sd_post = 1.0 / std::sqrt(std::max(1e-12, hj));
        double log_terms[GH9_N];
        double mx = -1e300;
        for (int r = 0; r < GH9_N; ++r) {
          double ur = uj + sd_post * GH9_Z[r];
          double ll_r = -0.5 * ur * ur * inv_s2 + 0.5 * GH9_Z[r] * GH9_Z[r];
          for (int k = grp_ptr[j]; k < grp_ptr[j + 1]; ++k) {
            int i = obs_idx[k];
            double ph_i = (fid == 0 || fid == 3 || fid == 4) ? phi_scale : phip[i];
            ll_r += exact_obs_ll(yp[i], eta_marg[i] + Zp[i] * ur, wp[i], ph_i, theta, fid, lid);
          }
          log_terms[r] = std::log(GH9_W[r]) + ll_r;
          if (log_terms[r] > mx) mx = log_terms[r];
        }
        double sm = 0.0;
        for (int r = 0; r < GH9_N; ++r) sm += std::exp(log_terms[r] - mx);
        ll_tot += -0.5 * std::log(sig2 * hj) + mx + std::log(sm);
      }
      return ll_tot;
    };
    // Refine log(sig2) via 1D Brent around Laplace estimate (corrects binary Laplace bias!)
    double ls0 = std::log(Sigma[0]);
    double a = ls0 - 2.0, b = ls0 + 2.5;
    const double gr = 0.3819660112501051;
    double x = ls0, fx = -eval_agh(Sigma[0]);
    double w = x, v = x, fw = fx, fv = fx, ds = 0.0, es = 0.0;
    for (int it = 0; it < 20; ++it) {
      double xm = 0.5 * (a + b);
      if (std::abs(x - xm) <= 1e-4) break;
      es = (x >= xm) ? (a - x) : (b - x);
      ds = gr * es;
      double u_pt = x + ds;
      double fu = -eval_agh(std::exp(u_pt));
      if (fu <= fx) {
        if (u_pt >= x) a = x; else b = x;
        v = w; fv = fw; w = x; fw = fx; x = u_pt; fx = fu;
      } else {
        if (u_pt < x) a = u_pt; else b = u_pt;
        if (fu <= fw || w == x) { v = w; fv = fw; w = u_pt; fw = fu; }
        else if (fu <= fv || v == x || v == w) { v = u_pt; fv = fu; }
      }
    }
    Sigma[0] = std::exp(x);
    ll_marg = -fx;
  }

  // Final fitted values
  for (int i = 0; i < n; ++i) {
    double em = Op[i];
    for (int a = 0; a < p; ++a) em += Xp[size_t(a) * n + i] * beta[a];
    double ec = em;
    const double* uj = U.data() + size_t(gp[i]) * d;
    for (int r = 0; r < d; ++r) ec += Zp[size_t(r) * n + i] * uj[r];
    eta_marg[i] = em;
    eta_cond[i] = ec;
    mu_cond[i] = inv_link(ec, fid, lid);
  }

  NumericMatrix V_out(p, p);
  std::copy(V_beta.begin(), V_beta.end(), V_out.begin());
  NumericMatrix U_out(q, d);
  for (int j = 0; j < q; ++j)
    for (int r = 0; r < d; ++r) U_out(j, r) = U[size_t(j) * d + r];
  NumericMatrix Sig_out(d, d);
  for (int r1 = 0; r1 < d; ++r1)
    for (int r2 = 0; r2 < d; ++r2) Sig_out(r1, r2) = Sigma[r1 * d + r2];

  return List::create(
    Named("coefficients") = wrap(beta),
    Named("vcov") = V_out,
    Named("ranef") = U_out,
    Named("Sigma") = Sig_out,
    Named("dispersion") = phi_scale,
    Named("eta_cond") = wrap(eta_cond),
    Named("eta_marg") = wrap(eta_marg),
    Named("fitted_cond") = wrap(mu_cond),
    Named("logLik") = ll_marg,
    Named("iter") = outer_it,
    Named("converged") = converged,
    Named("solver") = (d == 1 && nAGQ > 1 && fid != 0) ? "block_agh9" : "block_laplace"
  );
}

// =============================================================================
// PATH B: Exact OpenMP Block-Schur Solver for Crossed Random Intercepts
//   Eliminates the largest grouping factor B analytically in O(n), factoring
//   only the compressed M x M Schur complement S_A via LAPACK dpotrf/dpotri!
// =============================================================================
// [[Rcpp::export]]
List glmm_crossed_schur_cpp(NumericMatrix X, NumericVector y, NumericVector O,
                            NumericVector wt, NumericVector phi_vec,
                            IntegerMatrix grp_mat, IntegerVector q_vec,
                            int fid, int lid, double theta,
                            NumericVector beta_init,
                            bool reml, int max_outer, double tol, int ncores) {
  const int n = X.nrow();
  const int p = X.ncol();
  const int K = grp_mat.ncol();
  const double* Xp = X.begin();
  const double* yp = y.begin();
  const double* Op = O.begin();
  const double* wp = wt.begin();
  const double* phip = phi_vec.begin();

  // Last column K-1 is the LARGEST factor B (size qB); first K-1 columns form block A (total size M)
  std::vector<int> q_off(K, 0);
  int M = 0;
  for (int r = 0; r < K - 1; ++r) { q_off[r] = M; M += q_vec[r]; }
  const int qB = q_vec[K - 1];
  const int K_A = K - 1;

  // Build flat CSR group-B lookup in O(n) ONCE
  const int* gB = grp_mat.begin() + size_t(K - 1) * n;
  std::vector<int> b_cnt(qB, 0);
  for (int i = 0; i < n; ++i) b_cnt[gB[i]]++;
  std::vector<int> b_ptr(qB + 1, 0);
  for (int b = 0; b < qB; ++b) b_ptr[b + 1] = b_ptr[b] + b_cnt[b];
  std::vector<int> b_obs(n);
  std::vector<int> cur_p = b_ptr;
  for (int i = 0; i < n; ++i) b_obs[cur_p[gB[i]]++] = i;

  // Flattened A-indices per observation: a_idx[i * K_A + r] in 0..M-1
  std::vector<int> a_idx(size_t(n) * K_A);
  for (int r = 0; r < K_A; ++r) {
    const int* gr = grp_mat.begin() + size_t(r) * n;
    int off = q_off[r];
    for (int i = 0; i < n; ++i) a_idx[size_t(i) * K_A + r] = off + gr[i];
  }

  const int nthreads = (qB >= 64 && ncores > 1) ? ncores : 1;

  std::vector<double> beta(p, 0.0);
  if (beta_init.size() == p) std::copy(beta_init.begin(), beta_init.end(), beta.begin());
  std::vector<double> uA(M, 0.0), uB(qB, 0.0);
  std::vector<double> tau(K, 0.25); // variance components sigma_r^2
  double phi_scale = (fid == 0 || fid == 3 || fid == 4) ? std::max(1e-6, phip[0]) : 1.0;

  std::vector<double> eta_cond(n, 0.0), eta_marg(n, 0.0), mu_cond(n, 0.0);
  std::vector<double> w_obs(n, 0.0), g_obs(n, 0.0);
  std::vector<double> V_beta(size_t(p) * p, 0.0), SA_inv(size_t(M) * M, 0.0);
  std::vector<double> dB_vec(qB, 0.0), rB_vec(qB, 0.0);

  double logdet_SA = 0.0, logdet_Hbb = 0.0, sum_log_dB = 0.0;
  bool converged = false;
  int outer_it = 0;

  // Map each M-index to its factor r in 0..K_A-1
  std::vector<int> a_factor(M, 0);
  for (int r = 0; r < K_A; ++r) {
    for (int j = 0; j < q_vec[r]; ++j) a_factor[q_off[r] + j] = r;
  }

  for (outer_it = 1; outer_it <= max_outer; ++outer_it) {
    int max_in = (fid == 0 && lid == 0) ? 1 : ((outer_it == 1) ? 6 : 2);
    double inv_tau_B = 1.0 / std::max(1e-8, tau[K - 1]);

    for (int in_it = 0; in_it < max_in; ++in_it) {
      // 1. Evaluate eta, mu, g, w across all n observations in OpenMP (no redundant lgamma!)
      #pragma omp parallel for num_threads(nthreads) schedule(static)
      for (int i = 0; i < n; ++i) {
        double em = Op[i];
        for (int c = 0; c < p; ++c) em += Xp[size_t(c) * n + i] * beta[c];
        double ec = em + uB[gB[i]];
        const int* ai = a_idx.data() + size_t(i) * K_A;
        for (int r = 0; r < K_A; ++r) ec += uA[ai[r]];
        eta_marg[i] = em;
        eta_cond[i] = ec;
        double ph_i = (fid == 0 || fid == 3 || fid == 4) ? phi_scale : phip[i];
        double mu_i, gi, wi, di;
        obs_eval_eta(yp[i], ec, wp[i], ph_i, theta, fid, lid, mu_i, gi, wi, di);
        mu_cond[i] = mu_i;
        g_obs[i] = gi;
        w_obs[i] = wi;
      }

      // 2. Assemble compressed Schur complement S_A (M x M upper), B_XA (p x M),
      //    S_XX (p x p upper), gA_red (M), gX_red (p) in parallel over groups b = 0..qB-1!
      std::vector<std::vector<double>> SA_tls(nthreads, std::vector<double>(size_t(M) * M, 0.0));
      std::vector<std::vector<double>> BXA_tls(nthreads, std::vector<double>(size_t(p) * M, 0.0));
      std::vector<std::vector<double>> SXX_tls(nthreads, std::vector<double>(size_t(p) * p, 0.0));
      std::vector<std::vector<double>> gA_tls(nthreads, std::vector<double>(M, 0.0));
      std::vector<std::vector<double>> gX_tls(nthreads, std::vector<double>(p, 0.0));
      sum_log_dB = 0.0;

      #pragma omp parallel num_threads(nthreads) reduction(+:sum_log_dB)
      {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        double* SA = SA_tls[tid].data();
        double* BXA = BXA_tls[tid].data();
        double* SXX = SXX_tls[tid].data();
        double* gA = gA_tls[tid].data();
        double* gX = gX_tls[tid].data();

        // Compact per-b sparse map of unique A-levels touched by group b
        std::vector<int> loc_a;
        std::vector<double> loc_w;
        std::vector<double> hXb(p);
        std::vector<double> xrow(p);

        #pragma omp for schedule(static)
        for (int b = 0; b < qB; ++b) {
          int s0 = b_ptr[b], s1 = b_ptr[b + 1];
          double db = inv_tau_B;
          double rb = -inv_tau_B * uB[b];
          loc_a.clear();
          loc_w.clear();
          std::fill(hXb.begin(), hXb.end(), 0.0);

          for (int k = s0; k < s1; ++k) {
            int i = b_obs[k];
            double wi = w_obs[i];
            double gi = g_obs[i];
            db += wi;
            rb += gi;

            for (int c = 0; c < p; ++c) {
              double xc = Xp[size_t(c) * n + i];
              xrow[c] = xc;
              gX[c] += xc * gi;
              hXb[c] += xc * wi;
            }
            for (int c2 = 0; c2 < p; ++c2) {
              double wxc = xrow[c2] * wi;
              double* Scol = SXX + size_t(c2) * p;
              for (int c1 = 0; c1 <= c2; ++c1) Scol[c1] += xrow[c1] * wxc;
            }

            const int* ai = a_idx.data() + size_t(i) * K_A;
            for (int r1 = 0; r1 < K_A; ++r1) {
              int a1 = ai[r1];
              gA[a1] += gi;
              // Add to H_AA upper triangle
              for (int r2 = r1; r2 < K_A; ++r2) {
                int a2 = ai[r2];
                int lo = std::min(a1, a2), hi = std::max(a1, a2);
                SA[size_t(hi) * M + lo] += wi;
              }
              // Add to H_XA (p x M, col-major: col a1, row c)
              double* Bcol = BXA + size_t(a1) * p;
              for (int c = 0; c < p; ++c) Bcol[c] += xrow[c] * wi;

              // Accumulate h_{Ab} (linear scan over tiny loc_a vector, typically 1-10 entries)
              bool found = false;
              for (size_t u = 0; u < loc_a.size(); ++u) {
                if (loc_a[u] == a1) { loc_w[u] += wi; found = true; break; }
              }
              if (!found) { loc_a.push_back(a1); loc_w.push_back(wi); }
            }
          }

          dB_vec[b] = db;
          rB_vec[b] = rb;
          sum_log_dB += std::log(db);
          double inv_db = 1.0 / db;
          double rb_db = rb * inv_db;

          // Subtract rank-1 Schur update from SXX, gX, BXA, gA, and SA!
          for (int c2 = 0; c2 < p; ++c2) {
            gX[c2] -= hXb[c2] * rb_db;
            double h2 = hXb[c2] * inv_db;
            double* Scol = SXX + size_t(c2) * p;
            for (int c1 = 0; c1 <= c2; ++c1) Scol[c1] -= hXb[c1] * h2;
          }
          const size_t na = loc_a.size();
          for (size_t u = 0; u < na; ++u) {
            int au = loc_a[u];
            double wu = loc_w[u];
            gA[au] -= wu * rb_db;
            double wu_db = wu * inv_db;
            double* Bcol = BXA + size_t(au) * p;
            for (int c = 0; c < p; ++c) Bcol[c] -= hXb[c] * wu_db;
            for (size_t v = u; v < na; ++v) {
              int av = loc_a[v];
              int lo = std::min(au, av), hi = std::max(au, av);
              SA[size_t(hi) * M + lo] -= wu_db * loc_w[v];
            }
          }
        }
      }

      // Reduce thread-local Schur blocks
      std::vector<double> SA(size_t(M) * M, 0.0), BXA(size_t(p) * M, 0.0);
      std::vector<double> SXX(size_t(p) * p, 0.0), gA(M, 0.0), gX(p, 0.0);
      for (int t = 0; t < nthreads; ++t) {
        for (int j = 0; j < M; ++j) {
          gA[j] += gA_tls[t][j];
          for (int i = 0; i <= j; ++i) SA[size_t(j) * M + i] += SA_tls[t][size_t(j) * M + i];
          for (int c = 0; c < p; ++c) BXA[size_t(j) * p + c] += BXA_tls[t][size_t(j) * p + c];
        }
        for (int c2 = 0; c2 < p; ++c2) {
          gX[c2] += gX_tls[t][c2];
          for (int c1 = 0; c1 <= c2; ++c1) SXX[size_t(c2) * p + c1] += SXX_tls[t][size_t(c2) * p + c1];
        }
      }
      // Add prior precision G_A^{-1} to SA diagonal & subtract G_A^{-1} uA from gA
      for (int a = 0; a < M; ++a) {
        double itau = 1.0 / std::max(1e-8, tau[a_factor[a]]);
        SA[size_t(a) * M + a] += itau;
        gA[a] -= itau * uA[a];
      }

      // 3. Factor S_A (M x M) ONCE via LAPACK dpotrf!
      char uplo = 'U';
      int info = 0;
      std::vector<double> LA = SA;
      F77_CALL(dpotrf)(&uplo, &M, LA.data(), &M, &info FCONE);
      if (info != 0) {
        LA = SA;
        for (int a = 0; a < M; ++a) LA[size_t(a) * M + a] += 1e-6;
        F77_CALL(dpotrf)(&uplo, &M, LA.data(), &M, &info FCONE);
        if (info != 0) break;
      }
      logdet_SA = 0.0;
      for (int a = 0; a < M; ++a) logdet_SA += 2.0 * std::log(LA[size_t(a) * M + a]);

      // Solve S_A * Z = [gA, BXA^T] (1 + p RHS columns)
      int nrhs = 1 + p;
      std::vector<double> RHS_A(size_t(M) * nrhs, 0.0);
      for (int a = 0; a < M; ++a) {
        RHS_A[a] = gA[a];
        for (int c = 0; c < p; ++c) RHS_A[size_t(1 + c) * M + a] = BXA[size_t(a) * p + c];
      }
      F77_CALL(dpotrs)(&uplo, &M, &nrhs, LA.data(), &M, RHS_A.data(), &M, &info FCONE);

      // Build marginal H_bb_marg = SXX - BXA * S_A^{-1} * BXA^T and g_bb_marg
      std::vector<double> Hbb = SXX;
      std::vector<double> gbb = gX;
      for (int c = 0; c < p; ++c) {
        double sg = 0.0;
        for (int a = 0; a < M; ++a) sg += BXA[size_t(a) * p + c] * RHS_A[a];
        gbb[c] -= sg;
      }
      for (int c2 = 0; c2 < p; ++c2) {
        const double* col_z2 = RHS_A.data() + size_t(1 + c2) * M;
        for (int c1 = 0; c1 <= c2; ++c1) {
          double sub = 0.0;
          for (int a = 0; a < M; ++a) sub += BXA[size_t(a) * p + c1] * col_z2[a];
          Hbb[size_t(c2) * p + c1] -= sub;
        }
      }

      std::vector<double> db;
      if (!lapack_spd_solve_inv(Hbb, gbb, p, db, &V_beta, logdet_Hbb)) break;

      // Exact coupled back-substitution for duA and duB!
      std::vector<double> duA(M, 0.0), duB(qB, 0.0);
      double max_step = 0.0;
      for (int c = 0; c < p; ++c) max_step = std::max(max_step, std::abs(db[c]));
      for (int a = 0; a < M; ++a) {
        double s = RHS_A[a];
        for (int c = 0; c < p; ++c) s -= RHS_A[size_t(1 + c) * M + a] * db[c];
        duA[a] = s;
        max_step = std::max(max_step, std::abs(s));
      }
      #pragma omp parallel for num_threads(nthreads) reduction(max:max_step) schedule(static)
      for (int b = 0; b < qB; ++b) {
        double num = rB_vec[b];
        for (int k = b_ptr[b]; k < b_ptr[b + 1]; ++k) {
          int i = b_obs[k];
          double wi = w_obs[i];
          double xb = 0.0;
          for (int c = 0; c < p; ++c) xb += Xp[size_t(c) * n + i] * db[c];
          const int* ai = a_idx.data() + size_t(i) * K_A;
          double za = 0.0;
          for (int r = 0; r < K_A; ++r) za += duA[ai[r]];
          num -= wi * (xb + za);
        }
        double v = num / dB_vec[b];
        duB[b] = v;
        max_step = std::max(max_step, std::abs(v));
      }

      double step = (max_step > 5.0) ? (5.0 / max_step) : 1.0;
      for (int c = 0; c < p; ++c) beta[c] += step * db[c];
      for (int a = 0; a < M; ++a) uA[a] += step * duA[a];
      for (int b = 0; b < qB; ++b) uB[b] += step * duB[b];

      // Invert LA on the last inner iteration to obtain exact SA_inv for Fellner-Schall traces
      if (in_it == max_in - 1 || max_step < 1e-5) {
        F77_CALL(dpotri)(&uplo, &M, LA.data(), &M, &info FCONE);
        SA_inv.assign(size_t(M) * M, 0.0);
        if (info == 0) {
          for (int j = 0; j < M; ++j)
            for (int i = 0; i <= j; ++i) {
              SA_inv[size_t(j) * M + i] = LA[size_t(j) * M + i];
              SA_inv[size_t(i) * M + j] = LA[size_t(j) * M + i];
            }
        }
        break;
      }
    }

    // 4. Exact Fellner-Schall variance-component updates across ALL K crossed factors!
    std::vector<double> tr_Hinv(K, 0.0), sum_u2(K, 0.0);
    for (int r = 0; r < K_A; ++r) {
      int off = q_off[r];
      double tr = 0.0, su = 0.0;
      for (int j = 0; j < q_vec[r]; ++j) {
        int a = off + j;
        tr += SA_inv[size_t(a) * M + a];
        su += uA[a] * uA[a];
      }
      tr_Hinv[r] = tr;
      sum_u2[r] = su;
    }

    // Exact trace for eliminated factor B: sum_b (1/d_b + h_{Ab}' S_A^{-1} h_{Ab} / d_b^2)
    double trB = 0.0, suB = 0.0;
    #pragma omp parallel num_threads(nthreads) reduction(+:trB,suB)
    {
      std::vector<int> loc_a;
      std::vector<double> loc_w;
      #pragma omp for schedule(static)
      for (int b = 0; b < qB; ++b) {
        suB += uB[b] * uB[b];
        double db = dB_vec[b];
        double inv_db = 1.0 / db;
        loc_a.clear(); loc_w.clear();
        for (int k = b_ptr[b]; k < b_ptr[b + 1]; ++k) {
          int i = b_obs[k];
          double wi = w_obs[i];
          const int* ai = a_idx.data() + size_t(i) * K_A;
          for (int r = 0; r < K_A; ++r) {
            int a1 = ai[r];
            bool found = false;
            for (size_t u = 0; u < loc_a.size(); ++u) {
              if (loc_a[u] == a1) { loc_w[u] += wi; found = true; break; }
            }
            if (!found) { loc_a.push_back(a1); loc_w.push_back(wi); }
          }
        }
        double quad = 0.0;
        const size_t na = loc_a.size();
        for (size_t u = 0; u < na; ++u) {
          int au = loc_a[u];
          double wu = loc_w[u];
          quad += wu * wu * SA_inv[size_t(au) * M + au];
          for (size_t v = u + 1; v < na; ++v) {
            quad += 2.0 * wu * loc_w[v] * SA_inv[size_t(loc_a[v]) * M + au];
          }
        }
        trB += inv_db + (inv_db * inv_db) * quad;
      }
    }
    tr_Hinv[K - 1] = trB;
    sum_u2[K - 1] = suB;

    double max_rel = 0.0;
    double tot_edf = 0.0;
    for (int r = 0; r < K; ++r) {
      double t_old = std::max(1e-8, tau[r]);
      double edf_r = std::max(1e-4, double(q_vec[r]) - tr_Hinv[r] / t_old);
      tot_edf += edf_r;
      double t_new = std::max(1e-8, std::min(100.0 * t_old, sum_u2[r] / edf_r));
      max_rel = std::max(max_rel, std::abs(t_new - t_old) / std::max(1e-6, t_old));
      tau[r] = t_new;
    }

    if (fid == 0 || fid == 3) {
      double rss = 0.0;
      int n_pos = 0;
      for (int i = 0; i < n; ++i) {
        if (wp[i] <= 0.0) continue;
        ++n_pos;
        double em = Op[i];
        for (int c = 0; c < p; ++c) em += Xp[size_t(c) * n + i] * beta[c];
        double ec = em + uB[gB[i]];
        const int* ai = a_idx.data() + size_t(i) * K_A;
        for (int r = 0; r < K_A; ++r) ec += uA[ai[r]];
        eta_cond[i] = ec;
        if (fid == 0) { double r = yp[i] - ec; rss += wp[i] * r * r; }
        else { double m = inv_link(ec, fid, lid); double r = (yp[i] - m) / m; rss += wp[i] * r * r; }
      }
      double df_e = std::max(1.0, double(n_pos) - (reml ? double(p) : 0.0) - tot_edf);
      double phi_new = std::max(1e-8, rss / df_e);
      max_rel = std::max(max_rel, std::abs(phi_new - phi_scale) / std::max(1e-8, phi_scale));
      phi_scale = phi_new;
    }

    if (outer_it >= 4 && max_rel < tol) {
      converged = true;
      break;
    }
  }

  // Final predictions & exact Laplace marginal log-likelihood
  double sum_ll = 0.0;
  for (int i = 0; i < n; ++i) {
    double em = Op[i];
    for (int c = 0; c < p; ++c) em += Xp[size_t(c) * n + i] * beta[c];
    double ec = em + uB[gB[i]];
    const int* ai = a_idx.data() + size_t(i) * K_A;
    for (int r = 0; r < K_A; ++r) ec += uA[ai[r]];
    eta_marg[i] = em;
    eta_cond[i] = ec;
    mu_cond[i] = inv_link(ec, fid, lid);
    double ph_i = (fid == 0 || fid == 3 || fid == 4) ? phi_scale : phip[i];
    sum_ll += exact_obs_ll(yp[i], ec, wp[i], ph_i, theta, fid, lid);
  }
  double pen_u = 0.0, logdet_G = 0.0;
  for (int r = 0; r < K_A; ++r) {
    double tr = std::max(1e-8, tau[r]);
    logdet_G += double(q_vec[r]) * std::log(tr);
    int off = q_off[r];
    for (int j = 0; j < q_vec[r]; ++j) pen_u += 0.5 * uA[off + j] * uA[off + j] / tr;
  }
  double tB = std::max(1e-8, tau[K - 1]);
  logdet_G += double(qB) * std::log(tB);
  for (int b = 0; b < qB; ++b) pen_u += 0.5 * uB[b] * uB[b] / tB;
  double ll_marg = sum_ll - pen_u - 0.5 * logdet_G - 0.5 * (sum_log_dB + logdet_SA);
  if (reml) ll_marg -= 0.5 * logdet_Hbb;

  // Pack per-factor ranef list
  List ranef_list(K);
  for (int r = 0; r < K_A; ++r) {
    NumericVector ur(q_vec[r]);
    for (int j = 0; j < q_vec[r]; ++j) ur[j] = uA[q_off[r] + j];
    ranef_list[r] = ur;
  }
  ranef_list[K - 1] = wrap(uB);

  NumericMatrix V_out(p, p);
  std::copy(V_beta.begin(), V_beta.end(), V_out.begin());

  return List::create(
    Named("coefficients") = wrap(beta),
    Named("vcov") = V_out,
    Named("ranef_list") = ranef_list,
    Named("sigma2_re") = wrap(tau),
    Named("dispersion") = phi_scale,
    Named("eta_cond") = wrap(eta_cond),
    Named("eta_marg") = wrap(eta_marg),
    Named("fitted_cond") = wrap(mu_cond),
    Named("logLik") = ll_marg,
    Named("iter") = outer_it,
    Named("converged") = converged,
    Named("solver") = "crossed_block_schur"
  );
}

// =============================================================================
// PATH C: Matrix-Free OpenMP Block-Jacobi PCG + Hutchinson Trace Solver
//         For ultra-large crossed designs (e.g. 10,000 x 10,000) where even
//         the smaller Schur complement exceeds dense RAM/compute budgets!
// =============================================================================
// [[Rcpp::export]]
List glmm_crossed_pcg_cpp(NumericMatrix X, NumericVector y, NumericVector O,
                          NumericVector wt, NumericVector phi_vec,
                          IntegerMatrix grp_mat, IntegerVector q_vec,
                          int fid, int lid, double theta,
                          NumericVector beta_init,
                          bool reml, int max_outer, double tol,
                          int n_probes, int ncores) {
  const int n = X.nrow();
  const int p = X.ncol();
  const int K = grp_mat.ncol();
  const double* Xp = X.begin();
  const double* yp = y.begin();
  const double* Op = O.begin();
  const double* wp = wt.begin();
  const double* phip = phi_vec.begin();

  std::vector<int> q_off(K, 0);
  int Q_tot = 0;
  for (int r = 0; r < K; ++r) { q_off[r] = Q_tot; Q_tot += q_vec[r]; }

  // Flattened observation->group indices: g_idx[i * K + r] in 0..Q_tot-1
  std::vector<int> g_idx(size_t(n) * K);
  for (int r = 0; r < K; ++r) {
    const int* gr = grp_mat.begin() + size_t(r) * n;
    int off = q_off[r];
    for (int i = 0; i < n; ++i) g_idx[size_t(i) * K + r] = off + gr[i];
  }
  std::vector<int> u_fac(Q_tot, 0);
  for (int r = 0; r < K; ++r)
    for (int j = 0; j < q_vec[r]; ++j) u_fac[q_off[r] + j] = r;

  std::vector<double> beta(p, 0.0);
  if (beta_init.size() == p) std::copy(beta_init.begin(), beta_init.end(), beta.begin());
  std::vector<double> u(Q_tot, 0.0);
  std::vector<double> tau(K, 0.25);
  double phi_scale = (fid == 0 || fid == 3 || fid == 4) ? std::max(1e-6, phip[0]) : 1.0;

  std::vector<double> eta_cond(n), eta_marg(n), mu_cond(n), w_obs(n), g_obs(n);
  std::vector<double> diag_H(Q_tot, 1.0), V_beta(size_t(p) * p, 0.0);

  // Deterministic fixed-seed Rademacher probes (Q_tot x B) for smooth trace estimation
  const int B = std::max(8, n_probes);
  std::vector<double> Z_probe(size_t(B) * Q_tot);
  uint64_t rng = 88172645463325252ULL;
  for (size_t idx = 0; idx < Z_probe.size(); ++idx) {
    rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
    Z_probe[idx] = (rng & 1ULL) ? 1.0 : -1.0;
  }

  // Matrix-free matvec y = (Z' W Z + G^{-1}) * v in O(n * K)
  auto matvec_H = [&](const std::vector<double>& v, std::vector<double>& out) {
    for (int j = 0; j < Q_tot; ++j) out[j] = v[j] / std::max(1e-8, tau[u_fac[j]]);
    for (int i = 0; i < n; ++i) {
      const int* gi = g_idx.data() + size_t(i) * K;
      double s = 0.0;
      for (int r = 0; r < K; ++r) s += v[gi[r]];
      double ws = w_obs[i] * s;
      for (int r = 0; r < K; ++r) out[gi[r]] += ws;
    }
  };

  // Block-Jacobi Preconditioned Conjugate Gradient solve H_uu * x = rhs
  auto solve_pcg = [&](const std::vector<double>& rhs, std::vector<double>& x, int max_cg = 60, double cgtol = 1e-6) {
    x.assign(Q_tot, 0.0);
    std::vector<double> r = rhs, z(Q_tot), p_dir(Q_tot), Ap(Q_tot);
    double rz = 0.0, rhs_norm = 0.0;
    for (int j = 0; j < Q_tot; ++j) {
      rhs_norm += rhs[j] * rhs[j];
      z[j] = r[j] / diag_H[j];
      p_dir[j] = z[j];
      rz += r[j] * z[j];
    }
    if (rhs_norm < 1e-24) return;
    double tol2 = cgtol * cgtol * rhs_norm;
    for (int it = 0; it < max_cg; ++it) {
      matvec_H(p_dir, Ap);
      double pAp = 0.0;
      for (int j = 0; j < Q_tot; ++j) pAp += p_dir[j] * Ap[j];
      if (pAp <= 1e-24) break;
      double alpha = rz / pAp;
      double r_norm = 0.0;
      for (int j = 0; j < Q_tot; ++j) {
        x[j] += alpha * p_dir[j];
        r[j] -= alpha * Ap[j];
        r_norm += r[j] * r[j];
      }
      if (r_norm <= tol2) break;
      double rz_new = 0.0;
      for (int j = 0; j < Q_tot; ++j) {
        z[j] = r[j] / diag_H[j];
        rz_new += r[j] * z[j];
      }
      double beta_cg = rz_new / std::max(1e-30, rz);
      for (int j = 0; j < Q_tot; ++j) p_dir[j] = z[j] + beta_cg * p_dir[j];
      rz = rz_new;
    }
  };

  bool converged = false;
  int outer_it = 0;
  const int nthreads = (ncores > 1) ? ncores : 1;

  for (outer_it = 1; outer_it <= max_outer; ++outer_it) {
    int max_in = (fid == 0 && lid == 0) ? 1 : ((outer_it == 1) ? 6 : 3);
    for (int in_it = 0; in_it < max_in; ++in_it) {
      for (int j = 0; j < Q_tot; ++j) diag_H[j] = 1.0 / std::max(1e-8, tau[u_fac[j]]);
      std::vector<double> gu(Q_tot, 0.0), gX(p, 0.0), HXX(size_t(p) * p, 0.0);
      std::vector<double> HXU(size_t(p) * Q_tot, 0.0); // col c, row j -> HXU[c * Q_tot + j]

      for (int j = 0; j < Q_tot; ++j) gu[j] = -u[j] / std::max(1e-8, tau[u_fac[j]]);
      for (int i = 0; i < n; ++i) {
        double em = Op[i];
        for (int c = 0; c < p; ++c) em += Xp[size_t(c) * n + i] * beta[c];
        double ec = em;
        const int* gi = g_idx.data() + size_t(i) * K;
        for (int r = 0; r < K; ++r) ec += u[gi[r]];
        eta_marg[i] = em; eta_cond[i] = ec;
        double ph_i = (fid == 0 || fid == 3 || fid == 4) ? phi_scale : phip[i];
        double mu_i, gi_s, wi, di;
        obs_eval_eta(yp[i], ec, wp[i], ph_i, theta, fid, lid, mu_i, gi_s, wi, di);
        mu_cond[i] = mu_i; g_obs[i] = gi_s; w_obs[i] = wi;
        for (int r = 0; r < K; ++r) {
          int idx = gi[r];
          diag_H[idx] += wi;
          gu[idx] += gi_s;
          for (int c = 0; c < p; ++c) HXU[size_t(c) * Q_tot + idx] += Xp[size_t(c) * n + i] * wi;
        }
        for (int c2 = 0; c2 < p; ++c2) {
          double x2 = Xp[size_t(c2) * n + i];
          gX[c2] += x2 * gi_s;
          double wx2 = x2 * wi;
          for (int c1 = 0; c1 <= c2; ++c1) HXX[size_t(c2) * p + c1] += Xp[size_t(c1) * n + i] * wx2;
        }
      }

      // Parallel PCG solves for [gu, HXU_0, ..., HXU_{p-1}]
      std::vector<std::vector<double>> sol_rhs(1 + p);
      #pragma omp parallel for num_threads(nthreads) schedule(dynamic, 1)
      for (int c = 0; c < 1 + p; ++c) {
        std::vector<double> rhs_c(Q_tot);
        if (c == 0) rhs_c = gu;
        else std::copy(HXU.data() + size_t(c - 1) * Q_tot, HXU.data() + size_t(c) * Q_tot, rhs_c.begin());
        solve_pcg(rhs_c, sol_rhs[c]);
      }

      std::vector<double> Hbb = HXX, gbb = gX;
      for (int c = 0; c < p; ++c) {
        double s = 0.0;
        const double* hx = HXU.data() + size_t(c) * Q_tot;
        for (int j = 0; j < Q_tot; ++j) s += hx[j] * sol_rhs[0][j];
        gbb[c] -= s;
      }
      for (int c2 = 0; c2 < p; ++c2) {
        for (int c1 = 0; c1 <= c2; ++c1) {
          double s = 0.0;
          const double* hx1 = HXU.data() + size_t(c1) * Q_tot;
          const double* z2 = sol_rhs[1 + c2].data();
          for (int j = 0; j < Q_tot; ++j) s += hx1[j] * z2[j];
          Hbb[size_t(c2) * p + c1] -= s;
        }
      }
      std::vector<double> db;
      double ld_h = 0.0;
      if (!lapack_spd_solve_inv(Hbb, gbb, p, db, &V_beta, ld_h)) break;

      double max_step = 0.0;
      for (int c = 0; c < p; ++c) max_step = std::max(max_step, std::abs(db[c]));
      std::vector<double> du(Q_tot, 0.0);
      for (int j = 0; j < Q_tot; ++j) {
        double s = sol_rhs[0][j];
        for (int c = 0; c < p; ++c) s -= sol_rhs[1 + c][j] * db[c];
        du[j] = s;
        max_step = std::max(max_step, std::abs(s));
      }
      double step = (max_step > 5.0) ? (5.0 / max_step) : 1.0;
      for (int c = 0; c < p; ++c) beta[c] += step * db[c];
      for (int j = 0; j < Q_tot; ++j) u[j] += step * du[j];
      if (max_step < 1e-4) break;
    }

    // Hutchinson multi-RHS parallel PCG trace estimation for all K factors!
    std::vector<double> tr_est(K, 0.0);
    std::vector<std::vector<double>> tr_tls(B, std::vector<double>(K, 0.0));
    #pragma omp parallel for num_threads(nthreads) schedule(static)
    for (int b = 0; b < B; ++b) {
      std::vector<double> zb(Z_probe.data() + size_t(b) * Q_tot,
                             Z_probe.data() + size_t(b + 1) * Q_tot);
      std::vector<double> xb;
      solve_pcg(zb, xb, 40, 1e-4);
      for (int r = 0; r < K; ++r) {
        double s = 0.0;
        int off = q_off[r];
        for (int j = 0; j < q_vec[r]; ++j) s += zb[off + j] * xb[off + j];
        tr_tls[b][r] = s;
      }
    }
    for (int r = 0; r < K; ++r) {
      double s = 0.0;
      for (int b = 0; b < B; ++b) s += tr_tls[b][r];
      tr_est[r] = std::max(0.0, s / double(B));
    }

    double max_rel = 0.0, tot_edf = 0.0;
    for (int r = 0; r < K; ++r) {
      double su = 0.0;
      int off = q_off[r];
      for (int j = 0; j < q_vec[r]; ++j) su += u[off + j] * u[off + j];
      double t_old = std::max(1e-8, tau[r]);
      double edf_r = std::max(1e-4, double(q_vec[r]) - tr_est[r] / t_old);
      tot_edf += edf_r;
      double t_new = std::max(1e-8, std::min(50.0 * t_old, su / edf_r));
      max_rel = std::max(max_rel, std::abs(t_new - t_old) / std::max(1e-6, t_old));
      tau[r] = t_new;
    }

    if (fid == 0 || fid == 3) {
      double rss = 0.0;
      int n_pos = 0;
      for (int i = 0; i < n; ++i) {
        if (wp[i] <= 0.0) continue;
        ++n_pos;
        double em = Op[i];
        for (int c = 0; c < p; ++c) em += Xp[size_t(c) * n + i] * beta[c];
        double ec = em;
        const int* gi = g_idx.data() + size_t(i) * K;
        for (int r = 0; r < K; ++r) ec += u[gi[r]];
        eta_cond[i] = ec;
        if (fid == 0) { double rv = yp[i] - ec; rss += wp[i] * rv * rv; }
        else { double m = inv_link(ec, fid, lid); double rv = (yp[i] - m) / m; rss += wp[i] * rv * rv; }
      }
      double df_e = std::max(1.0, double(n_pos) - (reml ? double(p) : 0.0) - tot_edf);
      double phi_new = std::max(1e-8, rss / df_e);
      max_rel = std::max(max_rel, std::abs(phi_new - phi_scale) / std::max(1e-8, phi_scale));
      phi_scale = phi_new;
    }
    if (outer_it >= 4 && max_rel < tol) { converged = true; break; }
  }

  // Final predictions
  double sum_ll = 0.0;
  for (int i = 0; i < n; ++i) {
    double em = Op[i];
    for (int c = 0; c < p; ++c) em += Xp[size_t(c) * n + i] * beta[c];
    double ec = em;
    const int* gi = g_idx.data() + size_t(i) * K;
    for (int r = 0; r < K; ++r) ec += u[gi[r]];
    eta_marg[i] = em; eta_cond[i] = ec;
    mu_cond[i] = inv_link(ec, fid, lid);
    double ph_i = (fid == 0 || fid == 3 || fid == 4) ? phi_scale : phip[i];
    sum_ll += exact_obs_ll(yp[i], ec, wp[i], ph_i, theta, fid, lid);
  }
  List ranef_list(K);
  for (int r = 0; r < K; ++r) {
    NumericVector ur(q_vec[r]);
    for (int j = 0; j < q_vec[r]; ++j) ur[j] = u[q_off[r] + j];
    ranef_list[r] = ur;
  }
  NumericMatrix V_out(p, p);
  std::copy(V_beta.begin(), V_beta.end(), V_out.begin());

  return List::create(
    Named("coefficients") = wrap(beta),
    Named("vcov") = V_out,
    Named("ranef_list") = ranef_list,
    Named("sigma2_re") = wrap(tau),
    Named("dispersion") = phi_scale,
    Named("eta_cond") = wrap(eta_cond),
    Named("eta_marg") = wrap(eta_marg),
    Named("fitted_cond") = wrap(mu_cond),
    Named("logLik") = sum_ll,
    Named("iter") = outer_it,
    Named("converged") = converged,
    Named("solver") = "crossed_pcg_hutchinson"
  );
}

// =============================================================================
// PATH D: Exact Spectral Phylogenetic / Pedigree GLMM (K = Q Lambda Q')
//   - Gaussian: Exact O(n) eigen-rotated REML/ML via Brent search on h2
//   - Non-Gaussian: C++17 OpenMP Laplace-Newton + spectral-EM REML
// =============================================================================
// [[Rcpp::export]]
List glmm_spectral_cpp(NumericMatrix X, NumericVector y, NumericVector O,
                       NumericVector wt, NumericVector phi_vec,
                       NumericMatrix Q_eig, NumericVector lam_eig,
                       int fid, int lid, double theta,
                       NumericVector beta_init,
                       bool reml, bool est_resid,
                       int max_outer, double tol, int ncores) {
  const int n = X.nrow();
  const int p = X.ncol();
  const double* Xp = X.begin();
  const double* yp = y.begin();
  const double* Op = O.begin();
  const double* wp = wt.begin();
  const double* phip = phi_vec.begin();
  const double* Qp = Q_eig.begin();
  const double* lp = lam_eig.begin();

  // Precompute rotated X_rot = Q^T X (n x p) and y_rot = Q^T (y - O) for Gaussian fast path
  if (fid == 0 && lid == 0) {
    std::vector<double> yr(n, 0.0), Xr(size_t(n) * p, 0.0);
    std::vector<double> y0(n);
    for (int i = 0; i < n; ++i) y0[i] = yp[i] - Op[i];
    // y_rot = Q^T y0, X_rot = Q^T X via BLAS dgemv / dgemm
    char trT = 'T', trN = 'N';
    double one = 1.0, zero = 0.0;
    int inc1 = 1;
    F77_CALL(dgemv)(&trT, &n, &n, &one, Qp, &n, y0.data(), &inc1, &zero, yr.data(), &inc1 FCONE);
    if (p > 0) {
      F77_CALL(dgemm)(&trT, &trN, &n, &p, &n, &one, Qp, &n, Xp, &n, &zero, Xr.data(), &n FCONE FCONE);
    }

    std::vector<double> beta_sol(p, 0.0), V_beta(size_t(p) * p, 0.0);
    double best_sg2 = 0.0, best_se2 = 1.0, best_h2 = 0.0, best_ll = -1e30;

    auto eval_h2 = [&](double h2, bool store_out) -> double {
      h2 = std::max(0.0, std::min(0.9999, h2));
      std::vector<double> H(size_t(p) * p, 0.0), rhs(p, 0.0);
      double yVy = 0.0, ldV = 0.0;
      for (int i = 0; i < n; ++i) {
        double di = std::max(1e-10, h2 * std::max(0.0, lp[i]) + (1.0 - h2));
        double inv_d = 1.0 / di;
        ldV += std::log(di);
        yVy += yr[i] * yr[i] * inv_d;
        for (int b = 0; b < p; ++b) {
          double xb = Xr[size_t(b) * n + i];
          rhs[b] += xb * yr[i] * inv_d;
          double xbi = xb * inv_d;
          for (int a = 0; a <= b; ++a) H[size_t(b) * p + a] += Xr[size_t(a) * n + i] * xbi;
        }
      }
      std::vector<double> bhat, Hinv;
      double ldH = 0.0;
      if (!lapack_spd_solve_inv(H, rhs, p, bhat, store_out ? &Hinv : nullptr, ldH)) return 1e30;
      double quad = 0.0;
      for (int a = 0; a < p; ++a) quad += bhat[a] * rhs[a];
      double rss = std::max(1e-14, yVy - quad);
      double denom = reml ? std::max(1.0, double(n - p)) : std::max(1.0, double(n));
      double sig_tot = rss / denom;
      double ll = -0.5 * (denom * (std::log(2.0 * M_PI * sig_tot) + 1.0) + ldV);
      if (reml) ll -= 0.5 * ldH;
      if (store_out) {
        beta_sol = bhat;
        best_h2 = h2;
        best_sg2 = h2 * sig_tot;
        best_se2 = (1.0 - h2) * sig_tot;
        best_ll = ll;
        V_beta.resize(size_t(p) * p);
        for (size_t idx = 0; idx < Hinv.size(); ++idx) V_beta[idx] = Hinv[idx] * sig_tot;
      }
      return -ll;
    };

    // 19-point grid + Brent search on h2 in [0, 0.999]
    double best_nv = eval_h2(0.0, false);
    int best_g = 0;
    double hgrid[21];
    for (int g = 0; g <= 20; ++g) {
      hgrid[g] = (g == 20) ? 0.995 : (0.05 * g);
      double nv = eval_h2(hgrid[g], false);
      if (nv < best_nv) { best_nv = nv; best_g = g; }
    }
    double a = (best_g > 0) ? hgrid[best_g - 1] : 0.0;
    double b = (best_g < 20) ? hgrid[best_g + 1] : 0.999;
    const double gr = 0.3819660112501051;
    double x = hgrid[best_g], fx = best_nv, w = x, v = x, fw = fx, fv = fx;
    for (int it = 0; it < 35; ++it) {
      double xm = 0.5 * (a + b);
      if (std::abs(x - xm) <= 1e-6) break;
      double step = gr * ((x >= xm) ? (a - x) : (b - x));
      double u_pt = x + step;
      double fu = eval_h2(u_pt, false);
      if (fu <= fx) {
        if (u_pt >= x) a = x; else b = x;
        v = w; fv = fw; w = x; fw = fx; x = u_pt; fx = fu;
      } else {
        if (u_pt < x) a = u_pt; else b = u_pt;
        if (fu <= fw || w == x) { v = w; fv = fw; w = u_pt; fw = fu; }
        else if (fu <= fv || v == x || v == w) { v = u_pt; fv = fu; }
      }
    }
    eval_h2(x, true);

    // Exact BLUP u_hat = Q * diag(h2 * lam / (h2*lam + 1-h2)) * (y_rot - X_rot * beta)
    std::vector<double> u_rot(n, 0.0), u_hat(n, 0.0), eta_marg(n, 0.0), eta_cond(n, 0.0);
    for (int i = 0; i < n; ++i) {
      double xb = 0.0;
      for (int c = 0; c < p; ++c) xb += Xr[size_t(c) * n + i] * beta_sol[c];
      double di = std::max(1e-10, best_h2 * std::max(0.0, lp[i]) + (1.0 - best_h2));
      u_rot[i] = (best_h2 * std::max(0.0, lp[i]) / di) * (yr[i] - xb);
    }
    F77_CALL(dgemv)(&trN, &n, &n, &one, Qp, &n, u_rot.data(), &inc1, &zero, u_hat.data(), &inc1 FCONE);
    for (int i = 0; i < n; ++i) {
      double em = Op[i];
      for (int c = 0; c < p; ++c) em += Xp[size_t(c) * n + i] * beta_sol[c];
      eta_marg[i] = em;
      eta_cond[i] = em + u_hat[i];
    }

    NumericMatrix V_out(p, p);
    std::copy(V_beta.begin(), V_beta.end(), V_out.begin());
    return List::create(
      Named("coefficients") = wrap(beta_sol),
      Named("vcov") = V_out,
      Named("ranef") = wrap(u_hat),
      Named("sigma2_g") = best_sg2,
      Named("sigma2_e") = best_se2,
      Named("h2") = best_h2,
      Named("dispersion") = best_se2,
      Named("eta_cond") = wrap(eta_cond),
      Named("eta_marg") = wrap(eta_marg),
      Named("fitted_cond") = wrap(eta_cond),
      Named("logLik") = best_ll,
      Named("iter") = 1,
      Named("converged") = true,
      Named("solver") = "spectral_gaussian_reml"
    );
  }

  // Non-Gaussian Spectral Laplace-Newton PGLMM in latent spectral coordinates v = Q^T u
  // where u ~ N(0, sigma2_g * K + sigma2_e * I) => v_k ~ N(0, sigma2_g * lam_k + sigma2_e)!
  std::vector<double> beta(p, 0.0);
  if (beta_init.size() == p) std::copy(beta_init.begin(), beta_init.end(), beta.begin());
  std::vector<double> u(n, 0.0), v_rot(n, 0.0);
  double sg2 = 0.25, se2 = est_resid ? 0.10 : 1e-6;
  std::vector<double> eta_marg(n, 0.0), eta_cond(n, 0.0), mu_cond(n, 0.0);
  std::vector<double> V_beta(size_t(p) * p, 0.0);
  double ll_marg = 0.0;
  bool converged = false;
  int outer_it = 0;

  // Build Kinv = Q * diag(1 / (sg2 * lam + se2)) * Q^T and solve dense n x n Laplace-Newton
  // (exact for phylogenetic trees n <= 1500, typically 50-500 species!)
  char trN = 'N', trT = 'T', uplo = 'U';
  double one = 1.0, zero = 0.0;
  int inc1 = 1;
  std::vector<double> d_prior(n), H_uu(size_t(n) * n), H_inv(size_t(n) * n);
  std::vector<double> Qscaled(size_t(n) * n);
  std::vector<double> g_obs(n), w_obs(n);

  for (outer_it = 1; outer_it <= max_outer; ++outer_it) {
    for (int i = 0; i < n; ++i) d_prior[i] = std::max(1e-7, sg2 * std::max(0.0, lp[i]) + se2);
    // Compute G_inv = Q * diag(1 / d_prior) * Q^T via dgemm
    for (int k = 0; k < n; ++k) {
      double inv_dk = 1.0 / d_prior[k];
      for (int i = 0; i < n; ++i) Qscaled[size_t(k) * n + i] = Qp[size_t(k) * n + i] * inv_dk;
    }
    std::vector<double> Ginv(size_t(n) * n, 0.0);
    F77_CALL(dgemm)(&trN, &trT, &n, &n, &n, &one, Qscaled.data(), &n, Qp, &n, &zero, Ginv.data(), &n FCONE FCONE);

    int max_in = (outer_it == 1) ? 8 : 4;
    double ld_Huu = 0.0, ld_Hbb = 0.0, sum_ll = 0.0;

    for (int in_it = 0; in_it < max_in; ++in_it) {
      sum_ll = 0.0;
      for (int i = 0; i < n; ++i) {
        double em = Op[i];
        for (int c = 0; c < p; ++c) em += Xp[size_t(c) * n + i] * beta[c];
        double ec = em + u[i];
        eta_marg[i] = em; eta_cond[i] = ec;
        double mu_i, gi, wi, di;
        obs_eval_eta(yp[i], ec, wp[i], phip[i], theta, fid, lid, mu_i, gi, wi, di);
        mu_cond[i] = mu_i; g_obs[i] = gi; w_obs[i] = wi;
        sum_ll += exact_obs_ll(yp[i], ec, wp[i], phip[i], theta, fid, lid);
      }

      // H_uu = Ginv + diag(w_obs)
      H_uu = Ginv;
      for (int i = 0; i < n; ++i) H_uu[size_t(i) * n + i] += w_obs[i];

      // gu = g_obs - Ginv * u
      std::vector<double> gu(n, 0.0);
      F77_CALL(dgemv)(&trN, &n, &n, &one, Ginv.data(), &n, u.data(), &inc1, &zero, gu.data(), &inc1 FCONE);
      for (int i = 0; i < n; ++i) gu[i] = g_obs[i] - gu[i];

      // Factor H_uu via LAPACK dpotrf
      int info = 0;
      std::vector<double> L_u = H_uu;
      F77_CALL(dpotrf)(&uplo, &n, L_u.data(), &n, &info FCONE);
      if (info != 0) break;
      ld_Huu = 0.0;
      for (int i = 0; i < n; ++i) ld_Huu += 2.0 * std::log(L_u[size_t(i) * n + i]);

      // Solve H_uu * Z = [gu, diag(w_obs) * X]
      int nrhs = 1 + p;
      std::vector<double> RHS(size_t(n) * nrhs, 0.0);
      std::copy(gu.begin(), gu.end(), RHS.begin());
      for (int c = 0; c < p; ++c) {
        for (int i = 0; i < n; ++i) RHS[size_t(1 + c) * n + i] = w_obs[i] * Xp[size_t(c) * n + i];
      }
      F77_CALL(dpotrs)(&uplo, &n, &nrhs, L_u.data(), &n, RHS.data(), &n, &info FCONE);

      // Marginal H_bb = X' W X - (X' W) H_uu^{-1} (W X)
      std::vector<double> Hbb(size_t(p) * p, 0.0), gbb(p, 0.0);
      for (int c = 0; c < p; ++c) {
        double sg = 0.0;
        for (int i = 0; i < n; ++i) {
          double xc = Xp[size_t(c) * n + i];
          sg += xc * (g_obs[i] - w_obs[i] * RHS[i]);
        }
        gbb[c] = sg;
        for (int c1 = 0; c1 <= c; ++c1) {
          double sh = 0.0;
          for (int i = 0; i < n; ++i) {
            sh += Xp[size_t(c1) * n + i] * w_obs[i] * (Xp[size_t(c) * n + i] - RHS[size_t(1 + c) * n + i]);
          }
          Hbb[size_t(c) * p + c1] = sh;
        }
      }
      std::vector<double> db;
      if (!lapack_spd_solve_inv(Hbb, gbb, p, db, &V_beta, ld_Hbb)) break;

      double max_step = 0.0;
      for (int c = 0; c < p; ++c) max_step = std::max(max_step, std::abs(db[c]));
      std::vector<double> du(n, 0.0);
      for (int i = 0; i < n; ++i) {
        double s = RHS[i];
        for (int c = 0; c < p; ++c) s -= RHS[size_t(1 + c) * n + i] * db[c];
        du[i] = s;
        max_step = std::max(max_step, std::abs(s));
      }
      double step = (max_step > 4.0) ? (4.0 / max_step) : 1.0;
      for (int c = 0; c < p; ++c) beta[c] += step * db[c];
      for (int i = 0; i < n; ++i) u[i] += step * du[i];

      if (in_it == max_in - 1 || max_step < 1e-5) {
        F77_CALL(dpotri)(&uplo, &n, L_u.data(), &n, &info FCONE);
        H_inv.assign(size_t(n) * n, 0.0);
        if (info == 0) {
          for (int j = 0; j < n; ++j)
            for (int i = 0; i <= j; ++i) {
              H_inv[size_t(j) * n + i] = L_u[size_t(j) * n + i];
              H_inv[size_t(i) * n + j] = L_u[size_t(j) * n + i];
            }
        }
        break;
      }
    }

    // Spectral-EM REML variance-component update for (sg2, se2) in eigenbasis Q!
    // v_rot = Q^T u; diag(Q^T H_inv Q) gives exact posterior variances per spectral mode k!
    F77_CALL(dgemv)(&trT, &n, &n, &one, Qp, &n, u.data(), &inc1, &zero, v_rot.data(), &inc1 FCONE);
    // Compute M = H_inv * Q, then diag_var[k] = sum_i Q[i,k] * M[i,k]
    std::vector<double> HQ(size_t(n) * n, 0.0);
    F77_CALL(dgemm)(&trN, &trN, &n, &n, &n, &one, H_inv.data(), &n, Qp, &n, &zero, HQ.data(), &n FCONE FCONE);
    double num_g = 0.0, den_g = 0.0, num_e = 0.0, den_e = 0.0;
    for (int k = 0; k < n; ++k) {
      double vk2 = v_rot[k] * v_rot[k];
      double qhq = 0.0;
      for (int i = 0; i < n; ++i) qhq += Qp[size_t(k) * n + i] * HQ[size_t(k) * n + i];
      double s2_k = vk2 + std::max(0.0, qhq);
      double dk = d_prior[k];
      double lk = std::max(0.0, lp[k]);
      // Exact EM decomposition of u = g + e in spectral coordinates:
      // E[g_k^2 | y] = (sg2*lk/dk)^2 * s2_k + sg2*lk * (1 - sg2*lk/dk)
      double wg = (sg2 * lk) / dk;
      double we = se2 / dk;
      num_g += (wg * wg * s2_k + sg2 * lk * (1.0 - wg)) / std::max(1e-10, lk);
      if (lk > 1e-8) den_g += 1.0;
      if (est_resid) {
        num_e += we * we * s2_k + se2 * (1.0 - we);
        den_e += 1.0;
      }
    }
    double sg2_new = std::max(1e-6, num_g / std::max(1.0, den_g));
    double se2_new = est_resid ? std::max(1e-6, num_e / std::max(1.0, den_e)) : 1e-6;
    double rel = std::abs(sg2_new - sg2) / std::max(1e-5, sg2);
    if (est_resid) rel = std::max(rel, std::abs(se2_new - se2) / std::max(1e-5, se2));
    sg2 = sg2_new;
    se2 = se2_new;

    double ld_G = 0.0, pen_u = 0.0;
    for (int k = 0; k < n; ++k) {
      double dk = std::max(1e-7, sg2 * std::max(0.0, lp[k]) + se2);
      ld_G += std::log(dk);
      pen_u += 0.5 * v_rot[k] * v_rot[k] / dk;
    }
    ll_marg = sum_ll - pen_u - 0.5 * ld_G - 0.5 * ld_Huu;
    if (reml) ll_marg -= 0.5 * ld_Hbb;

    if (outer_it >= 4 && rel < tol) { converged = true; break; }
  }

  for (int i = 0; i < n; ++i) {
    double em = Op[i];
    for (int c = 0; c < p; ++c) em += Xp[size_t(c) * n + i] * beta[c];
    eta_marg[i] = em;
    eta_cond[i] = em + u[i];
    mu_cond[i] = inv_link(eta_cond[i], fid, lid);
  }
  double h2_est = sg2 / std::max(1e-8, sg2 + se2 + ((fid == 2) ? (M_PI * M_PI / 3.0) : 0.0));
  NumericMatrix V_out(p, p);
  std::copy(V_beta.begin(), V_beta.end(), V_out.begin());

  return List::create(
    Named("coefficients") = wrap(beta),
    Named("vcov") = V_out,
    Named("ranef") = wrap(u),
    Named("sigma2_g") = sg2,
    Named("sigma2_e") = se2,
    Named("h2") = h2_est,
    Named("dispersion") = 1.0,
    Named("eta_cond") = wrap(eta_cond),
    Named("eta_marg") = wrap(eta_marg),
    Named("fitted_cond") = wrap(mu_cond),
    Named("logLik") = ll_marg,
    Named("iter") = outer_it,
    Named("converged") = converged,
    Named("solver") = "spectral_laplace"
  );
}

// =============================================================================
// Exact 9-Point Gauss-Hermite Population-Averaged Marginal Predictions
//   Computes E_u[g^{-1}(eta_i + sqrt(var_u_i) * z)] with zero Monte Carlo noise!
// =============================================================================
// [[Rcpp::export]]
NumericVector gh_marginal_pred_cpp(NumericVector eta, NumericVector var_u,
                                   int fid, int lid, int ncores) {
  const int n = eta.size();
  NumericVector out(n);
  const double* ep = eta.begin();
  const double* vp = var_u.begin();
  double* op = out.begin();
  const int nth = (n >= 4096 && ncores > 1) ? ncores : 1;

  #pragma omp parallel for num_threads(nth) schedule(static)
  for (int i = 0; i < n; ++i) {
    double v = vp[i];
    if (v <= 1e-12 || lid == 0) {
      op[i] = inv_link(ep[i], fid, lid);
    } else if (lid == 1) {
      // Exact closed-form log-normal moment E[exp(eta + u)] = exp(eta + 0.5 * v)
      op[i] = std::exp(clamp_eta(ep[i] + 0.5 * v, fid, 1));
    } else if (lid == 3) {
      // Exact closed-form probit moment E[Phi(eta + u)] = Phi(eta / sqrt(1 + v))
      op[i] = norm_cdf(ep[i] / std::sqrt(1.0 + v));
    } else {
      double sd = std::sqrt(v);
      double acc = 0.0;
      for (int r = 0; r < GH9_N; ++r) {
        acc += GH9_W[r] * inv_link(ep[i] + sd * GH9_Z[r], fid, lid);
      }
      op[i] = acc;
    }
  }
  return out;
}
