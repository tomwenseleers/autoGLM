#ifndef AUTOSELECT_FAMILIES_H
#define AUTOSELECT_FAMILIES_H

#include <cmath>
#include <algorithm>
#include <vector>

namespace asel {

// Family IDs:
//  0 = gaussian
//  1 = poisson / quasipoisson
//  2 = binomial / quasibinomial
//  3 = Gamma
//  4 = inverse.gaussian
//  5 = NB2 (nbinom2 / nb): Var = mu + mu^2 / theta
//  6 = multinomial (CLR softmax)
//  7 = cox (Breslow partial likelihood)
//  8 = NB1 (nbinom1): Var = mu * (1 + phi), size_i = mu_i / phi
//  9 = beta (beta_family): y in (0, 1), precision phi > 0
// 10 = betabinomial: y = k / m in [0, 1], trials m = wt, precision phi > 0
// 11 = tweedie: Var = phi * mu^p, power p in (1, 2)
//
// Link IDs:
//  0 = identity, 1 = log, 2 = logit, 3 = probit, 4 = cloglog,
//  5 = sqrt, 6 = inverse, 7 = 1/mu^2, 8 = softmax

// 100% OpenMP thread-safe digamma (accurate to ~1e-15 on x > 0)
inline double digamma_fast(double x) {
  if (x <= 1e-15) x = 1e-15;
  double res = 0.0;
  while (x < 8.0) {
    res -= 1.0 / x;
    x += 1.0;
  }
  double inv = 1.0 / x;
  double inv2 = inv * inv;
  res += std::log(x) - 0.5 * inv
       - inv2 * (1.0 / 12.0
       - inv2 * (1.0 / 120.0
       - inv2 * (1.0 / 252.0
       - inv2 * (1.0 / 240.0
       - inv2 * (1.0 / 132.0)))));
  return res;
}

// 100% OpenMP thread-safe trigamma (accurate to ~1e-15 on x > 0)
inline double trigamma_fast(double x) {
  if (x <= 1e-15) x = 1e-15;
  double res = 0.0;
  while (x < 8.0) {
    res += 1.0 / (x * x);
    x += 1.0;
  }
  double inv = 1.0 / x;
  double inv2 = inv * inv;
  res += inv + 0.5 * inv2
       + inv2 * inv * (1.0 / 6.0
       - inv2 * (1.0 / 30.0
       - inv2 * (1.0 / 42.0
       - inv2 * (1.0 / 30.0
       - inv2 * (5.0 / 66.0)))));
  return res;
}

inline double clamp_eta(double eta, int fid, int lid) {
  if (!std::isfinite(eta)) eta = 0.0;
  switch (lid) {
    case 0: // identity
      if (fid == 1 || fid == 3 || fid == 4 || fid == 5 || fid == 8 || fid == 11) {
        return std::max(1e-10, std::min(1e12, eta));
      }
      if (fid == 2 || fid == 9 || fid == 10) {
        return std::max(1e-8, std::min(1.0 - 1e-8, eta));
      }
      return std::max(-1e12, std::min(1e12, eta));
    case 1: // log
      if (fid == 2 || fid == 9 || fid == 10) return std::max(-30.0, std::min(-1e-8, eta));
      return std::max(-25.0, std::min(25.0, eta));
    case 2: // logit
      return std::max(-18.0, std::min(18.0, eta));
    case 3: // probit
      return std::max(-7.5, std::min(7.5, eta));
    case 4: // cloglog
      return std::max(-25.0, std::min(3.6, eta));
    case 5: // sqrt
      return std::max(1e-6, std::min(1e6, eta));
    case 6: // inverse
      return std::max(1e-8, std::min(1e8, eta));
    case 7: // 1/mu^2
      return std::max(1e-8, std::min(1e8, eta));
    case 8: // softmax
      return std::max(-30.0, std::min(30.0, eta));
    default:
      return eta;
  }
}

inline double norm_cdf(double x) {
  return 0.5 * std::erfc(-x * 0.7071067811865475244);
}

inline double norm_pdf(double x) {
  return 0.39894228040143267794 * std::exp(-0.5 * x * x);
}

inline double inv_link(double eta, int fid, int lid) {
  eta = clamp_eta(eta, fid, lid);
  switch (lid) {
    case 0: return eta;
    case 1: return std::exp(eta);
    case 2: {
      if (eta >= 0.0) {
        double e = std::exp(-eta);
        return 1.0 / (1.0 + e);
      } else {
        double e = std::exp(eta);
        return e / (1.0 + e);
      }
    }
    case 3: return std::max(1e-12, std::min(1.0 - 1e-12, norm_cdf(eta)));
    case 4: return std::max(1e-12, std::min(1.0 - 1e-12, -std::expm1(-std::exp(eta))));
    case 5: return eta * eta;
    case 6: return 1.0 / eta;
    case 7: return 1.0 / std::sqrt(eta);
    default: return eta;
  }
}

inline double dmu_deta(double eta, double mu, int fid, int lid) {
  eta = clamp_eta(eta, fid, lid);
  switch (lid) {
    case 0: return 1.0;
    case 1: return std::max(1e-12, mu);
    case 2: return std::max(1e-12, mu * (1.0 - mu));
    case 3: return std::max(1e-12, norm_pdf(eta));
    case 4: {
      double ee = std::exp(eta);
      return std::max(1e-12, ee * std::exp(-ee));
    }
    case 5: return std::max(1e-12, 2.0 * eta);
    case 6: return -1.0 / (eta * eta);
    case 7: return -0.5 / (eta * std::sqrt(eta));
    default: return 1.0;
  }
}

// Variance function V(mu) (for NB2 theta=size; for NB1 theta=phi>0;
// for Beta/BetaBinom theta=phi>0; for Tweedie theta=p in (1,2))
inline double variance_fn(double mu, int fid, double theta) {
  switch (fid) {
    case 0: return 1.0;
    case 1: return std::max(1e-12, mu);
    case 2: return std::max(1e-12, mu * (1.0 - mu));
    case 3: return std::max(1e-12, mu * mu);
    case 4: return std::max(1e-12, mu * mu * mu);
    case 5: return std::max(1e-12, mu + (mu * mu) / std::max(1e-10, theta));
    case 8: return std::max(1e-12, mu * (1.0 + std::max(1e-8, theta)));
    case 9: return std::max(1e-12, mu * (1.0 - mu) / (1.0 + std::max(1e-8, theta)));
    case 10: return std::max(1e-12, mu * (1.0 - mu));
    case 11: {
      double p = std::max(1.01, std::min(1.99, theta));
      return std::max(1e-12, std::pow(std::max(1e-12, mu), p));
    }
    default: return 1.0;
  }
}

// Exact unit log-likelihood for families with non-GLM-canonical exact scores
// (NB1, Beta, Beta-Binomial, Tweedie, and standard families for exact logLik)
inline double nb1_loglik_obs(double y, double mu, double phi) {
  double m = std::max(1e-10, mu);
  double a = std::max(1e-8, phi);
  double r = m / a;
  double lp = -std::log1p(a);          // log(1 / (1 + a))
  double lq = std::log(a) + lp;       // log(a / (1 + a))
  return std::lgamma(y + r) - std::lgamma(r) - std::lgamma(y + 1.0) + r * lp + y * lq;
}

inline double beta_loglik_obs(double y, double mu, double phi) {
  double yy = std::max(1e-10, std::min(1.0 - 1e-10, y));
  double m  = std::max(1e-10, std::min(1.0 - 1e-10, mu));
  double ph = std::max(1e-6, phi);
  double a = m * ph;
  double b = (1.0 - m) * ph;
  return std::lgamma(ph) - std::lgamma(a) - std::lgamma(b)
       + (a - 1.0) * std::log(yy) + (b - 1.0) * std::log1p(-yy);
}

// Beta-binomial: y is proportion k/m in [0,1], wt is trial count m >= 1, phi is precision > 0
inline double betabinom_loglik_obs(double y, double m_trials, double mu, double phi) {
  double mt = std::max(1.0, m_trials);
  double k  = std::max(0.0, std::min(mt, y * mt));
  double m  = std::max(1e-10, std::min(1.0 - 1e-10, mu));
  double ph = std::max(1e-6, phi);
  double a = m * ph;
  double b = (1.0 - m) * ph;
  double lcomb = std::lgamma(mt + 1.0) - std::lgamma(k + 1.0) - std::lgamma(mt - k + 1.0);
  double lB_num = std::lgamma(k + a) + std::lgamma(mt - k + b) - std::lgamma(mt + ph);
  double lB_den = std::lgamma(a) + std::lgamma(b) - std::lgamma(ph);
  return lcomb + lB_num - lB_den;
}

// Exact Dunn & Smyth (2005) series log-density for Tweedie compound Poisson-Gamma (1 < p < 2)
inline double tweedie_loglik_obs(double y, double mu, double phi, double p) {
  double m  = std::max(1e-12, mu);
  double ph = std::max(1e-10, phi);
  double pp = std::max(1.02, std::min(1.98, p));
  double omp = 1.0 - pp;   // negative
  double tmp = 2.0 - pp;   // positive
  double t1  = std::pow(m, tmp) / (ph * tmp);
  if (y <= 1e-14) {
    return -t1;
  }
  double log_y = std::log(y);
  double alpha = tmp / omp; // negative
  double log_z = -alpha * log_y - alpha * std::log(pp - 1.0) - std::log(tmp) - (1.0 - alpha) * std::log(ph);
  // Peak index j_max = y^(2-p) / ((2-p)*phi)
  double j_peak_d = std::pow(y, tmp) / (tmp * ph);
  int j_max = std::max(1, static_cast<int>(std::round(j_peak_d)));
  auto log_W_term = [&](int j) -> double {
    double jd = static_cast<double>(j);
    return jd * log_z - std::lgamma(jd + 1.0) - std::lgamma(-jd * alpha);
  };
  double lmax = log_W_term(j_max);
  double sum_exp = 1.0;
  // Walk upward from j_max + 1
  for (int j = j_max + 1; j <= j_max + 400; ++j) {
    double lw = log_W_term(j) - lmax;
    if (lw < -37.0) break;
    sum_exp += std::exp(lw);
  }
  // Walk downward from j_max - 1
  for (int j = j_max - 1; j >= 1; --j) {
    double lw = log_W_term(j) - lmax;
    if (lw < -37.0) break;
    sum_exp += std::exp(lw);
  }
  double log_W = lmax + std::log(sum_exp);
  return (y * std::pow(m, omp) / omp - std::pow(m, tmp) / tmp) / ph + log_W - log_y;
}

// Unified per-observation (score_eta, weight_eta, neg2_loglik_or_dev) evaluator
// For standard GLMs (fid 0..5, 11): returns unit deviance * wt / phi (for deviance objective)
// and exact Fisher score g_i = d(ell)/d(eta) and Fisher weight w_i = E[-d^2(ell)/d(eta)^2].
// For exact non-canonical MLE families (fid 8=NB1, 9=Beta, 10=BetaBinom): returns -2*ell_i
// and exact score/Fisher weight wrt eta_i!
inline void obs_eval_eta(double y, double eta, double wt, double phi_i, double theta,
                         int fid, int lid,
                         double& out_mu, double& out_g, double& out_w, double& out_dev) {
  double ec = clamp_eta(eta, fid, lid);
  double mu = inv_link(ec, fid, lid);
  out_mu = mu;
  if (wt <= 0.0) {
    out_g = 0.0; out_w = 0.0; out_dev = 0.0;
    return;
  }
  double dm = dmu_deta(ec, mu, fid, lid);

  if (fid == 8) {
    // Exact NB1 MLE: phi_i is the NB1 overdispersion alpha > 0 (or theta if phi_i == 1)
    double a = std::max(1e-6, (phi_i > 0.0 && phi_i != 1.0) ? phi_i : std::max(1e-6, theta));
    double m = std::max(1e-10, mu);
    double r = m / a;
    double psi_yr = digamma_fast(y + r);
    double psi_r  = digamma_fast(r);
    double s_mu = (psi_yr - psi_r - std::log1p(a)) / a;
    // Exact negative Hessian wrt mu (positive definite expectation; guard with quasi-NB1 var)
    double h_obs = -(trigamma_fast(y + r) - trigamma_fast(r)) / (a * a);
    double h_q   = 1.0 / std::max(1e-12, m * (1.0 + a));
    double h_mu  = (std::isfinite(h_obs) && h_obs > 0.25 * h_q) ? h_obs : h_q;
    out_g   = wt * s_mu * dm;
    out_w   = std::max(1e-12, wt * h_mu * dm * dm);
    out_dev = -2.0 * wt * nb1_loglik_obs(y, m, a);
    return;
  }

  if (fid == 9) {
    // Exact Beta regression MLE: phi_i > 0 is precision
    double ph = std::max(1e-5, phi_i);
    double yy = std::max(1e-10, std::min(1.0 - 1e-10, y));
    double m  = std::max(1e-10, std::min(1.0 - 1e-10, mu));
    double a = m * ph, b = (1.0 - m) * ph;
    double y_star  = std::log(yy / (1.0 - yy));
    double mu_star = digamma_fast(a) - digamma_fast(b);
    double s_mu = ph * (y_star - mu_star);
    double h_mu = ph * ph * (trigamma_fast(a) + trigamma_fast(b));
    out_g   = wt * s_mu * dm;
    out_w   = std::max(1e-12, wt * h_mu * dm * dm);
    out_dev = -2.0 * wt * beta_loglik_obs(yy, m, ph);
    return;
  }

  if (fid == 10) {
    // Exact Beta-Binomial MLE: y in [0,1] is k/m, wt is trial count m >= 1, phi_i is precision > 0
    double ph = std::max(1e-5, phi_i);
    double mt = std::max(1.0, wt);
    double k  = std::max(0.0, std::min(mt, y * mt));
    double m  = std::max(1e-10, std::min(1.0 - 1e-10, mu));
    double a = m * ph, b = (1.0 - m) * ph;
    double s_mu = ph * (digamma_fast(k + a) - digamma_fast(mt - k + b) - digamma_fast(a) + digamma_fast(b));
    double h_obs = ph * ph * (trigamma_fast(a) + trigamma_fast(b) - trigamma_fast(k + a) - trigamma_fast(mt - k + b));
    double v_bb  = std::max(1e-12, m * (1.0 - m) * (mt + ph) / (mt * (1.0 + ph)));
    double h_q   = 1.0 / v_bb;
    double h_mu  = (std::isfinite(h_obs) && h_obs > 0.2 * h_q) ? h_obs : h_q;
    out_g   = s_mu * dm;
    out_w   = std::max(1e-12, h_mu * dm * dm);
    out_dev = -2.0 * betabinom_loglik_obs(y, mt, m, ph);
    return;
  }

  // Standard exponential-dispersion GLMs (0=Gauss, 1=Pois, 2=Binom, 3=Gamma, 4=IG, 5=NB2, 11=Tweedie)
  double ph = std::max(1e-12, phi_i);
  double vm = variance_fn(mu, fid, theta);
  double inv_pv = wt / (ph * vm);
  out_g = inv_pv * (y - mu) * dm;
  out_w = std::max(1e-12, inv_pv * dm * dm);

  double ud = 0.0;
  switch (fid) {
    case 0: {
      double r = y - mu;
      ud = r * r;
      break;
    }
    case 1: {
      double m = std::max(1e-12, mu);
      ud = (y <= 0.0) ? (2.0 * m) : (2.0 * (y * std::log(y / m) - (y - m)));
      break;
    }
    case 2: {
      double m = std::max(1e-12, std::min(1.0 - 1e-12, mu));
      double d = 0.0;
      if (y > 0.0) d += y * std::log(y / m);
      if (y < 1.0) d += (1.0 - y) * std::log((1.0 - y) / (1.0 - m));
      ud = 2.0 * d;
      break;
    }
    case 3: {
      double m = std::max(1e-12, mu);
      double yy = std::max(1e-12, y);
      ud = 2.0 * (-std::log(yy / m) + (yy - m) / m);
      break;
    }
    case 4: {
      double m = std::max(1e-12, mu);
      double yy = std::max(1e-12, y);
      double r = yy - m;
      ud = (r * r) / (m * m * yy);
      break;
    }
    case 5: {
      double m = std::max(1e-12, mu);
      double th = std::max(1e-10, theta);
      double d = 0.0;
      if (y > 0.0) d += y * std::log(y / m);
      d -= (y + th) * std::log((y + th) / (m + th));
      ud = 2.0 * d;
      break;
    }
    case 11: {
      double m = std::max(1e-12, mu);
      double p = std::max(1.01, std::min(1.99, theta));
      double y_pos = std::max(0.0, y);
      double term1 = (y_pos > 0.0) ? (std::pow(y_pos, 2.0 - p) / ((1.0 - p) * (2.0 - p))) : 0.0;
      double term2 = (y_pos > 0.0) ? (y_pos * std::pow(m, 1.0 - p) / (1.0 - p)) : 0.0;
      double term3 = std::pow(m, 2.0 - p) / (2.0 - p);
      ud = 2.0 * std::max(0.0, term1 - term2 + term3);
      break;
    }
    default: {
      double r = y - mu;
      ud = r * r;
      break;
    }
  }
  out_dev = wt * ud / ph;
}

inline double unit_deviance(double y, double mu, int fid, double theta) {
  switch (fid) {
    case 0: {
      double r = y - mu;
      return r * r;
    }
    case 1: {
      double m = std::max(1e-12, mu);
      if (y <= 0.0) return 2.0 * m;
      return 2.0 * (y * std::log(y / m) - (y - m));
    }
    case 2: {
      double m = std::max(1e-12, std::min(1.0 - 1e-12, mu));
      double d = 0.0;
      if (y > 0.0) d += y * std::log(y / m);
      if (y < 1.0) d += (1.0 - y) * std::log((1.0 - y) / (1.0 - m));
      return 2.0 * d;
    }
    case 3: {
      double m = std::max(1e-12, mu);
      double yy = std::max(1e-12, y);
      return 2.0 * (-std::log(yy / m) + (yy - m) / m);
    }
    case 4: {
      double m = std::max(1e-12, mu);
      double yy = std::max(1e-12, y);
      double r = yy - m;
      return (r * r) / (m * m * yy);
    }
    case 5: {
      double m = std::max(1e-12, mu);
      double th = std::max(1e-10, theta);
      double d = 0.0;
      if (y > 0.0) d += y * std::log(y / m);
      d -= (y + th) * std::log((y + th) / (m + th));
      return 2.0 * d;
    }
    case 8: {
      double m = std::max(1e-10, mu);
      double a = std::max(1e-6, theta);
      double ll_sat = (y > 0.0) ? nb1_loglik_obs(y, y, a) : 0.0;
      return std::max(0.0, 2.0 * (ll_sat - nb1_loglik_obs(y, m, a)));
    }
    case 9: {
      double yy = std::max(1e-10, std::min(1.0 - 1e-10, y));
      double m  = std::max(1e-10, std::min(1.0 - 1e-10, mu));
      double ph = std::max(1e-5, theta);
      return std::max(0.0, 2.0 * (beta_loglik_obs(yy, yy, ph) - beta_loglik_obs(yy, m, ph)));
    }
    case 10: {
      double m = std::max(1e-10, std::min(1.0 - 1e-10, mu));
      double ph = std::max(1e-5, theta);
      double ll_sat = (y > 1e-10 && y < 1.0 - 1e-10) ? betabinom_loglik_obs(y, 1.0, y, ph) : 0.0;
      return std::max(0.0, 2.0 * (ll_sat - betabinom_loglik_obs(y, 1.0, m, ph)));
    }
    case 11: {
      double m = std::max(1e-12, mu);
      double p = std::max(1.01, std::min(1.99, theta));
      double y_pos = std::max(0.0, y);
      double t1 = (y_pos > 0.0) ? (std::pow(y_pos, 2.0 - p) / ((1.0 - p) * (2.0 - p))) : 0.0;
      double t2 = (y_pos > 0.0) ? (y_pos * std::pow(m, 1.0 - p) / (1.0 - p)) : 0.0;
      double t3 = std::pow(m, 2.0 - p) / (2.0 - p);
      return 2.0 * std::max(0.0, t1 - t2 + t3);
    }
    default: {
      double r = y - mu;
      return r * r;
    }
  }
}

// Exact Breslow partial deviance (-2 * partial_loglik), score, and diagonal Fisher info.
// Assumes rows are ordered in DESCENDING time (tied times contiguous).
inline double cox_breslow(const double* eta, const double* time_desc,
                          const double* status_desc, const double* wt_desc,
                          int n, std::vector<double>& grad,
                          std::vector<double>& hess_diag) {
  grad.assign(n, 0.0);
  hess_diag.assign(n, 0.0);
  std::vector<double> ex(n);
  double max_e = -1e30;
  for (int i = 0; i < n; ++i) {
    double e = std::max(-25.0, std::min(25.0, eta[i]));
    if (e > max_e) max_e = e;
  }
  for (int i = 0; i < n; ++i) {
    double e = std::max(-25.0, std::min(25.0, eta[i])) - max_e;
    ex[i] = wt_desc[i] * std::exp(e);
  }
  std::vector<double> S0(n, 0.0);
  double cum = 0.0;
  int i = 0;
  while (i < n) {
    int j = i;
    while (j < n && time_desc[j] == time_desc[i]) {
      cum += ex[j];
      ++j;
    }
    for (int k = i; k < j; ++k) S0[k] = std::max(1e-30, cum);
    i = j;
  }
  double pll = 0.0;
  double cum_h1 = 0.0;
  double cum_h2 = 0.0;
  int end = n - 1;
  while (end >= 0) {
    int start = end;
    double d_sum = 0.0;
    while (start >= 0 && time_desc[start] == time_desc[end]) {
      if (status_desc[start] > 0.5) {
        double wj = wt_desc[start];
        double ej = std::max(-25.0, std::min(25.0, eta[start])) - max_e;
        pll += wj * (ej - std::log(S0[end]));
        d_sum += wj;
      }
      --start;
    }
    if (d_sum > 0.0) {
      cum_h1 += d_sum / S0[end];
      cum_h2 += d_sum / (S0[end] * S0[end]);
    }
    for (int k = start + 1; k <= end; ++k) {
      double haz = ex[k] * cum_h1;
      grad[k] = (status_desc[k] > 0.5 ? wt_desc[k] : 0.0) - haz;
      double h = haz - ex[k] * ex[k] * cum_h2;
      hess_diag[k] = std::max(1e-10, h);
    }
    end = start;
  }
  return -2.0 * pll;
}

// Exact softmax multinomial deviance (-2 * loglik), gradient, and diagonal Fisher info.
// eta is n x K (column-major), Y is n x K (counts or 0/1 indicators), wt is n.
inline double multinom_eval(const double* eta, const double* Y, const double* wt,
                            int n, int K, std::vector<double>& probs,
                            std::vector<double>& grad,
                            std::vector<double>& hess_diag) {
  probs.resize(size_t(n) * K);
  grad.resize(size_t(n) * K);
  hess_diag.resize(size_t(n) * K);
  double nll2 = 0.0;
  for (int i = 0; i < n; ++i) {
    double mx = -1e30;
    double row_tot = 0.0;
    for (int k = 0; k < K; ++k) {
      double e = std::max(-30.0, std::min(30.0, eta[size_t(k) * n + i]));
      if (e > mx) mx = e;
      row_tot += Y[size_t(k) * n + i];
    }
    double denom = 0.0;
    for (int k = 0; k < K; ++k) {
      double e = std::max(-30.0, std::min(30.0, eta[size_t(k) * n + i])) - mx;
      double p = std::exp(e);
      probs[size_t(k) * n + i] = p;
      denom += p;
    }
    double wi = wt[i];
    double log_den = std::log(std::max(1e-30, denom));
    for (int k = 0; k < K; ++k) {
      size_t idx = size_t(k) * n + i;
      double p = probs[idx] / denom;
      probs[idx] = p;
      double yik = Y[idx];
      if (yik > 0.0) {
        double e = std::max(-30.0, std::min(30.0, eta[idx])) - mx;
        nll2 -= 2.0 * wi * yik * (e - log_den);
      }
      grad[idx] = wi * (yik - row_tot * p);
      hess_diag[idx] = std::max(1e-10, wi * row_tot * p * (1.0 - p));
    }
  }
  return nll2;
}

} // namespace asel

#endif // AUTOSELECT_FAMILIES_H
