// Nested-model tests on an independent validation set. R constructs the
// rank-revealing QR decompositions. Workers touch only ordinary C++ memory.
#include <Rcpp.h>
#include "families.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <random>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {
using Vec = std::vector<double>;
using RNG = std::mt19937_64;

int threads(int requested, int jobs) {
#ifdef _OPENMP
  return std::max(1, std::min({requested, jobs, omp_get_max_threads(),
                               omp_get_thread_limit()}));
#else
  return 1;
#endif
}

// Fixed blocks of draws, each with a SplitMix64-mixed seed. No dependence
// on thread assignment, scheduling, R's RNG, or the number of workers.
RNG generator(int seed, int stream, int block) {
  uint64_t x = (uint64_t(stream) << 32) + uint64_t(block);
  x += UINT64_C(0x9e3779b97f4a7c15) * (uint64_t(seed) + 1);
  x = (x ^ (x >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
  x = (x ^ (x >> 27)) * UINT64_C(0x94d049bb133111eb);
  return RNG(x ^ (x >> 31));
}

bool in_tail(double draw, double observed) {
  return draw >= observed - 1e-10 * std::max(1.0, observed);
}

double inner(const double *x, const double *y, int n) {
  return std::inner_product(x, x + n, y, 0.0);
}
} // namespace

// Local RNG: allocating a discovery sample must not change .Random.seed.
// [[Rcpp::export(rng = false)]]
Rcpp::IntegerVector holdout_folds_cpp(int n, int K, int seed) {
  if (K < 1 || n < K) Rcpp::stop("Invalid fold count.");
  Rcpp::IntegerVector id(n);
  for (int i = 0; i < n; ++i) id[i] = K == 1 ? int(i % 3 == 0) : 1 + i % K;
  auto rng = generator(seed, 0, 0x7fffffff);
  std::shuffle(id.begin(), id.end(), rng);
  return id;
}

// For X = QR, dropping columns J imposes (R^{-T} E_J)' Q' mu = 0.
// Project Q'y onto that contrast space. One factorisation serves all groups.
// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector partial_ss_cpp(Rcpp::NumericMatrix R, Rcpp::NumericVector qty,
                                   Rcpp::IntegerVector group, int ng, int ncores) {
  const int p = R.ncol();
  if (R.nrow() != p || qty.size() != p || group.size() != p || ng < 1 || ng > p)
    Rcpp::stop("Inconsistent dimensions in Gaussian group contrasts.");
  std::vector<std::vector<int>> cols(ng);
  for (int j = 0; j < p; ++j) {
    if (group[j] < 0 || group[j] > ng) Rcpp::stop("Invalid group index.");
    if (group[j]) cols[group[j] - 1].push_back(j);
  }
  const double *r = R.begin(), *z = qty.begin();
  Vec ss(ng, 0.0), work(size_t(p) * p);
  [[maybe_unused]] const int nt = threads(ncores, ng);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(nt) if(nt > 1)
#endif
  for (int g = 0; g < ng; ++g) {
    for (size_t t = 0; t < cols[g].size(); ++t) {
      const int j = cols[g][t];
      double *v = work.data() + size_t(j) * p;
      for (int i = j; i < p; ++i) {
        const double *col = r + size_t(i) * p;
        v[i] = ((i == j ? 1.0 : 0.0) - inner(col + j, v + j, i - j)) / col[i];
      }
      // Twice-reorthogonalised block contrasts for multi-column terms.
      for (int pass = 0; pass < 2; ++pass) {
        for (size_t k = 0; k < t; ++k) {
          const double *u = work.data() + size_t(cols[g][k]) * p;
          const double dot = inner(u, v, p);
          for (int i = 0; i < p; ++i) v[i] -= dot * u[i];
        }
      }
      const double scale = std::sqrt(inner(v, v, p));
      for (int i = 0; i < p; ++i) v[i] /= scale;
      const double score = inner(v, z, p);
      ss[g] += score * score;
    }
  }
  return Rcpp::wrap(ss);
}

// The Gaussian parametric null bootstrap can simulate the exact pivot.
// [[Rcpp::export(rng = false)]]
Rcpp::IntegerVector bootstrap_f_cpp(Rcpp::NumericVector stat, Rcpp::IntegerVector df1,
                                    int df2, int B, int seed, int ncores) {
  const int ng = stat.size();
  if (df1.size() != ng || B < 1 || df2 < 1) Rcpp::stop("Invalid F bootstrap inputs.");
  const Vec obs(stat.begin(), stat.end());
  const std::vector<int> df(df1.begin(), df1.end());
  std::vector<int> tail(ng);
  constexpr int chunk = 256;
  const int blocks = 1 + (B - 1) / chunk;
  [[maybe_unused]] const int nt = threads(ncores, blocks);
  for (int g = 0; g < ng; ++g) {
    if (df[g] < 1 || !std::isfinite(obs[g])) Rcpp::stop("Invalid F statistic.");
    int hits = 0;
    for (int base = 0; base < blocks; base += 4096) {
      Rcpp::checkUserInterrupt();
      const int end = std::min(base + 4096, blocks);
#ifdef _OPENMP
#pragma omp parallel for reduction(+:hits) num_threads(nt) if(nt > 1)
#endif
      for (int k = base; k < end; ++k) {
        auto rng = generator(seed, g, k);
        std::fisher_f_distribution<double> sim(df[g], df2);
        const int n = std::min(chunk, B - k * chunk);
        for (int j = 0; j < n; ++j) hits += in_tail(sim(rng), obs[g]);
      }
    }
    tail[g] = hits;
  }
  return Rcpp::wrap(tail);
}

namespace {
// Shared by the fast canonical GLMs and the other likelihoods. Fixed-size
// blocks make streams independent of the number of threads. Only the main
// thread calls the R API, including interrupt checks and error reporting.
template <typename Draw>
Rcpp::List resample_null(int B, int seed, int stream, int nt, double observed,
                         double scale, Draw draw) {
  constexpr int chunk = 8;
  const int blocks = 1 + (B - 1) / chunk;
  int hits = 0, failed = 0, errors = 0;
  for (int base = 0; base < blocks; base += 32 * nt) {
    Rcpp::checkUserInterrupt();
    const int end = std::min(base + 32 * nt, blocks);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) reduction(+:hits,failed,errors) num_threads(nt) if(nt > 1)
#endif
    for (int k = base; k < end; ++k) {
#ifdef _OPENMP
      const int worker = omp_get_thread_num();
#else
      const int worker = 0;
#endif
      auto rng = generator(seed, stream, k);
      const int count = std::min(chunk, B - k * chunk);
      try {
        for (int b = 0; b < count; ++b) {
          double value = 0.0;
          if (!draw(worker, rng, value) || !std::isfinite(value)) ++failed;
          else hits += in_tail(value, observed);
        }
      } catch (...) {
        ++errors;
      }
    }
    if (errors) Rcpp::stop("Native bootstrap workspace or random generation failed.");
  }
  return Rcpp::List::create(Rcpp::Named("status") = "ok",
                            Rcpp::Named("stat") = observed,
                            Rcpp::Named("scale") = scale,
                            Rcpp::Named("exceedances") = hits,
                            Rcpp::Named("failed") = failed);
}

inline double beta_draw(RNG& rng, double mu, double precision) {
  if (mu <= 0.0 || mu >= 1.0) return mu;
  const double a = std::gamma_distribution<double>(mu * precision)(rng);
  const double b = std::gamma_distribution<double>((1 - mu) * precision)(rng);
  return a + b > 0.0 ? a / (a + b) : double(std::bernoulli_distribution(mu)(rng));
}

bool count_draw(RNG& rng, double mean, double size, double& value) {
  if (mean == 0) { value = 0; return true; }
  if (!(mean > 0 && mean < 1e12)) return false;
  const double rate = size > 0 ?
    std::gamma_distribution<double>(size, mean / size)(rng) : mean;
  if (!std::isfinite(rate) || rate > 1e12) return false;
  value = rate > 0 ? double(std::poisson_distribution<long long>(rate)(rng)) : 0.0;
  return true;
}

// Quasi-likelihood specifies moments only. The R layer identifies the
// chosen working distribution explicitly in the returned table.
enum QuasiLaw { Ordinary = 0, ScaledPoisson = 1, BetaBinomial = 2, Beta = 3 };

double estimate_scale(int family, int law, int rank, const Vec& y,
                      const Vec& mu, const Vec& w) {
  if (!law && family != 0 && family != 3 && family != 4) return 1.0;
  double ss = 0.0, extra = 0.0;
  const int n = y.size();
  for (int i = 0; i < n; ++i) {
    const double r = (family == 2 ? y[i] / w[i] : y[i]) - mu[i];
    const double v = asel::variance_fn(mu[i], family, 1.0);
    ss += w[i] * r * r / v;
    extra += w[i] - 1.0;
  }
  const double phi = ss / (n - rank);
  if (law == BetaBinomial)
    return extra > 0 ? std::clamp((phi - 1) * n / extra, 0.0, 1.0 - 1e-8) : 0.0;
  if (law == Beta) return std::clamp(phi, 1e-8, 1.0 - 1e-8);
  return phi;
}

double binomial_draw(RNG& rng, double mu, int trials, int law, double scale) {
  if (law == Beta) return beta_draw(rng, mu, (1.0 - scale) / scale);
  if (trials == 1) return double(std::generate_canonical<double, 53>(rng) < mu);
  if (law == BetaBinomial && scale > 0)
    mu = beta_draw(rng, mu, (1.0 - scale) / scale);
  return std::binomial_distribution<int>(trials, mu)(rng);
}

struct Model {
  const int n, p, family, link;
  const double theta;
  Vec x, trials;
  Model(Rcpp::NumericMatrix Q, Rcpp::NumericVector w, int fam, int lnk, double size) :
    n(Q.nrow()), p(Q.ncol()), family(fam), link(lnk), theta(size),
    x(Q.size()), trials(w.begin(), w.end()) {
    for (int j = 0; j < p; ++j)
      for (int i = 0; i < n; ++i) x[size_t(i) * p + j] = Q(i, j);
  }

  // Binomial responses are numbers of successes; loglik omits constants.
  // Compute small tail probabilities directly to avoid cancellation.
  double evaluate(const Vec& y, const Vec& eta, double *score, double *info) const {
    double ll = 0.0;
    for (int i = 0; i < n; ++i) {
      const double e = eta[i], a = y[i];
      double s, h;
      if (family == 1) { // log Poisson
        const double mu = std::exp(e);
        ll += a * e - mu;
        s = a - mu;
        h = mu;
      } else if (family == 5 || link == 2) { // NB2 log or binomial logit
        const double t = family == 5 ? e - std::log(theta) : e;
        const double b = family == 5 ? theta : trials[i] - a;
        const double u = std::exp(-std::abs(t));
        const double small = u / (1.0 + u);
        ll -= (a + b) * std::log1p(u) + (t > 0 ? b * t : -a * t);
        s = t > 0 ? (a + b) * small - b : a - (a + b) * small;
        h = (a + b) * small * (1.0 - small);
      } else if (link == 3) { // binomial probit
        const double b = trials[i] - a;
        const double z = std::abs(e);
        const double u = 0.5 * std::erfc(z * 0.70710678118654752440);
        const double rare = e > 0 ? b : a, other = e > 0 ? a : b;
        const double d = 0.398942280401432678 * std::exp(-0.5 * z * z);
        const double v = d / (1.0 - u);
        ll += other * std::log1p(-u);
        s = other * v;
        h = other * v * (v + z);
        if (rare > 0.0) {
          if (u == 0.0) return -std::numeric_limits<double>::infinity();
          const double mills = d / u;
          ll += rare * std::log(u);
          s -= rare * mills;
          h += rare * mills * (mills - z);
        }
        if (e <= 0.0) s = -s;
      } else { // binomial complementary log-log
        const double b = trials[i] - a;
        const double u = std::exp(e);
        const double v = u > 700.0 ? 0.0 : (u == 0.0 ? 1.0 : u / std::expm1(u));
        if (a > 0) ll += a * std::log(-std::expm1(-u));
        if (b > 0) ll -= b * u;
        if (!std::isfinite(u)) return -std::numeric_limits<double>::infinity();
        s = a * v - b * u;
        h = a * v * std::max(0.0, u + v - 1.0) + b * u;
      }
      if (score) { score[i] = s; info[i] = h; }
    }
    return ll;
  }

  bool means(const Vec& eta, Vec& mu) const {
    for (int i = 0; i < n; ++i) {
      const double t = eta[i];
      if (family != 2) mu[i] = std::exp(t);
      else if (link == 2) mu[i] = 1.0 / (1.0 + std::exp(-t));
      else if (link == 3) mu[i] = 0.5 * std::erfc(-t * 0.70710678118654752440);
      else mu[i] = -std::expm1(-std::exp(t));
      if (!std::isfinite(mu[i]) || mu[i] > 1e12) return false;
    }
    return true;
  }

  bool simulate(RNG& rng, const Vec& mu, Vec& y, int law, double scale) const {
    for (int i = 0; i < n; ++i) {
      if (family == 2) {
        y[i] = binomial_draw(rng, mu[i], int(trials[i]), law, scale);
      } else {
        const double a = law == ScaledPoisson ? scale : 1.0;
        if (!count_draw(rng, mu[i] / a, family == 5 ? theta : 0.0, y[i])) return false;
        y[i] *= a;
      }
    }
    return true;
  }
};

// Small dense Newton systems after restricting to the selected columns.
// Workspaces are allocated once, on the main thread.
struct Workspace {
  Vec score, info, H, g, delta, proposal, y, eta;
  Workspace(int n, int p) :
    score(n), info(n), H(size_t(p) * p), g(p), delta(n), proposal(n), y(n), eta(n) {}

  // Lower triangle Cholesky solve in place. No ridge on singular fits.
  bool solve(int p) {
    double max_diag = 0.0;
    for (int j = 0; j < p; ++j) max_diag = std::max(max_diag, H[size_t(j) * p + j]);
    for (int j = 0; j < p; ++j) {
      double *row = H.data() + size_t(j) * p;
      for (int k = 0; k < j; ++k) {
        const double *prev = H.data() + size_t(k) * p;
        row[k] = (row[k] - inner(row, prev, k)) / prev[k];
      }
      const double d = row[j] - inner(row, row, j);
      if (!(d > max_diag * 1e-13)) return false;
      row[j] = std::sqrt(d);
      g[j] = (g[j] - inner(row, g.data(), j)) / row[j];
    }
    for (int j = p - 1; j >= 0; --j) {
      const double *row = H.data() + size_t(j) * p;
      g[j] /= row[j];
      for (int k = 0; k < j; ++k) g[k] -= row[k] * g[j];
    }
    return true;
  }

  // The null uses the first p0 columns of Q. A null predictor is therefore
  // a feasible starting point for the larger refit, including the offset.
  bool fit(const Model& m, int p, double& ll) {
    if (!p) {
      ll = m.evaluate(y, eta, nullptr, nullptr);
      return std::isfinite(ll);
    }
    for (int iter = 0; iter < 80; ++iter) {
      ll = m.evaluate(y, eta, score.data(), info.data());
      if (!std::isfinite(ll)) return false;
      std::fill(g.begin(), g.begin() + p, 0.0);
      std::fill(H.begin(), H.begin() + size_t(p) * p, 0.0);
      for (int i = 0; i < m.n; ++i) {
        const double *x = m.x.data() + size_t(i) * m.p;
        for (int j = 0; j < p; ++j) {
          g[j] += score[i] * x[j];
          const double w = info[i] * x[j];
          double *row = H.data() + size_t(j) * p;
          for (int k = 0; k <= j; ++k) row[k] += w * x[k];
        }
      }
      if (!solve(p)) return false;
      double max_step = 0.0;
      for (int i = 0; i < m.n; ++i) {
        delta[i] = inner(m.x.data() + size_t(i) * m.p, g.data(), p);
        max_step = std::max(max_step, std::abs(delta[i]));
      }
      const double gain = inner(delta.data(), score.data(), m.n);
      if (!std::isfinite(gain) || !std::isfinite(max_step)) return false;
      // A vanishing score alone can also indicate complete separation.
      if (max_step < 1e-7 && std::abs(gain) < 1e-10) return true;
      double step = std::min(1.0, 8.0 / max_step);
      bool accepted = false;
      for (int attempt = 0; attempt < 30; ++attempt) {
        for (int i = 0; i < m.n; ++i) proposal[i] = eta[i] + step * delta[i];
        const double trial = m.evaluate(y, proposal, nullptr, nullptr);
        if (std::isfinite(trial) &&
            trial >= ll + 1e-4 * step * gain - 1e-12 * (1 + std::abs(ll))) {
          eta.swap(proposal);
          accepted = true;
          break;
        }
        step *= 0.5;
      }
      if (!accepted) return false;
    }
    return false;
  }
};
} // namespace

// [[Rcpp::export(rng = false)]]
Rcpp::List bootstrap_lrt_cpp(Rcpp::NumericMatrix Q, int p0, Rcpp::NumericVector y,
                             Rcpp::NumericVector offset, Rcpp::NumericVector trials,
                             int family, int link, double theta, int law,
                             int B, int seed, int stream, int ncores) {
  const int n = Q.nrow(), p = Q.ncol();
  if (p0 < 0 || p0 >= p || p >= n || y.size() != n || offset.size() != n ||
      trials.size() != n || B < 1 || !(theta > 0) ||
      !(((family == 1 || family == 5) && link == 1) ||
        (family == 2 && link >= 2 && link <= 4)))
    Rcpp::stop("Invalid bootstrap design, family or link.");
  Model m(Q, trials, family, link, theta);
  Workspace obs(n, p);
  std::copy(y.begin(), y.end(), obs.y.begin());
  std::copy(offset.begin(), offset.end(), obs.eta.begin());
  Vec mu(n);
  double null_ll, full_ll;
  if (!obs.fit(m, p0, null_ll) || !m.means(obs.eta, mu))
    return Rcpp::List::create(Rcpp::Named("status") = "null_refit_failed");
  const Vec start = obs.eta;
  if (!obs.fit(m, p, full_ll) || full_ll < null_ll - 1e-7)
    return Rcpp::List::create(Rcpp::Named("status") = "full_refit_failed");
  const double observed = std::max(0.0, 2.0 * (full_ll - null_ll));

  const double scale = estimate_scale(family, law, p0, obs.y, mu, m.trials);
  if (!std::isfinite(scale) || (law == ScaledPoisson && !(scale > 0)))
    return Rcpp::List::create(Rcpp::Named("status") = "invalid_null_scale");
  const int nt = threads(ncores, 1 + (B - 1) / 8);
  std::vector<Workspace> work(nt, Workspace(n, p));
  return resample_null(B, seed, stream, nt, observed, scale,
    [&](int worker, RNG& rng, double& value) {
      auto& ws = work[worker];
      ws.eta = start;
      double l0, l1;
      if (!m.simulate(rng, mu, ws.y, law, scale) || !ws.fit(m, p0, l0) ||
          !ws.fit(m, p, l1) || l1 < l0 - 1e-7) return false;
      value = std::max(0.0, 2.0 * (l1 - l0));
      return true;
    });
}

namespace {
#include "holdout_models.h"
} // namespace

// [[Rcpp::export(rng = false)]]
Rcpp::List bootstrap_model_cpp(Rcpp::NumericMatrix Q, int p0, Rcpp::NumericMatrix y,
                               Rcpp::NumericMatrix offset, Rcpp::NumericVector weights,
                               int family, int link, int law, double theta,
                               double nu, double lod, Rcpp::NumericVector initial,
                               int B, int seed, int stream, int ncores) {
  const int n = Q.nrow(), p = Q.ncol(), m = offset.ncol();
  if (p0 < 0 || p0 >= p || p >= n || y.nrow() != n || offset.nrow() != n ||
      weights.size() != n || B < 1 || !(theta > 0) || !(nu > 0) ||
      family < 0 || family > Tobit || m < 1 ||
      ((family == DM || family == Multinomial) ? m < 2 : m != 1) ||
      y.ncol() != (family == Cox ? 2 : m) || double(n) * m > INT_MAX ||
      double(n) * p > INT_MAX || double(m) * p * 8 > INT_MAX)
    Rcpp::stop("Invalid model, dimensions or distribution parameters.");
  const Design d(Q, offset, weights, family, link, law, theta, nu, lod);
  if (initial.size() != d.dim) Rcpp::stop("Inconsistent initial predictor dimensions.");
  Refit obs(d, Vec(y.begin(), y.end()));
  std::copy(initial.begin(), initial.end(), obs.b.begin());
  double null_loss, full_loss;
  if (!obs.fit(p0, null_loss))
    return Rcpp::List::create(Rcpp::Named("status") = "null_refit_failed");
  const NullLaw sampler(obs, p0);
  if (!std::isfinite(sampler.scale) || (law != BetaBinomial && sampler.scale <= 0))
    return Rcpp::List::create(Rcpp::Named("status") = "invalid_null_scale");
  if (!obs.fit(p, full_loss) || full_loss > null_loss + 1e-7)
    return Rcpp::List::create(Rcpp::Named("status") = "full_refit_failed");
  const double observed = std::max(0.0, 2 * (null_loss - full_loss));
  const int nt = threads(ncores, 1 + (B - 1) / 8);
  std::vector<Refit> work(nt, obs);
  return resample_null(B, seed, stream, nt, observed, sampler.scale,
    [&](int worker, RNG& rng, double& value) {
      auto& ws = work[worker];
      ws.b = sampler.start;
      double l0, l1;
      if (!sampler.simulate(ws, rng) || !ws.fit(p0, l0) ||
          !ws.fit(p, l1) || l1 > l0 + 1e-7) return false;
      value = std::max(0.0, 2 * (l0 - l1));
      return true;
    });
}
