// Native held-out refits for noncanonical, censored, mixture and joint models.
// Included inside the private namespace in holdout.cpp.
enum ExtraFamily { Multinomial = 6, Cox = 7, ZIP = 8, ZINB = 9, DM = 10,
                   Student = 11, Tobit = 12 };
constexpr double bad = std::numeric_limits<double>::infinity();

// Limited-memory BFGS on the orthonormal design. The number of stored
// directions is independent of the number of response categories.
struct Optim {
  static constexpr int memory = 7;
  int dim;
  Vec g, next_g, proposal, dir, s, v;
  double rho[memory]{}, alpha[memory]{};

  explicit Optim(int d) : dim(d), g(d), next_g(d), proposal(d), dir(d),
                         s(size_t(d) * memory), v(size_t(d) * memory) {}

  template <typename Objective>
  bool minimize(Vec& b, double& value, Objective eval) {
    value = eval(b, g);
    if (!std::isfinite(value)) return false;
    int count = 0;
    double scaling = 1;
    for (int step = 0; step < 160; ++step) {
      double norm = 0.0;
      for (double z : g) norm = std::max(norm, std::abs(z));
      if (!std::isfinite(norm)) return false;
      if (norm < 1e-7) return true;
      dir = g;
      const int first = std::max(0, count - memory);
      for (int l = count - 1; l >= first; --l) {
        const int j = l % memory, k = j * dim;
        alpha[j] = rho[j] * inner(&s[k], dir.data(), dim);
        for (int i = 0; i < dim; ++i) dir[i] -= alpha[j] * v[k + i];
      }
      for (double& z : dir) z *= scaling;
      for (int l = first; l < count; ++l) {
        const int j = l % memory, k = j * dim;
        const double a = alpha[j] - rho[j] * inner(&v[k], dir.data(), dim);
        for (int i = 0; i < dim; ++i) dir[i] += a * s[k + i];
      }
      double slope = inner(dir.data(), g.data(), dim);
      if (!(slope > 0) || !std::isfinite(slope)) return false;
      double factor = 1, trial = bad;
      for (int l = 0; l < 50; ++l) {
        for (int i = 0; i < dim; ++i) proposal[i] = b[i] - factor * dir[i];
        trial = eval(proposal, next_g);
        if (std::isfinite(trial) && trial <= value - 1e-4 * factor * slope +
            1e-13 * (1 + std::abs(value))) break;
        factor *= 0.5;
        trial = bad;
      }
      if (!std::isfinite(trial)) return norm < 1e-5;
      double sy = 0, yy = 0;
      for (int i = 0; i < dim; ++i) {
        const double dy = next_g[i] - g[i];
        sy += (proposal[i] - b[i]) * dy;
        yy += dy * dy;
      }
      if (sy > 1e-18 && yy > 0) {
        const int j = count++ % memory, k = j * dim;
        for (int i = 0; i < dim; ++i) {
          s[k + i] = proposal[i] - b[i];
          v[k + i] = next_g[i] - g[i];
        }
        rho[j] = 1.0 / sy;
        scaling = std::clamp(sy / yy, 1e-12, 1e8);
      }
      value = trial;
      b.swap(proposal);
      g.swap(next_g);
    }
    return inner(g.data(), g.data(), dim) < 1e-9;
  }
};

// log (a)_k and its derivative, for a>0, integer k>=0. Recurrence for
// small arguments, stable log-Gamma and digamma differences for large k.
// Avoid non-reentrant lgamma/signgam and R's special functions in workers.
struct Rising {
  double logval = 0, grad = 0;
  static double correction(double z) {
    const double t = 1 / (z * z);
    return (1.0/12 + t * (-1.0/360 + t * (1.0/1260 - t/1680))) / z;
  }
  static double psi_correction(double z) {
    const double t = 1 / (z * z);
    return -0.5/z - t * (1.0/12 - t * (1.0/120 - t * (1.0/252 - t/240)));
  }
  Rising(double a, int k) {
    while (k && (a < 10 || k < 5)) {
      logval += std::log(a);
      grad += 1.0 / a;
      ++a;
      --k;
    }
    if (k) {
      const double b = a + k, t = std::log1p(k / a);
      logval += k * std::log(a) + (b - 0.5) * t - k + correction(b) - correction(a);
      grad += t + psi_correction(b) - psi_correction(a);
    }
  }
};

inline double logistic(double t) { return 1.0 / (1.0 + std::exp(-t)); }

struct Design {
  const int n, p, m, family, link, law, k, dim;
  const double theta, df, lod;
  const Vec x, off, w;
  Design(Rcpp::NumericMatrix Q, Rcpp::NumericMatrix offset, Rcpp::NumericVector weights,
         int fid, int lid, int quasi, double size, double nu, double limit) :
    n(Q.nrow()), p(Q.ncol()), m(offset.ncol()), family(fid), link(lid), law(quasi),
    k(fid == Multinomial ? m - 1 : m),
    dim(p * k + (fid == ZIP || fid == ZINB || fid == Student || fid == Tobit)),
    theta(size), df(nu), lod(limit), x(Q.begin(), Q.end()),
    off(offset.begin(), offset.end()), w(weights.begin(), weights.end()) {}

  double mean(double t) const {
    // Respect the original link domains, including power links.
    if (!std::isfinite(t)) return bad;
    if (link == 0) return t;
    if (link == 1) return std::exp(t);
    if (link == 5 && t >= 0) return t * t;
    if (link == 6 && (t > 0 || (family == 0 && t < 0))) return 1 / t;
    if (link == 7 && t > 0) return 1 / std::sqrt(t);
    return bad;
  }
};

struct Refit {
  const Design& d;
  Optim optimizer;
  Vec y, b, eta, grad, mu, row;
  std::vector<int> order;
  Refit(const Design& design, const Vec& obs) :
    d(design), optimizer(d.dim), y(obs), b(d.dim),
    eta(d.off.size()), grad(d.off.size()), mu(d.off.size()), row(d.m), order(d.n) {}

  // Negative log likelihood and derivatives with respect to the linear
  // predictors. Constants cancel between the reduced and full models.
  double scalar(const Vec& beta, Vec& gradient) {
    const int f = d.family;
    const bool zi = f == ZIP || f == ZINB;
    const double root_n = std::sqrt(double(d.n));
    const double extra = d.dim > d.p ? beta.back() / root_n : 0;
    const double pi = zi ? logistic(extra) : 0;
    const double sd = std::exp(extra);
    if (std::abs(extra) > 40) return bad;
    double loss = 0, nuisance = 0;
    for (int i = 0; i < d.n; ++i) {
      const double u = d.mean(eta[i]), a = y[i], w = d.w[i];
      if (!std::isfinite(u)) return bad;
      mu[i] = u;
      if (f == Student || f == Tobit) {
        const double inv = std::sqrt(w) / sd, z = (a - u) * inv;
        if (f == Student) {
          const double h = (d.df + 1) / (d.df + z * z);
          loss += extra + 0.5 * (d.df + 1) * std::log1p(z * z / d.df);
          grad[i] = -z * inv * h;
          nuisance += 1 - z * z * h;
        } else if (a <= d.lod) {
          const double t = (d.lod - u) * inv, pr = aglm::norm_cdf(t);
          if (!(pr > 0)) return bad;
          const double r = aglm::norm_pdf(t) / pr;
          loss -= std::log(pr);
          grad[i] = r * inv;
          nuisance += t * r;
        } else {
          loss += extra + 0.5 * z * z;
          grad[i] = -z * inv;
          nuisance += 1 - z * z;
        }
        continue;
      }
      if (f != 0 && !(u > 0)) return bad;
      const double h = aglm::dmu_deta(eta[i], u, f, d.link);
      if (zi || f == 1 || f == 5) {
        const bool nb = f == ZINB || f == 5;
        const double ll = a * std::log(u) -
          (nb ? (d.theta + a) * std::log1p(u / d.theta) : u);
        double structural = 0;
        if (zi && a == 0) {
          const double prob0 = pi + (1 - pi) * std::exp(ll);
          loss -= std::log(prob0);
          structural = pi / prob0;
        } else {
          loss -= ll + std::log1p(-pi);
        }
        nuisance += pi - structural;
        grad[i] = (1 - structural) * h * (1 - a / u) /
          (nb ? 1 + u / d.theta : 1);
      } else if (f == 2) {
        if (u >= 1) return bad;
        loss -= a * std::log(u) + (w - a) * std::log1p(-u);
        grad[i] = h * (w * u - a) / (u * (1 - u));
      } else {
        const double r = u - a;
        if (f == 0) loss += 0.5 * w * r * r;
        if (f == 3) loss += w * (a / u + std::log(u));
        if (f == 4) loss += 0.5 * w * r * r / (a * u * u);
        grad[i] = w * h * r / aglm::variance_fn(u, f, d.theta);
      }
    }
    if (d.dim > d.p) gradient.back() = nuisance / root_n;
    return loss;
  }

  double categories() {
    double loss = 0;
    for (int i = 0; i < d.n; ++i) {
      double total = 0, sum = 0, mx = eta[i];
      for (int j = 0; j < d.m; ++j) {
        const int ij = i + j * d.n;
        mx = std::max(mx, eta[ij]);
        total += y[ij];
      }
      if (d.family == DM) mx = 0;
      for (int j = 0; j < d.m; ++j) {
        const int ij = i + j * d.n;
        const double t = eta[ij] - mx;
        if (!std::isfinite(t) || (d.family == DM && std::abs(t) > 30)) return bad;
        mu[ij] = std::exp(t);
        sum += mu[ij];
      }
      if (d.family == Multinomial) {
        loss += total * std::log(sum);
        for (int j = 0; j < d.m; ++j) {
          const int ij = i + j * d.n;
          mu[ij] /= sum;
          loss -= y[ij] * (eta[ij] - mx);
          grad[ij] = total * mu[ij] - y[ij];
        }
      } else {
        const Rising all(sum, int(total));
        loss += all.logval;
        for (int j = 0; j < d.m; ++j) {
          const int ij = i + j * d.n;
          const Rising part(mu[ij], int(y[ij]));
          loss -= part.logval;
          grad[ij] = mu[ij] * (all.grad - part.grad);
        }
      }
    }
    return loss;
  }

  // Cox partial log likelihood with Breslow ties. Index rows from longest
  // follow-up to shortest, then accumulate the baseline hazard in reverse.
  double cox() {
    const int n = d.n;
    const double mx = *std::max_element(eta.begin(), eta.end());
    double risk = 0, loss = 0, events = 0;
    for (int k = 0; k < n; ) {
      const int start = k;
      double nevent = 0;
      do {
        const int i = order[k++];
        mu[i] = std::exp(eta[i] - mx);
        risk += mu[i];
        nevent += y[n + i];
        loss -= y[n + i] * (eta[i] - mx);
      } while (k < n && y[order[k]] == y[order[start]]);
      if (!(risk > 0)) return bad;
      events += nevent;
      loss += nevent * std::log(risk);
      for (int j = start; j < k; ++j) grad[order[j]] = 0;
      grad[order[k - 1]] = nevent / risk;
    }
    if (!events) return bad;
    double H = 0;
    for (int k = n - 1; k >= 0; --k) {
      const int i = order[k];
      H += grad[i];
      grad[i] = H * mu[i] - y[n + i];
    }
    return loss;
  }

  // A binomial log link can put the MLE exactly at p = 1. Identity and
  // power links can also hit the boundary. If the unconstrained search
  // fails there, project the gradient step onto the feasible half-spaces.
  // Dykstra's corrections are scalar because every constraint is a row.
  template <typename Objective>
  bool constrained(int rank, double& value, Objective eval) {
    const bool logbin = d.family == 2 && d.link == 1;
    const bool positive = (d.family >= 1 && d.family <= 5) ||
                          d.family == ZIP || d.family == ZINB;
    if (!logbin && !(positive && (d.link == 0 || d.link >= 5))) return false;
    const double lo = logbin ? -bad : 1e-10;
    const double hi = logbin ? -1e-10 : (d.family == 2 ? 1 - 1e-10 : bad);
    // Nearly parallel active rows (e.g. zero counts at small identity-link
    // means) can need many projection passes. Interior draws exit at once.
    Vec norm(d.n, 0), correction(d.n);
    for (int j = 0; j < rank; ++j)
      for (int i = 0; i < d.n; ++i) {
        const double a = d.x[j * d.n + i];
        norm[i] += a * a;
      }
    auto project = [&](Vec& v) {
      std::fill(correction.begin(), correction.end(), 0.0);
      for (int pass = 0; pass < 1024; ++pass) {
        double largest = 0;
        for (int i = 0; i < d.n; ++i) {
          double t = d.off[i] + correction[i] * norm[i];
          for (int j = 0; j < rank; ++j) t += d.x[j * d.n + i] * v[j];
          const double gap = t - std::clamp(t, lo, hi);
          if (!norm[i]) {
            if (gap != 0) return false;
            continue;
          }
          const double step = correction[i] - gap / norm[i];
          correction[i] = gap / norm[i];
          if (step == 0) continue;
          largest = std::max(largest, std::abs(step) * norm[i]);
          for (int j = 0; j < rank; ++j) v[j] += d.x[j * d.n + i] * step;
        }
        if (largest < 1e-13) return true;
      }
      return false;
    };
    Vec g(b.size()), next(b.size()), v(b.size());
    if (!project(b) || !std::isfinite(value = eval(b, g))) return false;
    double step = 1;
    for (int it = 0; it < 600; ++it) {
      double slope = 0, trial = bad;
      for (int a = 0; a < 45; ++a) {
        for (size_t j = 0; j < b.size(); ++j) v[j] = b[j] - step * g[j];
        if (project(v)) {
          slope = 0;
          for (size_t j = 0; j < b.size(); ++j) slope += g[j] * (v[j] - b[j]);
          trial = eval(v, next);
          if (std::isfinite(trial) && trial <= value + 1e-4 * slope + 1e-12) break;
        }
        trial = bad;
        step *= 0.5;
      }
      if (!std::isfinite(trial)) return false;
      double ss = 0, sy = 0;
      for (size_t j = 0; j < b.size(); ++j) {
        const double diff = v[j] - b[j];
        ss += diff * diff;
        sy += diff * (next[j] - g[j]);
      }
      b.swap(v);
      value = trial;
      if (ss <= 1e-12 * std::min(1.0, step * step)) return true;
      step = sy > 0 ? std::clamp(ss / sy, 1e-10, 1e6) : 1;
      g.swap(next);
    }
    return false;
  }

  bool fit(int rank, double& loss) {
    if (d.family == Cox) {
      std::iota(order.begin(), order.end(), 0);
      std::sort(order.begin(), order.end(), [&](int i, int j) {
        return y[i] > y[j] || (y[i] == y[j] && i < j);
      });
    }
    auto objective = [&](const Vec& beta, Vec& gradient) {
      eta = d.off;
      for (int k = 0; k < d.k; ++k)
        for (int j = 0; j < rank; ++j) {
          const double v = beta[k * d.p + j];
          const double *x = d.x.data() + j * d.n;
          double *e = eta.data() + k * d.n;
          for (int i = 0; i < d.n; ++i) e[i] += x[i] * v;
        }
      std::fill(gradient.begin(), gradient.end(), 0.0);
      const double value = d.family == Cox ? cox() :
        (d.family == DM || d.family == Multinomial ? categories() : scalar(beta, gradient));
      if (!std::isfinite(value)) return bad;
      for (int k = 0; k < d.k; ++k)
        for (int j = 0; j < rank; ++j)
          gradient[k * d.p + j] = inner(&d.x[j * d.n], &grad[k * d.n], d.n);
      for (double v : gradient) if (!std::isfinite(v)) return bad;
      return value;
    };
    if (!optimizer.minimize(b, loss, objective) && !constrained(rank, loss, objective))
      return false;
    // The final line search may have evaluated a rejected point.
    loss = objective(b, optimizer.g);
    return std::isfinite(loss);
  }
};

struct NullLaw {
  const Design& d;
  const Vec start, mu;
  const double scale;
  Vec totals, time, hazard, censor;

  NullLaw(const Refit& r, int p0) : d(r.d), start(r.b), mu(r.mu),
    scale(estimate_scale(d.family, d.law, p0, r.y, r.mu, d.w)) {
    if (d.family == DM || d.family == Multinomial) {
      totals.resize(d.n);
      for (int j = 0; j < d.m; ++j)
        for (int i = 0; i < d.n; ++i) totals[i] += r.y[i + j * d.n];
    } else if (d.family == Cox) {
      // Piecewise exponential event times from the null Breslow increments.
      // Reverse Kaplan-Meier censoring, truncated at the last follow-up.
      const int n = d.n;
      Vec risk(n);
      double at_risk = 0;
      for (int i = 0; i < n; ++i) risk[i] = (at_risk += mu[r.order[i]]);
      double H = 0, S = 1;
      for (int j = n - 1; j >= 0; ) {
        const int end = j;
        const double t = r.y[r.order[j]];
        double event = 0;
        do {
          event += r.y[n + r.order[j--]];
        } while (j >= 0 && r.y[r.order[j]] == t);
        H += event / risk[end];
        if (end + 1 > event)
          S *= 1 - (end - j - event) / (end + 1 - event);
        time.push_back(t);
        hazard.push_back(H);
        censor.push_back(1 - S);
      }
      censor.back() = 1;
    }
  }

  bool simulate(Refit& r, RNG& rng) const {
    Vec& y = r.y;
    const int f = d.family;
    const double extra = d.dim > d.p * d.k ? start.back() / std::sqrt(double(d.n)) : 0;
    std::normal_distribution<double> normal;
    std::uniform_real_distribution<double> uniform;
    for (int i = 0; i < d.n; ++i) {
      if (f == Cox) {
        const double h = std::exponential_distribution<double>(1)(rng) / mu[i];
        const size_t j = std::upper_bound(hazard.begin(), hazard.end(), h) - hazard.begin();
        double event = bad;
        if (j < hazard.size()) {
          const double t0 = j ? time[j-1] : 0, h0 = j ? hazard[j-1] : 0;
          event = t0 + (time[j] - t0) * (h - h0) / (hazard[j] - h0);
        }
        const size_t k = std::upper_bound(censor.begin(), censor.end(), uniform(rng)) - censor.begin();
        y[i] = std::min(time[k], event);
        y[d.n + i] = event <= time[k];
      } else if (f == DM || f == Multinomial) {
        double remaining = 0;
        for (int j = 0; j < d.m; ++j) {
          const double v = mu[i + j * d.n];
          r.row[j] = f == DM ? std::gamma_distribution<double>(v)(rng) : v;
          remaining += r.row[j];
        }
        if (!(remaining > 0)) return false;
        int left = int(totals[i]);
        for (int j = 0; j < d.m - 1; ++j) {
          const double prob = remaining > 0 ? std::clamp(r.row[j] / remaining, 0.0, 1.0) : 0;
          const int draw = left ? std::binomial_distribution<int>(left, prob)(rng) : 0;
          y[i + j * d.n] = draw;
          left -= draw;
          remaining -= r.row[j];
        }
        y[i + (d.m - 1) * d.n] = left;
      } else if (f == Student || f == Tobit) {
        const double z = f == Student ? std::student_t_distribution<double>(d.df)(rng) : normal(rng);
        y[i] = mu[i] + std::exp(extra) * z / std::sqrt(d.w[i]);
        if (f == Tobit) y[i] = std::max(d.lod, y[i]);
      } else if (f == 0) {
        y[i] = mu[i] + normal(rng) * std::sqrt(scale / d.w[i]);
      } else if (f == 3) {
        const double shape = d.w[i] / scale;
        y[i] = std::gamma_distribution<double>(shape, mu[i] / shape)(rng);
      } else if (f == 4) {
        // Michael, Schucany & Haas, using the stable smaller quadratic root.
        const double z = normal(rng), a = scale * mu[i] * z * z / (2 * d.w[i]);
        const double t = 1 + a + std::sqrt(a * (2 + a));
        y[i] = (uniform(rng) * (t + 1) <= t) ? mu[i] / t : mu[i] * t;
      } else if (f == 2) {
        y[i] = binomial_draw(rng, mu[i], int(d.w[i]), d.law, scale);
      } else if ((f == ZIP || f == ZINB) && uniform(rng) < logistic(extra)) {
        y[i] = 0;
      } else {
        const double a = d.law == ScaledPoisson ? scale : 1;
        if (!count_draw(rng, mu[i] / a, f == 5 || f == ZINB ? d.theta : 0, y[i])) return false;
        y[i] *= a;
      }
    }
    return true;
  }
};
