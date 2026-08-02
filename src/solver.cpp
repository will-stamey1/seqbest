#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <limits>
#include <algorithm>

using namespace Rcpp;

namespace {

inline double safe_log_pnorm(double x) {
  double cdf = R::pnorm(x, 0.0, 1.0, 1, 0);
  return std::log(std::max(cdf, 1e-300));
}

inline double safe_log_dnorm(double x) {
  double pdf = R::dnorm(x, 0.0, 1.0, 0);
  return std::log(std::max(pdf, 1e-300));
}

inline double population_variance(const NumericVector& values) {
  if (values.size() < 2) {
    return 1.0;
  }

  double mean = Rcpp::mean(values);
  double ss = 0.0;
  for (int i = 0; i < values.size(); ++i) {
    double delta = values[i] - mean;
    ss += delta * delta;
  }

  return ss / values.size();
}

inline double beta_integrand(double t, double h1, double h2,
                             double d1, double d2, int K,
                             double psi1, double psi2) {
  if (h1 <= 0.0 || h2 <= 0.0 || d1 <= 0.0 || d2 <= 0.0) {
    return 0.0;
  }

  double mu1 = -h1 * d1 * (psi2 - psi1) / psi2;
  double mu2 = 2.0 * h1 * d1 * (1.0 / d2 - 1.0);
  double sd2 = h1 * d1 / (h2 * d2);

  if (!std::isfinite(sd2) || sd2 <= 0.0) {
    return 0.0;
  }

  double log_val = (K - 1) * safe_log_pnorm((t - mu1) / 1.0) +
    safe_log_pnorm((t - mu2) / sd2) +
    safe_log_dnorm(t);

  return std::exp(log_val);
}

inline double alpha_integrand(double t, double h1, double h2,
                              double d1, double d2, int K) {
  if (h1 <= 0.0 || h2 <= 0.0 || d1 <= 0.0 || d2 <= 0.0) {
    return 0.0;
  }

  double mu3 = 2.0 * h1 * d1 / d2;
  double sd2 = h1 * d1 / (h2 * d2);

  if (!std::isfinite(sd2) || sd2 <= 0.0) {
    return 0.0;
  }

  double log_val = (K - 1) * safe_log_pnorm(t) +
    safe_log_pnorm((t - mu3) / sd2) +
    safe_log_dnorm(t);

  return std::exp(log_val);
}

inline double integrate_to_infinity(
  const std::function<double(double)>& integrand,
  double lower,
  int n_steps = 4000
) {
  // Transform [lower, inf) to [0, 1): t = lower + u / (1 - u)
  const double eps = 1e-8;
  const double upper_u = 1.0 - eps;
  const double h = upper_u / n_steps;

  double total = 0.0;
  for (int i = 0; i < n_steps; ++i) {
    double u0 = i * h;
    double u1 = (i + 1) * h;

    double t0 = lower + u0 / (1.0 - u0);
    double t1 = lower + u1 / (1.0 - u1);

    double jac0 = 1.0 / ((1.0 - u0) * (1.0 - u0));
    double jac1 = 1.0 / ((1.0 - u1) * (1.0 - u1));

    double f0 = integrand(t0) * jac0;
    double f1 = integrand(t1) * jac1;

    total += 0.5 * (f0 + f1) * h;
  }

  return total;
}

inline double objective(double h1, double h2, double d1, double d2,
                        const std::vector<double>& samp_vars,
                        const std::vector<double>& samp_ps) {
  double sum_vars = 0.0;
  double weighted_mean = 0.0;
  for (size_t i = 0; i < samp_vars.size(); ++i) {
    sum_vars += samp_vars[i];
    weighted_mean += samp_vars[i] * samp_ps[i];
  }

  return (h1 * h1 * d1 * d1 * sum_vars) +
    (h2 * h2 * d2 * d2 * weighted_mean);
}

} // namespace

// [[Rcpp::export]]
List cpp_hs_stats(List first_samps, int K) {
  NumericVector samp_vars(K);
  NumericVector samp_ps(K, 1.0 / K);

  if (first_samps.size() == 0) {
    for (int i = 0; i < K; ++i) {
      samp_vars[i] = 1.0;
    }
  } else {
    int m = std::min<int>(first_samps.size(), K);
    for (int i = 0; i < m; ++i) {
      NumericVector values = as<NumericVector>(first_samps[i]);
      samp_vars[i] = population_variance(values);
    }

    for (int i = m; i < K; ++i) {
      samp_vars[i] = 1.0;
    }
  }

  return List::create(
    _["samp_vars"] = samp_vars,
    _["samp_ps"] = samp_ps
  );
}

// [[Rcpp::export]]
List cpp_hs_eval(NumericVector hd,
                 NumericVector samp_vars,
                 NumericVector samp_ps,
                 double psi1,
                 double psi2,
                 int K,
                 double alpha,
                 double beta) {
  if (hd.size() != 4) {
    stop("hd must contain exactly 4 parameters: h1, h2, d1, d2");
  }

  double h1 = hd[0];
  double h2 = hd[1];
  double d1 = hd[2];
  double d2 = hd[3];

  std::vector<double> vars(samp_vars.begin(), samp_vars.end());
  std::vector<double> ps(samp_ps.begin(), samp_ps.end());

  double loss = objective(h1, h2, d1, d2, vars, ps);

  double beta_int = integrate_to_infinity(
    [&](double t) {
      return beta_integrand(t, h1, h2, d1, d2, K, psi1, psi2);
    },
    h1 * (1.0 - d1)
  );

  double alpha_int = integrate_to_infinity(
    [&](double t) {
      return alpha_integrand(t, h1, h2, d1, d2, K);
    },
    h1
  );

  double beta_eq = beta_int - (1.0 - beta);
  double alpha_eq = K * alpha_int - alpha;
  double alphaback = K * alpha_int;
  double betaback = 1.0 - beta_int;

  return List::create(
    _["loss"] = loss,
    _["beta_eq"] = beta_eq,
    _["alpha_eq"] = alpha_eq,
    _["alphaback"] = alphaback,
    _["betaback"] = betaback
  );
}
