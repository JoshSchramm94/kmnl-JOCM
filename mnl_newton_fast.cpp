#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>

// [[Rcpp::plugins(cpp11)]]

static inline double safe_logprob(double p, double eps) {
  return std::log(p > eps ? p : eps);
}

// Cholesky solve for symmetric PD A (k x k): A x = b
// A is row-major, copied into L during factorization.
// Returns false if decomposition fails.
static bool chol_solve(const std::vector<double>& A, const std::vector<double>& b,
                       std::vector<double>& x, int k) {
  std::vector<double> L(k * k, 0.0);

  for (int i = 0; i < k; ++i) {
    for (int j = 0; j <= i; ++j) {
      double sum = A[i * k + j];
      for (int t = 0; t < j; ++t) sum -= L[i * k + t] * L[j * k + t];

      if (i == j) {
        if (sum <= 0.0 || !std::isfinite(sum)) return false;
        L[i * k + j] = std::sqrt(sum);
      } else {
        L[i * k + j] = sum / L[j * k + j];
      }
    }
  }

  // forward solve: L z = b
  std::vector<double> z(k, 0.0);
  for (int i = 0; i < k; ++i) {
    double sum = b[i];
    for (int j = 0; j < i; ++j) sum -= L[i * k + j] * z[j];
    z[i] = sum / L[i * k + i];
  }

  // backward solve: L^T x = z
  x.assign(k, 0.0);
  for (int i = k - 1; i >= 0; --i) {
    double sum = z[i];
    for (int j = i + 1; j < k; ++j) sum -= L[j * k + i] * x[j];
    x[i] = sum / L[i * k + i];
  }

  return true;
}

// quadratic prior contribution (no constants):
// lp = -0.5 * sum((beta-mean)^2 / var)
static inline double prior_ll(const std::vector<double>& beta,
                              const std::vector<double>& mean,
                              const std::vector<double>& var) {
  const int k = (int)beta.size();
  double lp = 0.0;
  for (int t = 0; t < k; ++t) {
    const double d = beta[t] - mean[t];
    lp += -0.5 * (d * d) / var[t];
  }
  return lp;
}

// LL-only for line search (includes prior if use_prior)
static double eval_ll_only(const double* Xp, int nobs,
                           const int* yp, int nalt, int k,
                           const std::vector<double>& beta,
                           double eps,
                           bool use_prior,
                           const std::vector<double>& prior_mean,
                           const std::vector<double>& prior_var,
                           std::vector<double>& u,
                           std::vector<double>& p) {
  double ll = 0.0;

  for (int i = 0; i < nobs; ++i) {
    double umax = -1e300;

    for (int j = 0; j < nalt; ++j) {
      const int base = j * k;
      double uj = 0.0;
      for (int t = 0; t < k; ++t) {
        uj += Xp[i + nobs * (base + t)] * beta[t];
      }
      u[j] = uj;
      if (uj > umax) umax = uj;
    }

    double denom = 0.0;
    for (int j = 0; j < nalt; ++j) {
      double e = std::exp(u[j] - umax);
      p[j] = e;
      denom += e;
    }
    for (int j = 0; j < nalt; ++j) p[j] /= denom;

    const int yi = yp[i] - 1;
    ll += safe_logprob(p[yi], eps);
  }

  if (use_prior) ll += prior_ll(beta, prior_mean, prior_var);
  return ll;
}

// Full evaluation: penalized ll, grad, info (Fisher info = -Hess of ll data part)
// Adds prior: grad += -(beta-mean)/var ; info += diag(1/var)
static void eval_full(const double* Xp, int nobs,
                      const int* yp, int nalt, int k,
                      const std::vector<double>& beta, double eps,
                      bool use_prior,
                      const std::vector<double>& prior_mean,
                      const std::vector<double>& prior_var,
                      double& ll,
                      std::vector<double>& grad,
                      std::vector<double>& info,
                      std::vector<double>& u,
                      std::vector<double>& p,
                      std::vector<double>& mu,
                      std::vector<double>& xj) {
  ll = 0.0;
  std::fill(grad.begin(), grad.end(), 0.0);
  std::fill(info.begin(), info.end(), 0.0);

  for (int i = 0; i < nobs; ++i) {
    double umax = -1e300;

    // utilities
    for (int j = 0; j < nalt; ++j) {
      const int base = j * k;
      double uj = 0.0;
      for (int t = 0; t < k; ++t) {
        uj += Xp[i + nobs * (base + t)] * beta[t];
      }
      u[j] = uj;
      if (uj > umax) umax = uj;
    }

    // softmax
    double denom = 0.0;
    for (int j = 0; j < nalt; ++j) {
      double e = std::exp(u[j] - umax);
      p[j] = e;
      denom += e;
    }
    for (int j = 0; j < nalt; ++j) p[j] /= denom;

    const int yi = yp[i] - 1;
    ll += safe_logprob(p[yi], eps);

    // mu = sum_j p_j x_j
    std::fill(mu.begin(), mu.end(), 0.0);
    for (int j = 0; j < nalt; ++j) {
      const double pj = p[j];
      const int base = j * k;
      for (int t = 0; t < k; ++t) {
        mu[t] += pj * Xp[i + nobs * (base + t)];
      }
    }

    // grad += x_y - mu
    const int ybase = yi * k;
    for (int t = 0; t < k; ++t) {
      grad[t] += Xp[i + nobs * (ybase + t)] - mu[t];
    }

    // info += sum_j p_j x_j x_j' - mu mu'
    for (int j = 0; j < nalt; ++j) {
      const double pj = p[j];
      const int base = j * k;
      for (int t = 0; t < k; ++t) xj[t] = Xp[i + nobs * (base + t)];

      for (int a = 0; a < k; ++a) {
        const double xa = xj[a];
        double* row = &info[a * k];
        for (int b = 0; b <= a; ++b) {
          row[b] += pj * xa * xj[b];
        }
      }
    }
    for (int a = 0; a < k; ++a) {
      const double ma = mu[a];
      double* row = &info[a * k];
      for (int b = 0; b <= a; ++b) {
        row[b] -= ma * mu[b];
      }
    }
  }

  // symmetrize info
  for (int a = 0; a < k; ++a) {
    for (int b = 0; b < a; ++b) {
      info[b * k + a] = info[a * k + b];
    }
  }

  // add prior contributions
  if (use_prior) {
    ll += prior_ll(beta, prior_mean, prior_var);

    for (int t = 0; t < k; ++t) {
      grad[t] += -(beta[t] - prior_mean[t]) / prior_var[t];
      info[t * k + t] += 1.0 / prior_var[t];  // add precision to negative Hessian
    }
  }
}

// [[Rcpp::export]]
Rcpp::List mnl_newton_fast(const Rcpp::NumericMatrix& X,
                           const Rcpp::IntegerVector& y,
                           const int nalt,
                           const Rcpp::NumericVector& start,
                           const double tol = 1e-6,
                           const int maxit = 50,
                           const double eps = 1e-16,
                           const int max_halving = 3,
                           const bool use_prior = false,
                           Rcpp::Nullable<Rcpp::NumericVector> prior_mean_in = R_NilValue,
                           Rcpp::Nullable<Rcpp::NumericVector> prior_var_in  = R_NilValue) {

  const int nobs = X.nrow();
  const int ncol = X.ncol();

  if (nalt < 2) Rcpp::stop("nalt must be >= 2.");
  if (y.size() != nobs) Rcpp::stop("length(y) must equal nrow(X).");
  if (ncol % nalt != 0) Rcpp::stop("ncol(X) must be divisible by nalt.");

  const int k = ncol / nalt;
  if (start.size() != k) Rcpp::stop("start length must equal k (= ncol(X)/nalt).");

  const double* Xp = REAL(X);
  const int* yp = INTEGER(y);

  for (int i = 0; i < nobs; ++i) {
    if (yp[i] < 1 || yp[i] > nalt) Rcpp::stop("y must be in {1,...,nalt}.");
  }

  // prior vectors (only constructed if use_prior)
  std::vector<double> prior_mean(k, 0.0);
  std::vector<double> prior_var(k, 10.0);

  if (use_prior) {
    if (prior_mean_in.isNotNull()) {
      //Rcpp::NumericVector pm(prior_mean_in);
      Rcpp::NumericVector pm = Rcpp::wrap(prior_mean);
      if (pm.size() != k) Rcpp::stop("prior_mean length must equal k.");
      for (int t = 0; t < k; ++t) prior_mean[t] = pm[t];
    }
    if (prior_var_in.isNotNull()) {
      //Rcpp::NumericVector pv(prior_var_in);
      Rcpp::NumericVector pv = Rcpp::wrap(prior_var_in);
      if (pv.size() != k) Rcpp::stop("prior_var length must equal k.");
      for (int t = 0; t < k; ++t) {
        if (!(pv[t] > 0.0) || !std::isfinite(pv[t])) Rcpp::stop("prior_var must be positive and finite.");
        prior_var[t] = pv[t];
      }
    }
  }

  // beta
  std::vector<double> beta(k);
  for (int t = 0; t < k; ++t) beta[t] = start[t];

  // reusable buffers
  std::vector<double> u(nalt, 0.0), p(nalt, 0.0);
  std::vector<double> mu(k, 0.0), xj(k, 0.0);
  std::vector<double> grad(k, 0.0), info(k * k, 0.0);
  std::vector<double> step(k, 0.0), beta_try(k, 0.0);

  double ll = 0.0;
  eval_full(Xp, nobs, yp, nalt, k, beta, eps,
            use_prior, prior_mean, prior_var,
            ll, grad, info, u, p, mu, xj);

  for (int it = 1; it <= maxit; ++it) {
    // Solve info * step = grad
    std::vector<double> A = info;
    bool ok = chol_solve(A, grad, step, k);

    if (!ok) {
      double jitter = 1e-10;
      for (int tries = 0; tries < 8 && !ok; ++tries) {
        A = info;
        for (int d = 0; d < k; ++d) A[d * k + d] += jitter;
        ok = chol_solve(A, grad, step, k);
        jitter *= 10.0;
      }
      if (!ok) break;
    }

    // step norm
    double sn2 = 0.0;
    for (int t = 0; t < k; ++t) sn2 += step[t] * step[t];
    const double sn = std::sqrt(sn2);
    if (sn <= tol) break;

    // cheap line search (penalized objective)
    double a = 1.0;
    bool improved = false;
    double ll0 = ll;

    for (int h = 0; h <= max_halving; ++h) {
      for (int t = 0; t < k; ++t) beta_try[t] = beta[t] + a * step[t];

      double ll_try = eval_ll_only(Xp, nobs, yp, nalt, k, beta_try, eps,
                                   use_prior, prior_mean, prior_var, u, p);

      if (std::isfinite(ll_try) && ll_try >= ll0 - 1e-12) {
        beta.swap(beta_try);
        ll = ll_try;
        improved = true;
        break;
      }
      a *= 0.5;
    }
    if (!improved) break;

    // update grad/info at accepted beta
    eval_full(Xp, nobs, yp, nalt, k, beta, eps,
              use_prior, prior_mean, prior_var,
              ll, grad, info, u, p, mu, xj);
  }

  Rcpp::NumericVector coef(k);
  for (int t = 0; t < k; ++t) coef[t] = beta[t];

  return Rcpp::List::create(
    Rcpp::Named("coef") = coef,
    Rcpp::Named("logLik") = ll
  );
}
