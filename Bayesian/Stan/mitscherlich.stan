// ============================================================
// mitscherlich.stan
// BAYESIAN MITSCHERLICH NITROGEN-RESPONSE MODEL
//
// Y(N) = asymptote - amplitude * exp(-rate_constant * N)
// EONR is the profit-maximizing N rate on the configured interval.
// ============================================================

data {
  int<lower=1> N;
  vector[N] n_rate;
  vector[N] observed_yield;

  // Positive prices are required for the log-ratio optimum.
  real<lower=0> crop_price;
  real<lower=0> nitrogen_price;

  real optimization_lower;
  real optimization_upper;

  real prior_asymptote_mean;
  real<lower=0> prior_asymptote_sd;
  real<lower=0> prior_amplitude_scale;
  real prior_log_rate_mean;
  real<lower=0> prior_log_rate_sd;
  real<lower=0> prior_sigma_scale;
}

parameters {
  real<lower=0> asymptote;
  real<lower=0> amplitude;
  real log_rate_constant;
  real<lower=0> sigma;
}

transformed parameters {
  real<lower=0> rate_constant;
  real yield_at_zero;
  real marginal_yield_at_zero;
  real marginal_profit_at_zero;
  real unconstrained_economic_optimum;
  real economic_optimum;
  vector[N] mu;

  rate_constant = exp(log_rate_constant);
  yield_at_zero = asymptote - amplitude;
  marginal_yield_at_zero = amplitude * rate_constant;
  marginal_profit_at_zero = crop_price * marginal_yield_at_zero - nitrogen_price;

  // A finite lower-bound convention is retained for cases where
  // the optimum is at or below zero. The reported 'unconstrained'
  // value is therefore a boundary convention in this branch.
  if (marginal_profit_at_zero <= 0) {
    unconstrained_economic_optimum = optimization_lower;
    economic_optimum = optimization_lower;
  } else {
    // log(a*b*c/d) = log(a) + log(b) + log(c) - log(d)
    // avoids forming a potentially extreme intermediate product.
    unconstrained_economic_optimum =
      (log(crop_price) + log(amplitude) +
       log_rate_constant - log(nitrogen_price)) /
      rate_constant;

    economic_optimum = fmin(
      optimization_upper,
      fmax(optimization_lower, unconstrained_economic_optimum)
    );
  }

  for (i in 1:N) {
    mu[i] = asymptote - amplitude * exp(-rate_constant * n_rate[i]);
  }
}

model {
  asymptote ~ normal(prior_asymptote_mean, prior_asymptote_sd);
  amplitude ~ normal(0, prior_amplitude_scale);
  log_rate_constant ~ normal(prior_log_rate_mean, prior_log_rate_sd);
  sigma ~ normal(0, prior_sigma_scale);

  observed_yield ~ normal(mu, sigma);
}

generated quantities {
  vector[N] log_lik;
  vector[N] y_rep;

  for (i in 1:N) {
    log_lik[i] = normal_lpdf(observed_yield[i] | mu[i], sigma);
    y_rep[i] = normal_rng(mu[i], sigma);
  }
}
