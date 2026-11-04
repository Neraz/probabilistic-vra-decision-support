// ============================================================
// quadratic.stan
//
// BAYESIAN QUADRATIC NITROGEN-RESPONSE MODEL
//
// Response:
//   Y(N) = Y0 + b*N + c*N^2
//
// where:
//
//   b = nitrogen_price / crop_price
//       - 2*c*economic_optimum
//
// Therefore economic_optimum is directly parameterized as
// the EONR implied by the response curve at the configured
// crop and nitrogen prices.
//
// Residual model:
//   observed_yield ~ Normal(mu, sigma)
//
// Priors are supplied through the Bayesian configuration and
// passed to Stan as data.
// ============================================================


data {

  // Number of observations
  int<lower=1> N;

  // Experimental nitrogen rate
  vector[N] n_rate;

  // Observed crop yield
  vector[N] observed_yield;

  // Economic parameters
  real<lower=0> crop_price;
  real<lower=0> nitrogen_price;

  // EONR prior bounds
  real optimization_lower;
  real optimization_upper;

  // Prior for baseline yield
  real prior_y0_mean;
  real<lower=0> prior_y0_sd;

  // Curvature prior bounds
  real prior_curvature_lower;
  real prior_curvature_upper;

  // Residual-SD prior scale
  real<lower=0> prior_sigma_scale;
}


parameters {

  // Yield at N = 0
  real<lower=0> y0;

  // Economic optimum / EONR
  real<
    lower=optimization_lower,
    upper=optimization_upper
  > economic_optimum;

  // Negative quadratic curvature
  real<
    lower=prior_curvature_lower,
    upper=prior_curvature_upper
  > curvature;

  // Residual standard deviation
  real<lower=0> sigma;
}


transformed parameters {

  real linear_coefficient;

  vector[N] mu;

  // Derive the linear coefficient so that the parameterized
  // economic optimum satisfies the first-order profit
  // condition:
  //
  //   beta1 + 2*beta2*EONR = PN / PY

  linear_coefficient =
    nitrogen_price / crop_price
    - 2 * curvature * economic_optimum;


  for (i in 1:N) {

    mu[i] =
      y0
      + linear_coefficient * n_rate[i]
      + curvature * square(n_rate[i]);
  }
}


model {

  // ----------------------------------------------------------
  // Priors
  // ----------------------------------------------------------

  y0 ~ normal(
    prior_y0_mean,
    prior_y0_sd
  );

  // Uniform prior on economic optimum is induced by its
  // bounded declaration.

  // Uniform prior on curvature is induced by its
  // bounded declaration.

  sigma ~ normal(
    0,
    prior_sigma_scale
  );


  // ----------------------------------------------------------
  // Likelihood
  // ----------------------------------------------------------

  observed_yield ~ normal(
    mu,
    sigma
  );
}


generated quantities {

  vector[N] log_lik;

  vector[N] y_rep;


  for (i in 1:N) {

    log_lik[i] =
      normal_lpdf(
        observed_yield[i]
        | mu[i],
          sigma
      );

    y_rep[i] =
      normal_rng(
        mu[i],
        sigma
      );
  }
}
