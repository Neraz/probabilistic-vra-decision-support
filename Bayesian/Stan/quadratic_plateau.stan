// ============================================================
// quadratic_plateau.stan
//
// BAYESIAN QUADRATIC-PLATEAU NITROGEN-RESPONSE MODEL
//
// Response:
//
//   for N < plateau_point:
//
//     Y(N) = Y0 + b*N + c*N^2
//
//   for N >= plateau_point:
//
//     Y(N) = plateau_yield
//
// where:
//
//   c < 0
//
// and the biological plateau point is:
//
//   plateau_point = -b / (2*c)
//
// Economic optimum:
//
//   EONR = (PN/PY - b) / (2*c)
//
// We parameterize the model directly in terms of EONR:
//
//   b = PN/PY - 2*c*EONR
//
// This guarantees that economic_optimum represents the EONR
// implied by the rising quadratic portion of the curve.
//
// With positive fertilizer prices and negative curvature,
// the biological plateau point lies above the parameterized
// EONR. The plateau point is not constrained to lie within
// the economic optimization interval.
//
// Residual model:
//
//   observed_yield ~ Normal(mu, sigma)
//
// Priors are supplied by the Bayesian configuration.
// ============================================================


data {

  // Number of observations
  int<lower=1> N;

  // Experimental nitrogen rates
  vector[N] n_rate;

  // Observed crop yield
  vector[N] observed_yield;

  // Economic parameters
  real<lower=0> crop_price;
  real<lower=0> nitrogen_price;

  // EONR bounds
  real optimization_lower;
  real optimization_upper;

  // Prior for yield at N = 0
  real prior_y0_mean;
  real<lower=0> prior_y0_sd;

  // Prior bounds for negative curvature
  real prior_curvature_lower;
  real prior_curvature_upper;

  // Prior scale for residual SD
  real<lower=0> prior_sigma_scale;
}

transformed data {
  if (crop_price <= 0)
    reject("Crop price must be positive.");

  if (nitrogen_price <= 0)
    reject("Nitrogen price must be positive.");

  if (optimization_lower >= optimization_upper)
    reject("Optimization bounds are invalid.");

  if (prior_curvature_lower >= prior_curvature_upper)
    reject("Curvature bounds are invalid.");

  if (prior_curvature_upper >= 0)
    reject("Quadratic-plateau curvature must be negative.");
}

parameters {

  // Yield at zero nitrogen
  real<lower=0> y0;

  // Economic optimum / EONR
  real<
    lower=optimization_lower,
    upper=optimization_upper
  > economic_optimum;

  // Negative curvature
  real<
    lower=prior_curvature_lower,
    upper=prior_curvature_upper
  > curvature;

  // Residual standard deviation
  real<lower=0> sigma;
}


transformed parameters {

  real linear_coefficient;

  real plateau_point;

  real plateau_yield;

  vector[N] mu;


  // ----------------------------------------------------------
  // Linear coefficient implied by EONR
  // ----------------------------------------------------------

  linear_coefficient =
    nitrogen_price / crop_price
    - 2 * curvature * economic_optimum;


  // ----------------------------------------------------------
  // Biological plateau point
  //
  // dY/dN = b + 2*c*N = 0
  //
  // therefore:
  //
  // plateau_point = -b / (2*c)
  // ----------------------------------------------------------

  plateau_point =
    -linear_coefficient /
    (2 * curvature);


  // ----------------------------------------------------------
  // Yield at plateau
  // ----------------------------------------------------------

  plateau_yield =
    y0
    + linear_coefficient * plateau_point
    + curvature * square(plateau_point);


  // ----------------------------------------------------------
  // Expected yield
  // ----------------------------------------------------------

  for (i in 1:N) {

    if (n_rate[i] < plateau_point) {

      mu[i] =
        y0
        + linear_coefficient * n_rate[i]
        + curvature * square(n_rate[i]);

    } else {

      mu[i] =
        plateau_yield;
    }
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

  // Uniform prior for economic_optimum is induced by
  // its bounded parameter declaration.

  // Uniform prior for curvature is induced by
  // its bounded parameter declaration.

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
