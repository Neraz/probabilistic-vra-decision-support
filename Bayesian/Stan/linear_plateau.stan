// ============================================================
// linear_plateau.stan
//
// BAYESIAN LINEAR-PLATEAU NITROGEN-RESPONSE MODEL
//
// Response:
//
//   Y(N) = intercept + slope * min(N, plateau_n)
//
// where:
//
//   slope >= 0
//
// and plateau_n is the nitrogen rate at which yield reaches
// the plateau.
//
// Economic optimum:
//
// For the linear increasing segment:
//
//   profit(N) = PY * [intercept + slope*N] - PN*N
//
// so the marginal profit below the plateau is:
//
//   PY*slope - PN
//
// Therefore:
//
//   - if PY*slope > PN, profit increases up to plateau_n;
//   - if PY*slope <= PN, the economic optimum is at the
//     lower bound of the optimization interval.
//
// The EONR is a derived quantity:
//
//   EONR = plateau_n,          if PY*slope > PN
//   EONR = optimization_lower, otherwise.
//
// When optimization_lower = 0, the second case gives EONR = 0.
//
// Residual model:
//
//   observed_yield ~ Normal(mu, sigma)
//
// Priors are supplied through the Bayesian configuration.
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

  // Plateau bounds
  real optimization_lower;
  real optimization_upper;

  // Prior for intercept
  real prior_intercept_mean;
  real<lower=0> prior_intercept_sd;

  // Half-normal prior scale for positive slope
  real<lower=0> prior_slope_scale;

  // Residual-SD prior scale
  real<lower=0> prior_sigma_scale;
}


parameters {

  // Yield intercept at N = 0
  real intercept;

  // Positive response slope
  real<lower=0> slope;

  // Nitrogen rate where yield reaches the plateau
  real<
    lower=optimization_lower,
    upper=optimization_upper
  > plateau_n;

  // Residual standard deviation
  real<lower=0> sigma;
}


transformed parameters {

  vector[N] mu;

  real plateau_yield;

  real economic_optimum;


  // ----------------------------------------------------------
  // Plateau yield
  // ----------------------------------------------------------

  plateau_yield =
    intercept +
    slope * plateau_n;


  // ----------------------------------------------------------
  // Economic optimum
  // ----------------------------------------------------------

  if (
    crop_price * slope >
    nitrogen_price
  ) {

    economic_optimum =
      plateau_n;

  } else {

    economic_optimum =
      optimization_lower;
  }


  // ----------------------------------------------------------
  // Expected yield
  // ----------------------------------------------------------

  for (i in 1:N) {

    mu[i] =
      intercept +
      slope *
      fmin(
        n_rate[i],
        plateau_n
      );
  }
}


model {

  // ----------------------------------------------------------
  // Priors
  // ----------------------------------------------------------

  intercept ~ normal(
    prior_intercept_mean,
    prior_intercept_sd
  );

  // Half-normal prior induced by slope >= 0
  slope ~ normal(
    0,
    prior_slope_scale
  );

  // Uniform prior on plateau_n is induced by its bounds.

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
