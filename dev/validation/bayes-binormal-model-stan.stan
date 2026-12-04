// The binormal model with unequal variances as an independent MCMC reference (dev/interface.md, "Assumption checks",
// "Independent MCMC, small cases"). Tie-free data: the latent values form an ordered vector in the observed order of
// the marker; controls N(-mu / 2, 1), cases N(mu / 2, sigma^2); vartheta = sigma^2 / (1 + sigma^2) ~ Beta(1, 1),
// delta = mu / kappa with kappa = sqrt((1 + sigma^2) / 2), delta ~ Cauchy(0, r). Integrating the latent values over
// the ordered region gives the rank likelihood, so the marginal posterior of (delta, vartheta) is the module's.
data {
  int<lower=2> N;
  array[N] int<lower=0, upper=1> isCase;  // labels in increasing order of the marker
  real<lower=0> r;
}
parameters {
  real delta;
  real<lower=0, upper=1> vartheta;
  ordered[N] z;
}
transformed parameters {
  real sigma = sqrt(vartheta / (1 - vartheta));
  real mu = delta * sqrt((1 + square(sigma)) / 2);
}
model {
  delta ~ cauchy(0, r);
  vartheta ~ beta(1, 1);
  for (i in 1:N) {
    if (isCase[i] == 1)
      z[i] ~ normal(mu / 2, sigma);
    else
      z[i] ~ normal(-mu / 2, 1);
  }
}
generated quantities {
  real b = 1 / sigma;
}
