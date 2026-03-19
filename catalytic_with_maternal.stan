// =============================================================================
// Serocatalytic Model with Maternal Antibodies (Based on Dighe et al [2022])
//
// Parameters:
//   lambda (λ) : Force of Infection (FOI) — rate of seroconversion
//   omega  (ω) : Rate of waning maternal antibodies
//   m0         : Proportion born seropositive (fixed, passed as data)
// =============================================================================

data {
  int<lower=0> N;             // Total number of age-cohort-survey observations
  vector<lower=0>[N] age;     // Age of each observation (a = survey_year - birth_year)
  int<lower=0> positive[N];   // Count of seropositives
  int<lower=0> total[N];      // Sample size (n_tau(t))
  real<lower=0,upper=1> m0;   // Fixed proportion born with maternal antibodies
}

parameters {
  real<lower=0> lambda;  // Force of infection (FOI)
  real<lower=0> omega;   // Rate of waning of maternal antibodies
}

transformed parameters {
  vector<lower=0,upper=1>[N] prob_seropos;  // m(a) + p(a)

  for (i in 1:N) {
    real a = age[i];

    // Maternal antibody compartment
    real m_a = m0 * exp(-omega * a);

    // Seronegative compartment — handle near-identifiability when lambda ~ omega
    real n_a;
    if (fabs(lambda - omega) < 1e-8) {
      // L'Hopital limit as lambda -> omega: n(a) = [m0*omega*a + (1-m0)] * exp(-lambda*a)
      n_a = (m0 * omega * a + (1.0 - m0)) * exp(-lambda * a);
    } else {
      n_a = m0 * (omega / (lambda - omega)) * (exp(-omega * a) - exp(-lambda * a))
            + (1.0 - m0) * exp(-lambda * a);
    }

    // Clamp to [0,1] for numerical safety
    n_a = fmax(0.0, fmin(1.0, n_a));
    m_a = fmax(0.0, fmin(1.0, m_a));

    // Seropositive probability = m(a) + p(a) = 1 - n(a)
    prob_seropos[i] = fmax(0.0, fmin(1.0, 1.0 - n_a));
  }
}

model {
  // Priors
  // Weakened prior on lambda: exponential(0.2) has mean=5, SD=5 — diffuse on (0,∞).
  // Appropriate when ages 1-10 provide weak signal on FOI (near-plateau seroprevalence).
  // Tighten only if strong external evidence on FOI is available.
  lambda ~ exponential(0.2);  // Weakened: mean = 5/yr, SD = 5/yr
  omega  ~ exponential(1);    // Retained: well-identified by infant seroprevalence shape

  // Likelihood
  positive ~ binomial(total, prob_seropos);
}

generated quantities {
  // Posterior predictive checks and LOO-CV
  int<lower=0> pos_pred[N];
  vector[N] log_lik;

  for (i in 1:N) {
    pos_pred[i] = binomial_rng(total[i], prob_seropos[i]);
    log_lik[i]  = binomial_lpmf(positive[i] | total[i], prob_seropos[i]);
  }
}
