# =============================================================================
# Serocatalytic Model with Maternal Antibodies (Based on Dighe et al [2022])
# Stan model code is read from an external .stan file.
#
# Model compartments:
#   m(a) = proportion with maternal antibodies at age a
#   n(a) = proportion seronegative at age a
#   p(a) = proportion seropositive (via infection) at age a
#
# Parameters:
#   lambda (λ) : Force of Infection (FOI) — rate of seroconversion
#   omega  (ω) : Rate of waning maternal antibodies
#   m0         : Proportion born seropositive (maternal antibodies), fixed
# =============================================================================

library(rstan)
library(dplyr)
library(ggplot2)

rstan_options(auto_write = TRUE)
options(mc.cores = parallel::detectCores())


# =============================================================================
# fit_serocatalytic()
#
# Reads Stan model code from a .stan file, compiles, and samples.
#
# Arguments:
#   data         : data.frame with columns:
#                    - birth_year  : birth cohort year (τ)
#                    - survey_year : year of serosurvey (t), t >= τ
#                    - positive    : count of seropositives z_τ(t)
#                    - total       : sample size n_τ(t)
#   stan_file    : path to the .stan model file
#   m0           : proportion born seropositive (maternal antibodies). Default 0.9.
#   chains       : number of MCMC chains. Default 4.
#   iter         : total iterations per chain. Default 2000.
#   warmup       : warmup (burn-in) iterations. Default 1000.
#   thin         : thinning interval. Default 1.
#   seed         : random seed for reproducibility. Default 42.
#   ...          : additional arguments passed to rstan::sampling()
#
# Returns a list with:
#   $fit         : stanfit object
#   $summary     : posterior summary for lambda and omega
#   $data_stan   : the Stan data list used
#   $data        : input data with computed age column
#   $stan_file   : path to the Stan file that was used
# =============================================================================
fit_serocatalytic <- function(
    data,
    stan_file    = "serocatalytic_model.stan",
    m0           = 0.9,
    chains       = 4,
    iter         = 2000,
    warmup       = 1000,
    thin         = 1,
    seed         = 42,
    ...
) {

  # --- Validate Stan file -----------------------------------------------------
  if (!file.exists(stan_file)) {
    stop(
      "Stan file not found: '", stan_file, "'\n",
      "  Set stan_file= to the correct path, e.g.:\n",
      "  fit_serocatalytic(data, stan_file = 'path/to/serocatalytic_model.stan')"
    )
  }

  # --- Validate data ----------------------------------------------------------
  required_cols <- c("age", "positive", "total")
  missing_cols  <- setdiff(required_cols, names(data))
  if (length(missing_cols) > 0) {
    stop("data is missing required columns: ", paste(missing_cols, collapse = ", "))
  }
  if (any(data$positive > data$total)) {
    stop("positive counts cannot exceed total sample size.")
  }
  if (!is.numeric(m0) || m0 < 0 || m0 > 1) {
    stop("m0 must be a numeric value in [0, 1].")
  }

  # --- Prepare Stan data list -------------------------------------------------
  stan_data <- list(
    N        = nrow(data),
    age      = data$age,
    positive = as.integer(data$positive),
    total    = as.integer(data$total),
    m0       = m0
  )

  # --- Compile and sample -----------------------------------------------------
  message("Compiling Stan model from: ", stan_file)
  stan_model_obj <- stan_model(file = stan_file, verbose = FALSE)

  message("Sampling from posterior...")
  fit <- sampling(
    object = stan_model_obj,
    data   = stan_data,
    chains = chains,
    iter   = iter,
    warmup = warmup,
    thin   = thin,
    seed   = seed,
    ...
  )

  # --- Summarise results ------------------------------------------------------
  param_summary <- summary(
    fit,
    pars  = c("lambda", "omega"),
    probs = c(0.025, 0.25, 0.5, 0.75, 0.975)
  )$summary

  message("\n=== Posterior Summary ===")
  print(round(param_summary, 4))

  # --- Return -----------------------------------------------------------------
  return(list(
    fit       = fit,
    summary   = param_summary,
    data_stan = stan_data,
    data      = data,
    stan_file = stan_file
  ))
}


# =============================================================================
# predict_seroprevalence()
#
# Compute the analytical seroprevalence curve m(a) + p(a) = 1 - n(a)
# for a grid of ages, using posterior median (or supplied) parameter values.
#
# Arguments:
#   fit_result  : output list from fit_serocatalytic()
#   ages        : numeric vector of ages. Default: seq(0, 30, by = 0.1).
#   lambda      : optional override (uses posterior median if NULL)
#   omega       : optional override (uses posterior median if NULL)
#   m0          : optional override (uses value from fit_result if NULL)
#
# Returns:
#   data.frame with columns: age, m_a, n_a, p_a, seropos
# =============================================================================
predict_seroprevalence <- function(
    fit_result,
    ages   = seq(0, 30, by = 0.1),
    lambda = NULL,
    omega  = NULL,
    m0     = NULL
) {
  if (is.null(lambda)) lambda <- fit_result$summary["lambda", "50%"]
  if (is.null(omega))  omega  <- fit_result$summary["omega",  "50%"]
  if (is.null(m0))     m0     <- fit_result$data_stan$m0

  result <- lapply(ages, function(a) {
    m_a <- m0 * exp(-omega * a)

    if (abs(lambda - omega) < 1e-8) {
      n_a <- (m0 * omega * a + (1 - m0)) * exp(-lambda * a)
    } else {
      n_a <- m0 * (omega / (lambda - omega)) *
               (exp(-omega * a) - exp(-lambda * a)) +
             (1 - m0) * exp(-lambda * a)
    }

    n_a     <- pmax(0, pmin(1, n_a))
    m_a     <- pmax(0, pmin(1, m_a))
    p_a     <- pmax(0, 1 - m_a - n_a)
    seropos <- m_a + p_a

    data.frame(age = a, m_a = m_a, n_a = n_a, p_a = p_a, seropos = seropos)
  })

  do.call(rbind, result)
}


# =============================================================================
# plot_seroprevalence()
#
# Plot the fitted seroprevalence curve with posterior uncertainty ribbons
# and observed data points.
#
# Arguments:
#   fit_result  : output list from fit_serocatalytic()
#   age_grid    : age grid for the ribbon. Default: seq(0, max(data$age), by = 0.25).
#   n_draws     : number of posterior draws to use for ribbons. Default: 500.
#
# Returns:
#   a ggplot object
# =============================================================================
plot_seroprevalence <- function(
    fit_result,
    age_grid = NULL,
    n_draws  = 500
) {
  m0    <- fit_result$data_stan$m0
  obs   <- fit_result$data %>% mutate(obs_prev = positive / total)

  # Default: span from 0 to the maximum observed age in the data
  if (is.null(age_grid)) age_grid <- seq(0, max(obs$age), by = 0.25)

  draws <- as.data.frame(fit_result$fit, pars = c("lambda", "omega"))
  idx   <- sample(nrow(draws), min(n_draws, nrow(draws)))

  # Evaluate the seroprevalence curve for each posterior draw
  prev_mat <- sapply(idx, function(i) {
    lam <- draws$lambda[i]
    ome <- draws$omega[i]
    sapply(age_grid, function(a) {
      if (abs(lam - ome) < 1e-8) {
        n_a <- (m0 * ome * a + (1 - m0)) * exp(-lam * a)
      } else {
        n_a <- m0 * (ome / (lam - ome)) *
                 (exp(-ome * a) - exp(-lam * a)) +
               (1 - m0) * exp(-lam * a)
      }
      pmax(0, pmin(1, 1 - n_a))
    })
  })  # rows = ages, cols = draws

  ribbon_df <- data.frame(
    age  = age_grid,
    lo95 = apply(prev_mat, 1, quantile, probs = 0.025),
    lo50 = apply(prev_mat, 1, quantile, probs = 0.25),
    med  = apply(prev_mat, 1, quantile, probs = 0.50),
    hi50 = apply(prev_mat, 1, quantile, probs = 0.75),
    hi95 = apply(prev_mat, 1, quantile, probs = 0.975)
  )

  ggplot() +
    geom_ribbon(
      data = ribbon_df,
      aes(x = age, ymin = lo95, ymax = hi95),
      fill = "steelblue", alpha = 0.20
    ) +
    geom_ribbon(
      data = ribbon_df,
      aes(x = age, ymin = lo50, ymax = hi50),
      fill = "steelblue", alpha = 0.40
    ) +
    geom_line(
      data = ribbon_df,
      aes(x = age, y = med),
      colour = "steelblue", linewidth = 1
    ) +
    geom_point(
      data = obs,
      aes(x = age, y = obs_prev, size = total),
      colour = "black", alpha = 0.8
    ) +
    scale_size_continuous(name = "Sample size", range = c(2, 5)) +
    scale_y_continuous(
      labels = scales::percent_format(accuracy = 1),
      limits = c(0, 1)
    ) +
    labs(
      title    = "Serocatalytic Model Fit",
      subtitle = sprintf(
        "Posterior median with 50%% / 95%% credible intervals  |  \u03bb = %.3f, \u03c9 = %.3f",
        fit_result$summary["lambda", "50%"],
        fit_result$summary["omega",  "50%"]
      ),
      x = "Age (years)",
      y = "Seroprevalence"
    ) +
    theme_minimal()
}

