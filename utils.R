# ============================================================================
# Utility Functions for Survival Analysis Demonstrations
# ============================================================================

# ----------------------------------------------------------------------------
# Data Simulation Functions
# ----------------------------------------------------------------------------

#' Simulate survival data with covariates
#'
#' @param n Sample size
#' @param beta Vector of true coefficients
#' @param lambda Baseline hazard rate (for exponential distribution)
#' @param censor_rate Proportion of observations to censor
#' @return Data frame with columns: id, time, status, X1, X2, ...
simulate_survival_data <- function(n = 500, beta = c(0.5, -0.8),
                                   lambda = 0.01, censor_rate = 0.3) {

  # Generate covariates
  X1 <- rnorm(n)
  X2 <- rbinom(n, 1, 0.5)
  X <- cbind(X1, X2)

  # Generate survival times from exponential distribution
  # h(t|X) = lambda * exp(beta'X)
  # T ~ Exponential(lambda * exp(beta'X))
  linear_predictor <- as.vector(X %*% beta)
  event_times <- rexp(n, rate = lambda * exp(linear_predictor))

  # Generate censoring times
  censor_times <- rexp(n, rate = lambda * censor_rate / (1 - censor_rate))

  # Observed time is minimum of event and censoring time
  observed_time <- pmin(event_times, censor_times)
  status <- as.numeric(event_times <= censor_times)

  # Create data frame
  data.frame(
    id = 1:n,
    time = observed_time,
    status = status,
    X1 = X1,
    X2 = X2
  )
}


#' Simulate discrete-time survival data
#'
#' @param n Sample size
#' @param n_periods Number of time periods
#' @param beta Vector of true coefficients
#' @param baseline_hazard Vector of baseline hazards for each period
#' @return Data frame in person-period format
simulate_discrete_survival_data <- function(n = 500, n_periods = 12,
                                            beta = c(0.5, -0.8),
                                            baseline_hazard = NULL) {

  # Default baseline hazard (increasing over time)
  if (is.null(baseline_hazard)) {
    baseline_hazard <- 0.02 + 0.005 * (1:n_periods)
  }

  # Generate covariates
  X1 <- rnorm(n)
  X2 <- rbinom(n, 1, 0.5)

  # Create person-period data
  person_period_data <- data.frame()

  for (i in 1:n) {
    linear_predictor <- beta[1] * X1[i] + beta[2] * X2[i]

    # Simulate event in each period
    for (t in 1:n_periods) {
      # Discrete-time hazard (complementary log-log link)
      hazard <- 1 - exp(-baseline_hazard[t] * exp(linear_predictor))

      event <- rbinom(1, 1, hazard)

      person_period_data <- rbind(person_period_data, data.frame(
        id = i,
        period = t,
        start = t - 1,
        stop = t,
        event = event,
        X1 = X1[i],
        X2 = X2[i]
      ))

      # If event occurred, stop follow-up
      if (event == 1) break
    }
  }

  person_period_data
}


# ----------------------------------------------------------------------------
# Data Transformation Functions
# ----------------------------------------------------------------------------

#' Convert Cox survival data to conditional logit format
#'
#' Creates strata from event times and expands risk sets
#'
#' @param data Survival data with time, status, and covariates
#' @return Data frame in conditional logit format with stratum variable
cox_to_clogit_format <- function(data) {

  # Get unique event times (only for events, not censoring)
  event_times <- sort(unique(data$time[data$status == 1]))

  clogit_data <- data.frame()
  stratum_id <- 1

  for (event_time in event_times) {
    # Risk set: all individuals still at risk at this time
    risk_set <- data[data$time >= event_time, ]

    # Create chosen variable (1 for person who had event, 0 for others)
    risk_set$chosen <- as.numeric(risk_set$time == event_time & risk_set$status == 1)

    # Add stratum identifier
    risk_set$stratum <- stratum_id

    # Append to conditional logit data
    clogit_data <- rbind(clogit_data, risk_set)

    stratum_id <- stratum_id + 1
  }

  clogit_data
}


# ----------------------------------------------------------------------------
# Comparison and Validation Functions
# ----------------------------------------------------------------------------

#' Compare two model fits
#'
#' @param model1 First fitted model
#' @param model2 Second fitted model
#' @param model1_name Name for first model
#' @param model2_name Name for second model
#' @return Comparison data frame
compare_models <- function(model1, model2, model1_name = "Model 1",
                          model2_name = "Model 2") {

  # Extract coefficients and standard errors
  coef1 <- coef(model1)
  coef2 <- coef(model2)

  se1 <- sqrt(diag(vcov(model1)))
  se2 <- sqrt(diag(vcov(model2)))

  # Create comparison data frame
  comparison <- data.frame(
    Variable = names(coef1),
    Model1_Coef = coef1,
    Model1_SE = se1,
    Model2_Coef = coef2,
    Model2_SE = se2,
    Coef_Diff = coef1 - coef2,
    SE_Diff = se1 - se2
  )

  colnames(comparison)[2:3] <- paste0(model1_name, c("_Coef", "_SE"))
  colnames(comparison)[4:5] <- paste0(model2_name, c("_Coef", "_SE"))

  comparison
}


#' Print formatted comparison table
#'
#' @param comparison Comparison data frame from compare_models()
print_comparison <- function(comparison) {
  cat("\n")
  print(comparison, row.names = FALSE, digits = 6)
  cat("\n")

  # Print maximum absolute differences
  cat(sprintf("Maximum absolute coefficient difference: %.2e\n",
              max(abs(comparison$Coef_Diff))))
  cat(sprintf("Maximum absolute SE difference: %.2e\n\n",
              max(abs(comparison$SE_Diff))))
}


# ----------------------------------------------------------------------------
# Plotting Functions
# ----------------------------------------------------------------------------

#' Plot convergence of piecewise exponential to Cox estimates
#'
#' @param convergence_data Data frame with columns: n_intervals, beta_estimate, se
#' @param cox_beta True Cox coefficient estimate
#' @param variable_name Name of the variable being plotted
#' @return ggplot object
plot_convergence <- function(convergence_data, cox_beta, variable_name = "X") {

  require(ggplot2)

  ggplot(convergence_data, aes(x = n_intervals, y = beta_estimate)) +
    geom_line(color = "steelblue", size = 1) +
    geom_point(color = "steelblue", size = 3) +
    geom_hline(yintercept = cox_beta, linetype = "dashed",
               color = "red", size = 1) +
    geom_ribbon(aes(ymin = beta_estimate - 1.96 * se,
                    ymax = beta_estimate + 1.96 * se),
                alpha = 0.2, fill = "steelblue") +
    labs(
      title = sprintf("Convergence of Piecewise Exponential to Cox Estimate (%s)",
                     variable_name),
      subtitle = "Red dashed line = Cox estimate, Blue ribbon = 95% CI",
      x = "Number of Time Intervals",
      y = "Coefficient Estimate"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10),
      axis.title = element_text(size = 12)
    )
}


#' Print section header
#'
#' @param title Section title
#' @param width Width of header line
print_header <- function(title, width = 70) {
  line <- paste(rep("=", width), collapse = "")
  cat("\n", line, "\n", sep = "")
  cat(title, "\n")
  cat(line, "\n\n", sep = "")
}


#' Print subsection header
#'
#' @param title Subsection title
print_subheader <- function(title) {
  cat("\n--- ", title, " ---\n\n", sep = "")
}
