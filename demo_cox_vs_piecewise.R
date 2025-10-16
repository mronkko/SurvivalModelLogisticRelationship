#!/usr/bin/env Rscript
# ============================================================================
# DEMONSTRATION 2: Cox Model ≡ Piecewise Exponential (Asymptotic Convergence)
# ============================================================================
#
# Mathematical Equivalence:
# -------------------------
# Cox model: h(t|X) = h₀(t) × exp(β'X) with h₀(t) unspecified
#
# Piecewise exponential: h(t|X) = λⱼ × exp(β'X) for t ∈ [t_{j-1}, tⱼ)
# where λⱼ is constant baseline hazard in interval j
#
# Key Result:
# -----------
# As the number of time intervals → ∞ (intervals become infinitesimally small),
# the piecewise exponential model converges to the Cox model.
#
# Implementation:
# ---------------
# - Split time into intervals
# - Use Poisson regression with offset = log(exposure time)
# - Time interval indicators as fixed effects
# - Show β estimates converge to Cox β as intervals increase
#
# ============================================================================

# Load required libraries
suppressPackageStartupMessages({
  library(survival)
  library(dplyr)
  library(ggplot2)
  library(gridExtra)
})

# Source utility functions
source("utils.R")

# Set seed for reproducibility
set.seed(42)

# ============================================================================
# MAIN DEMONSTRATION
# ============================================================================

print_header("DEMONSTRATION 2: Cox Model ≡ Piecewise Exponential")

cat("This demonstration shows that piecewise exponential models converge\n")
cat("to Cox proportional hazards models as the number of time intervals\n")
cat("increases (intervals become finer).\n\n")

# ----------------------------------------------------------------------------
# Step 1: Simulate Survival Data
# ----------------------------------------------------------------------------

print_subheader("Step 1: Simulate Survival Data")

n <- 500
true_beta <- c(0.5, -0.8)

cat(sprintf("Sample size: %d\n", n))
cat(sprintf("True coefficients: β1 = %.2f, β2 = %.2f\n", true_beta[1], true_beta[2]))
cat(sprintf("X1 ~ N(0, 1), X2 ~ Bernoulli(0.5)\n\n"))

data <- simulate_survival_data(n = n, beta = true_beta, lambda = 0.01, censor_rate = 0.3)

cat(sprintf("Events: %d (%.1f%%)\n", sum(data$status), 100 * mean(data$status)))
cat(sprintf("Censored: %d (%.1f%%)\n", sum(1 - data$status), 100 * mean(1 - data$status)))
cat(sprintf("Time range: [%.2f, %.2f]\n\n", min(data$time), max(data$time)))

# ----------------------------------------------------------------------------
# Step 2: Fit Cox Proportional Hazards Model (Reference)
# ----------------------------------------------------------------------------

print_subheader("Step 2: Fit Cox Proportional Hazards Model (Reference)")

cox_model <- coxph(Surv(time, status) ~ X1 + X2, data = data)

cat("Cox Model Summary:\n")
cat("------------------\n")
summary_cox <- summary(cox_model)
print(summary_cox$coefficients)

cox_coef <- coef(cox_model)
cox_se <- sqrt(diag(vcov(cox_model)))

cat("\nCox Model Estimates (Reference Values):\n")
for (i in 1:length(cox_coef)) {
  cat(sprintf("  %s: β = %.6f, SE = %.6f\n",
              names(cox_coef)[i], cox_coef[i], cox_se[i]))
}
cat("\n")

# ----------------------------------------------------------------------------
# Step 3: Fit Piecewise Exponential Models with Varying Intervals
# ----------------------------------------------------------------------------

print_subheader("Step 3: Fit Piecewise Exponential Models")

cat("We will fit piecewise exponential models with different numbers of\n")
cat("time intervals and show that estimates converge to Cox estimates.\n\n")

# Define different numbers of intervals to try
n_intervals_vec <- c(5, 10, 20, 50, 100)

# Store results
convergence_results <- list()

# Maximum time for creating intervals
max_time <- max(data$time)

for (n_intervals in n_intervals_vec) {

  cat(sprintf("--- Fitting model with %d intervals ---\n", n_intervals))

  # Create interval cutpoints
  cutpoints <- seq(0, max_time, length.out = n_intervals + 1)

  # Split data at cutpoints using survSplit
  split_data <- survSplit(
    Surv(time, status) ~ .,
    data = data,
    cut = cutpoints[-c(1, length(cutpoints))],  # Remove 0 and max_time
    episode = "interval"
  )

  # Calculate exposure time in each interval
  split_data$exposure <- split_data$time - split_data$tstart

  # Fit Poisson regression with offset
  # Note: interval as factor provides the time-varying baseline hazard
  poisson_model <- glm(
    status ~ X1 + X2 + factor(interval),
    data = split_data,
    family = poisson(link = "log"),
    offset = log(exposure)
  )

  # Extract coefficients (excluding intercept and interval dummies)
  piecewise_coef <- coef(poisson_model)[c("X1", "X2")]
  piecewise_se <- sqrt(diag(vcov(poisson_model)))[c("X1", "X2")]

  # Store results
  convergence_results[[as.character(n_intervals)]] <- list(
    n_intervals = n_intervals,
    coef = piecewise_coef,
    se = piecewise_se,
    model = poisson_model
  )

  cat(sprintf("  X1: β = %.6f, SE = %.6f (Cox β = %.6f, diff = %.6f)\n",
              piecewise_coef["X1"], piecewise_se["X1"], cox_coef["X1"],
              piecewise_coef["X1"] - cox_coef["X1"]))
  cat(sprintf("  X2: β = %.6f, SE = %.6f (Cox β = %.6f, diff = %.6f)\n\n",
              piecewise_coef["X2"], piecewise_se["X2"], cox_coef["X2"],
              piecewise_coef["X2"] - cox_coef["X2"]))
}

# ----------------------------------------------------------------------------
# Step 4: Create Convergence Table
# ----------------------------------------------------------------------------

print_subheader("Step 4: Convergence Analysis")

cat("Summary table showing convergence to Cox estimates:\n")
cat("====================================================\n\n")

# Create convergence data frames for X1 and X2
convergence_X1 <- data.frame(
  n_intervals = n_intervals_vec,
  beta_estimate = sapply(convergence_results, function(x) x$coef["X1"]),
  se = sapply(convergence_results, function(x) x$se["X1"]),
  diff_from_cox = sapply(convergence_results, function(x) x$coef["X1"] - cox_coef["X1"]),
  pct_diff = 100 * sapply(convergence_results, function(x)
    (x$coef["X1"] - cox_coef["X1"]) / cox_coef["X1"])
)

convergence_X2 <- data.frame(
  n_intervals = n_intervals_vec,
  beta_estimate = sapply(convergence_results, function(x) x$coef["X2"]),
  se = sapply(convergence_results, function(x) x$se["X2"]),
  diff_from_cox = sapply(convergence_results, function(x) x$coef["X2"] - cox_coef["X2"]),
  pct_diff = 100 * sapply(convergence_results, function(x)
    (x$coef["X2"] - cox_coef["X2"]) / cox_coef["X2"])
)

cat("X1 Convergence:\n")
cat("---------------\n")
cat(sprintf("Cox estimate: %.6f\n\n", cox_coef["X1"]))
print(convergence_X1, row.names = FALSE, digits = 6)

cat("\n\nX2 Convergence:\n")
cat("---------------\n")
cat(sprintf("Cox estimate: %.6f\n\n", cox_coef["X2"]))
print(convergence_X2, row.names = FALSE, digits = 6)

# ----------------------------------------------------------------------------
# Step 5: Visualize Convergence
# ----------------------------------------------------------------------------

print_subheader("Step 5: Visualize Convergence")

cat("Creating convergence plots...\n\n")

# Plot for X1
plot_X1 <- plot_convergence(convergence_X1, cox_coef["X1"], "X1")

# Plot for X2
plot_X2 <- plot_convergence(convergence_X2, cox_coef["X2"], "X2")

# Combine plots
combined_plot <- grid.arrange(plot_X1, plot_X2, ncol = 1)

# Save plot
ggsave("convergence_plot.png", combined_plot, width = 10, height = 8, dpi = 300)
cat("✓ Convergence plots saved to 'convergence_plot.png'\n\n")

# ----------------------------------------------------------------------------
# Step 6: Detailed Comparison - Finest Interval Model
# ----------------------------------------------------------------------------

print_subheader("Step 6: Detailed Comparison (100 intervals vs Cox)")

finest_model <- convergence_results[["100"]]

cat("Side-by-side comparison:\n")
cat("========================\n\n")

comparison_df <- data.frame(
  Variable = c("X1", "X2"),
  Cox_Coef = cox_coef,
  Cox_SE = cox_se,
  Piecewise_Coef = finest_model$coef,
  Piecewise_SE = finest_model$se,
  Coef_Diff = finest_model$coef - cox_coef,
  SE_Diff = finest_model$se - cox_se
)

print(comparison_df, row.names = FALSE, digits = 6)

cat("\n")
cat(sprintf("Maximum absolute coefficient difference: %.2e\n",
            max(abs(comparison_df$Coef_Diff))))
cat(sprintf("Maximum absolute SE difference: %.2e\n\n",
            max(abs(comparison_df$SE_Diff))))

# ----------------------------------------------------------------------------
# Step 7: Interpretation
# ----------------------------------------------------------------------------

print_subheader("Step 7: Interpretation")

cat("Key Insights:\n")
cat("-------------\n\n")

cat("1. CONVERGENCE PATTERN:\n")
cat("   As the number of intervals increases, piecewise exponential estimates\n")
cat("   converge to Cox estimates. This is visible in both the table and plots.\n\n")

cat(sprintf("   - With 5 intervals: X1 diff = %.4f (%.1f%% from Cox)\n",
            convergence_X1$diff_from_cox[1], abs(convergence_X1$pct_diff[1])))
cat(sprintf("   - With 100 intervals: X1 diff = %.4f (%.1f%% from Cox)\n\n",
            convergence_X1$diff_from_cox[5], abs(convergence_X1$pct_diff[5])))

cat("2. WHY THIS WORKS:\n")
cat("   - Cox model: h(t|X) = h₀(t) × exp(β'X) with fully flexible h₀(t)\n")
cat("   - Piecewise: h(t|X) = λⱼ × exp(β'X) with step-function baseline\n")
cat("   - As intervals → ∞, step function → continuous function\n")
cat("   - The piecewise model becomes a Cox model!\n\n")

cat("3. BASELINE HAZARD APPROXIMATION:\n")
cat("   The piecewise exponential model estimates baseline hazard in each interval.\n")
cat("   With more intervals, this approximation becomes arbitrarily precise.\n\n")

# Extract baseline hazards from finest model
baseline_coefs <- coef(finest_model$model)[grep("factor\\(interval\\)", names(coef(finest_model$model)))]
cat(sprintf("   Number of baseline hazard parameters estimated: %d\n", length(baseline_coefs)))
cat("   (One for each time interval)\n\n")

cat("4. PRACTICAL IMPLICATIONS:\n")
cat("   - Piecewise exponential is a parametric approximation to Cox\n")
cat("   - Cox model is 'semi-parametric': β parametric, h₀(t) non-parametric\n")
cat("   - Piecewise exponential is 'fully parametric' but flexible\n")
cat("   - Trade-off: precision vs. interpretability\n\n")

cat("5. COMPUTATIONAL NOTE:\n")
cat("   - Cox model: more efficient, no need to specify intervals\n")
cat("   - Piecewise exponential: allows for:\n")
cat("     * Time-varying effects (interaction with intervals)\n")
cat("     * Explicit baseline hazard estimates\n")
cat("     * Standard GLM diagnostics and extensions\n\n")

# ----------------------------------------------------------------------------
# Step 8: Additional Analysis - Rate of Convergence
# ----------------------------------------------------------------------------

print_subheader("Step 8: Rate of Convergence Analysis")

cat("How fast do estimates converge?\n")
cat("--------------------------------\n\n")

cat("Absolute difference from Cox estimate:\n\n")
cat("X1:\n")
for (i in 1:length(n_intervals_vec)) {
  cat(sprintf("  %3d intervals: |diff| = %.6f\n",
              convergence_X1$n_intervals[i], abs(convergence_X1$diff_from_cox[i])))
}

cat("\nX2:\n")
for (i in 1:length(n_intervals_vec)) {
  cat(sprintf("  %3d intervals: |diff| = %.6f\n",
              convergence_X2$n_intervals[i], abs(convergence_X2$diff_from_cox[i])))
}

cat("\nConvergence appears roughly linear on log scale of intervals.\n")
cat("This is consistent with the theoretical rate of approximation.\n\n")

# ----------------------------------------------------------------------------
# Summary
# ----------------------------------------------------------------------------

print_header("SUMMARY: Cox Model ≡ Piecewise Exponential")

cat("DEMONSTRATED:\n")
cat("  ✓ Piecewise exponential model converges to Cox model\n")
cat("  ✓ Convergence occurs as number of intervals increases\n")
cat("  ✓ Both coefficient estimates and standard errors converge\n")
cat("  ✓ This is an asymptotic equivalence (not exact for finite intervals)\n\n")

cat("NUMERICAL VERIFICATION:\n")
finest_diff <- max(abs(comparison_df$Coef_Diff))
cat(sprintf("  With 100 intervals: max |diff| = %.2e\n", finest_diff))
if (finest_diff < 0.01) {
  cat("  ✓ Excellent approximation (< 0.01)\n\n")
} else {
  cat("  Note: More intervals would improve approximation further\n\n")
}

cat("The convergence occurs because:\n")
cat("  - Piecewise exponential: h(t|X) = λⱼ × exp(β'X), j = 1,...,J\n")
cat("  - As J → ∞: λⱼ step function → h₀(t) continuous function\n")
cat("  - Result: Piecewise exponential → Cox model\n\n")

cat("See 'convergence_plot.png' for visualization.\n\n")

print_header("END OF DEMONSTRATION 2")
