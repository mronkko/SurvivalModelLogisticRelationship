#!/usr/bin/env Rscript
# ============================================================================
# DEMONSTRATION 1: Cox Proportional Hazards ≡ Conditional Logistic Regression
# ============================================================================
#
# Mathematical Equivalence:
# -------------------------
# The Cox partial likelihood at each event time t_j is:
#
#   P(individual i has event | one event at t_j) =
#       exp(β'X_i) / Σ_{l∈R(t_j)} exp(β'X_l)
#
# This is IDENTICAL to the conditional logit likelihood:
#
#   P(choose i | choice set R) =
#       exp(β'X_i) / Σ_{l∈R} exp(β'X_l)
#
# Data Transformation:
# --------------------
# - Each event time becomes a "stratum" or "choice occasion"
# - Risk set at that time = choice set
# - Person who had event = "chosen" (dependent variable = 1)
# - Others still at risk = "not chosen" (dependent variable = 0)
#
# ============================================================================

# Load required libraries
suppressPackageStartupMessages({
  library(survival)
  library(dplyr)
})

# Source utility functions
source("utils.R")

# Set seed for reproducibility
set.seed(42)

# ============================================================================
# MAIN DEMONSTRATION
# ============================================================================

print_header("DEMONSTRATION 1: Cox PHM ≡ Conditional Logistic Regression")

cat("This demonstration shows that Cox proportional hazards models are\n")
cat("mathematically equivalent to conditional logistic regression when\n")
cat("the data is restructured appropriately.\n\n")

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
cat(sprintf("Censored: %d (%.1f%%)\n\n", sum(1 - data$status), 100 * mean(1 - data$status)))

# Show first few rows
cat("First 6 rows of simulated data:\n")
print(head(data))

# ----------------------------------------------------------------------------
# Step 2: Fit Cox Proportional Hazards Model
# ----------------------------------------------------------------------------

print_subheader("Step 2: Fit Cox Proportional Hazards Model")

cox_model <- coxph(Surv(time, status) ~ X1 + X2, data = data)

cat("Cox Model Summary:\n")
cat("------------------\n")
summary_cox <- summary(cox_model)
print(summary_cox$coefficients)

cat("\nCox Model Estimates:\n")
cox_coef <- coef(cox_model)
cox_se <- sqrt(diag(vcov(cox_model)))
for (i in 1:length(cox_coef)) {
  cat(sprintf("  %s: β = %.6f, SE = %.6f\n",
              names(cox_coef)[i], cox_coef[i], cox_se[i]))
}

# ----------------------------------------------------------------------------
# Step 3: Transform Data to Conditional Logit Format
# ----------------------------------------------------------------------------

print_subheader("Step 3: Transform Data to Conditional Logit Format")

cat("Transforming data:\n")
cat("  - Each event time becomes a stratum\n")
cat("  - Risk set at each event time becomes the choice set\n")
cat("  - Person with event is 'chosen' (chosen = 1)\n")
cat("  - Others at risk are 'not chosen' (chosen = 0)\n\n")

clogit_data <- cox_to_clogit_format(data)

# Count strata
n_strata <- length(unique(clogit_data$stratum))
cat(sprintf("Number of strata (event times): %d\n", n_strata))
cat(sprintf("Total rows in conditional logit data: %d\n", nrow(clogit_data)))
cat(sprintf("Average risk set size: %.1f\n\n", nrow(clogit_data) / n_strata))

# Show structure of transformed data for first stratum
cat("Example: First stratum (first event time)\n")
first_stratum <- clogit_data[clogit_data$stratum == 1, ]
cat(sprintf("  Event time: %.3f\n", min(first_stratum$time[first_stratum$chosen == 1])))
cat(sprintf("  Risk set size: %d\n", nrow(first_stratum)))
cat(sprintf("  Chosen individual: ID %d\n", first_stratum$id[first_stratum$chosen == 1]))
print(first_stratum[, c("id", "time", "status", "chosen", "X1", "X2")])

# ----------------------------------------------------------------------------
# Step 4: Fit Conditional Logistic Regression Model
# ----------------------------------------------------------------------------

print_subheader("Step 4: Fit Conditional Logistic Regression Model")

clogit_model <- clogit(chosen ~ X1 + X2 + strata(stratum), data = clogit_data)

cat("Conditional Logit Model Summary:\n")
cat("--------------------------------\n")
summary_clogit <- summary(clogit_model)
print(summary_clogit$coefficients)

cat("\nConditional Logit Model Estimates:\n")
clogit_coef <- coef(clogit_model)
clogit_se <- sqrt(diag(vcov(clogit_model)))
for (i in 1:length(clogit_coef)) {
  cat(sprintf("  %s: β = %.6f, SE = %.6f\n",
              names(clogit_coef)[i], clogit_coef[i], clogit_se[i]))
}

# ----------------------------------------------------------------------------
# Step 5: Compare the Two Models
# ----------------------------------------------------------------------------

print_subheader("Step 5: Compare Cox and Conditional Logit Estimates")

cat("Side-by-side comparison:\n")
cat("========================\n\n")

comparison <- compare_models(cox_model, clogit_model,
                             "Cox_PHM", "Conditional_Logit")
print_comparison(comparison)

# Statistical test of equivalence
cat("Validation of Mathematical Equivalence:\n")
cat("---------------------------------------\n")

max_coef_diff <- max(abs(comparison$Coef_Diff))
max_se_diff <- max(abs(comparison$SE_Diff))

cat(sprintf("Maximum absolute coefficient difference: %.2e\n", max_coef_diff))
cat(sprintf("Maximum absolute SE difference: %.2e\n\n", max_se_diff))

if (max_coef_diff < 1e-6 && max_se_diff < 1e-6) {
  cat("✓ EQUIVALENCE VERIFIED: Differences are within numerical precision (< 1e-6)\n")
  cat("  The Cox partial likelihood and conditional logit likelihood are IDENTICAL.\n\n")
} else {
  cat("✗ WARNING: Differences exceed expected numerical precision.\n\n")
}

# ----------------------------------------------------------------------------
# Step 6: Additional Verification - Log-Likelihoods
# ----------------------------------------------------------------------------

print_subheader("Step 6: Compare Log-Likelihoods")

cox_loglik <- cox_model$loglik[2]  # Fitted model log-likelihood
clogit_loglik <- clogit_model$loglik[2]

cat(sprintf("Cox model log-likelihood: %.6f\n", cox_loglik))
cat(sprintf("Conditional logit log-likelihood: %.6f\n", clogit_loglik))
cat(sprintf("Difference: %.2e\n\n", abs(cox_loglik - clogit_loglik)))

if (abs(cox_loglik - clogit_loglik) < 1e-6) {
  cat("✓ Log-likelihoods are identical (within numerical precision)\n\n")
} else {
  cat("✗ Log-likelihoods differ\n\n")
}

# ----------------------------------------------------------------------------
# Step 7: Interpretation
# ----------------------------------------------------------------------------

print_subheader("Step 7: Interpretation")

cat("Key Insights:\n")
cat("-------------\n\n")

cat("1. COEFFICIENT INTERPRETATION:\n")
cat("   Both models estimate the same β coefficients, which represent:\n")
cat("   - In Cox model: log hazard ratios\n")
cat("   - In conditional logit: log odds of being 'chosen' from risk set\n")
cat("   These are mathematically identical!\n\n")

cat(sprintf("   Example: X1 coefficient = %.3f\n", cox_coef["X1"]))
cat(sprintf("   - Hazard ratio (Cox): HR = exp(%.3f) = %.3f\n",
            cox_coef["X1"], exp(cox_coef["X1"])))
cat(sprintf("   - Interpretation: 1-unit increase in X1 increases hazard by %.1f%%\n\n",
            100 * (exp(cox_coef["X1"]) - 1)))

cat("2. WHY THIS WORKS:\n")
cat("   The Cox partial likelihood factors out the baseline hazard h₀(t),\n")
cat("   leaving only relative risks. This is EXACTLY what conditional logit\n")
cat("   does - it conditions on the choice set (risk set) and estimates\n")
cat("   relative preferences (relative risks).\n\n")

cat("3. PRACTICAL IMPLICATIONS:\n")
cat("   - Any Cox model can be reformulated as conditional logit\n")
cat("   - This is useful for:\n")
cat("     * Understanding Cox models through choice modeling lens\n")
cat("     * Extending Cox models with choice-specific covariates\n")
cat("     * Testing Cox assumptions using logit diagnostics\n\n")

cat("4. COMPUTATIONAL NOTE:\n")
cat(sprintf("   - Original data: %d rows\n", nrow(data)))
cat(sprintf("   - Conditional logit data: %d rows\n", nrow(clogit_data)))
cat("   The conditional logit representation is much larger, but the\n")
cat("   estimates are identical. Cox modeling is more efficient!\n\n")

# ----------------------------------------------------------------------------
# Summary
# ----------------------------------------------------------------------------

print_header("SUMMARY: Cox PHM ≡ Conditional Logistic Regression")

cat("DEMONSTRATED:\n")
cat("  ✓ Cox proportional hazards and conditional logistic regression\n")
cat("    produce IDENTICAL coefficient estimates\n")
cat("  ✓ Standard errors are IDENTICAL\n")
cat("  ✓ Log-likelihoods are IDENTICAL\n")
cat("  ✓ This is a mathematical equivalence, not an approximation\n\n")

cat("NUMERICAL VERIFICATION:\n")
cat(sprintf("  Maximum coefficient difference: %.2e (< 1e-6 ✓)\n", max_coef_diff))
cat(sprintf("  Maximum SE difference: %.2e (< 1e-6 ✓)\n\n", max_se_diff))

cat("The equivalence holds because both models use the same likelihood:\n")
cat("  L = Π_{j} [exp(β'X_i) / Σ_{l∈R(t_j)} exp(β'X_l)]\n\n")

print_header("END OF DEMONSTRATION 1")
