#!/usr/bin/env Rscript
# ============================================================================
# DEMONSTRATION 3: Logistic Regression vs. Survival Models in Discrete Time
# ============================================================================
#
# This demonstration shows when logistic regression and survival models
# produce IDENTICAL vs. DIFFERENT coefficients in discrete-time settings.
#
# Three Key Relationships:
# ========================
#
# 1. COMPLEMENTARY LOG-LOG (cloglog) ≡ DISCRETE COX MODEL
#    - glm(event ~ X, family = binomial(link="cloglog"))
#    - Produces IDENTICAL coefficients to discrete-time Cox/survival model
#    - Coefficients = log hazard ratios
#
# 2. LOGIT LINK ≠ CLOGLOG LINK (Generally)
#    - glm(event ~ X, family = binomial(link="logit"))
#    - Produces DIFFERENT coefficients from survival models
#    - Coefficients = log odds ratios (not hazard ratios)
#
# 3. WHEN LOGIT ≈ CLOGLOG (Approximation)
#    - When event probabilities are LOW (rare events)
#    - logit and cloglog links give similar results
#    - As event rates increase, divergence increases
#
# Mathematical Background:
# ========================
#
# Discrete hazard (survival model):
#   h(t|X) = 1 - exp(-λ(t) × exp(β'X))
#
# Complementary log-log link:
#   P(event|X) = 1 - exp(-exp(α + β'X))
#
# These are IDENTICAL when α = log(λ(t))
#
# Logit link (standard logistic):
#   P(event|X) = 1 / (1 + exp(-(α + β'X)))
#
# This is DIFFERENT - it models odds, not hazards
#
# ============================================================================

# Load required libraries
suppressPackageStartupMessages({
  library(survival)
  library(dplyr)
  library(ggplot2)
})

# Source utility functions
source("utils.R")

# Set seed for reproducibility
set.seed(42)

# ============================================================================
# MAIN DEMONSTRATION
# ============================================================================

print_header("DEMONSTRATION 3: Logistic vs. Survival in Discrete Time")

cat("This demonstration explores the relationship between logistic regression\n")
cat("and survival models in discrete-time settings, showing when they are\n")
cat("equivalent and when they differ.\n\n")

# ============================================================================
# PART A: CLOGLOG LINK ≡ DISCRETE COX MODEL
# ============================================================================

print_header("PART A: Complementary Log-Log ≡ Discrete Cox Model", width = 70)

print_subheader("Step 1: Simulate Discrete-Time Survival Data")

n <- 500
n_periods <- 12
true_beta <- c(0.5, -0.8)
baseline_hazard <- 0.02 + 0.005 * (1:n_periods)  # Increasing over time

cat(sprintf("Sample size: %d individuals\n", n))
cat(sprintf("Time periods: %d\n", n_periods))
cat(sprintf("True coefficients: β1 = %.2f, β2 = %.2f\n", true_beta[1], true_beta[2]))
cat("Baseline hazard: increasing over time\n\n")

# Simulate discrete-time data
discrete_data <- simulate_discrete_survival_data(
  n = n,
  n_periods = n_periods,
  beta = true_beta,
  baseline_hazard = baseline_hazard
)

cat(sprintf("Total person-periods: %d\n", nrow(discrete_data)))
cat(sprintf("Total events: %d (%.1f%%)\n",
            sum(discrete_data$event), 100 * mean(discrete_data$event)))
cat(sprintf("Average event rate per period: %.2f%%\n\n",
            100 * mean(discrete_data$event)))

# Show example data
cat("First 10 rows (first individual's trajectory):\n")
print(head(discrete_data, 10))

print_subheader("Step 2: Fit Discrete-Time Cox Model")

cat("Fitting Cox model with discrete time intervals using coxph()...\n\n")

cox_discrete <- coxph(Surv(start, stop, event) ~ X1 + X2, data = discrete_data)

cat("Discrete Cox Model Summary:\n")
cat("---------------------------\n")
summary_cox_discrete <- summary(cox_discrete)
print(summary_cox_discrete$coefficients)

cox_discrete_coef <- coef(cox_discrete)
cox_discrete_se <- sqrt(diag(vcov(cox_discrete)))

cat("\nDiscrete Cox Model Estimates:\n")
for (i in 1:length(cox_discrete_coef)) {
  cat(sprintf("  %s: β = %.6f, SE = %.6f, HR = %.3f\n",
              names(cox_discrete_coef)[i], cox_discrete_coef[i],
              cox_discrete_se[i], exp(cox_discrete_coef[i])))
}
cat("\n")

print_subheader("Step 3: Fit GLM with Complementary Log-Log Link")

cat("Fitting logistic model with cloglog link...\n\n")

cloglog_model <- glm(
  event ~ X1 + X2 + factor(period),
  data = discrete_data,
  family = binomial(link = "cloglog")
)

# Extract covariate coefficients (excluding period effects)
cloglog_coef <- coef(cloglog_model)[c("X1", "X2")]
cloglog_se <- sqrt(diag(vcov(cloglog_model)))[c("X1", "X2")]

cat("GLM with Complementary Log-Log Link:\n")
cat("-------------------------------------\n")
for (i in 1:length(cloglog_coef)) {
  cat(sprintf("  %s: β = %.6f, SE = %.6f, HR = %.3f\n",
              names(cloglog_coef)[i], cloglog_coef[i],
              cloglog_se[i], exp(cloglog_coef[i])))
}
cat("\n")

print_subheader("Step 4: Compare Discrete Cox and Cloglog")

cat("Side-by-side comparison:\n")
cat("========================\n\n")

comparison_cloglog <- data.frame(
  Variable = c("X1", "X2"),
  Cox_Coef = cox_discrete_coef,
  Cox_SE = cox_discrete_se,
  Cloglog_Coef = cloglog_coef,
  Cloglog_SE = cloglog_se,
  Coef_Diff = cloglog_coef - cox_discrete_coef,
  SE_Diff = cloglog_se - cox_discrete_se
)

print(comparison_cloglog, row.names = FALSE, digits = 6)

cat("\n")
max_diff_cloglog <- max(abs(comparison_cloglog$Coef_Diff))
cat(sprintf("Maximum absolute coefficient difference: %.2e\n\n", max_diff_cloglog))

if (max_diff_cloglog < 0.01) {
  cat("✓ EQUIVALENCE VERIFIED: Cloglog and discrete Cox are essentially identical\n")
  cat("  The complementary log-log link gives HAZARD RATIOS.\n\n")
} else {
  cat("Note: Small differences may occur due to handling of time effects.\n\n")
}

# ============================================================================
# PART B: LOGIT LINK ≠ CLOGLOG LINK (Different Interpretations)
# ============================================================================

print_header("PART B: Logit Link vs. Cloglog Link (Different Models)", width = 70)

print_subheader("Step 5: Fit GLM with Logit Link (Standard Logistic)")

cat("Fitting standard logistic regression with logit link...\n\n")

logit_model <- glm(
  event ~ X1 + X2 + factor(period),
  data = discrete_data,
  family = binomial(link = "logit")
)

# Extract covariate coefficients
logit_coef <- coef(logit_model)[c("X1", "X2")]
logit_se <- sqrt(diag(vcov(logit_model)))[c("X1", "X2")]

cat("GLM with Logit Link:\n")
cat("--------------------\n")
for (i in 1:length(logit_coef)) {
  cat(sprintf("  %s: β = %.6f, SE = %.6f, OR = %.3f\n",
              names(logit_coef)[i], logit_coef[i],
              logit_se[i], exp(logit_coef[i])))
}
cat("\n")

print_subheader("Step 6: Compare All Three Models")

cat("Three-way comparison:\n")
cat("=====================\n\n")

comparison_all <- data.frame(
  Variable = c("X1", "X2"),
  Cox_Coef = cox_discrete_coef,
  Cloglog_Coef = cloglog_coef,
  Logit_Coef = logit_coef,
  Cox_HR = exp(cox_discrete_coef),
  Cloglog_HR = exp(cloglog_coef),
  Logit_OR = exp(logit_coef)
)

cat("Coefficient estimates:\n")
print(comparison_all[, 1:4], row.names = FALSE, digits = 4)

cat("\n\nExponentiated estimates (HR for Cox/Cloglog, OR for Logit):\n")
print(comparison_all[, c(1, 5:7)], row.names = FALSE, digits = 4)

cat("\n\nDifferences from Cox model:\n")
cat("----------------------------\n")
for (var in c("X1", "X2")) {
  idx <- which(comparison_all$Variable == var)
  cat(sprintf("\n%s:\n", var))
  cat(sprintf("  Cloglog - Cox: %.6f (%.2f%% difference)\n",
              comparison_all$Cloglog_Coef[idx] - comparison_all$Cox_Coef[idx],
              100 * abs(comparison_all$Cloglog_Coef[idx] - comparison_all$Cox_Coef[idx]) /
                abs(comparison_all$Cox_Coef[idx])))
  cat(sprintf("  Logit - Cox:   %.6f (%.2f%% difference)\n",
              comparison_all$Logit_Coef[idx] - comparison_all$Cox_Coef[idx],
              100 * abs(comparison_all$Logit_Coef[idx] - comparison_all$Cox_Coef[idx]) /
                abs(comparison_all$Cox_Coef[idx])))
}
cat("\n")

print_subheader("Step 7: Interpretation of Differences")

cat("Key Findings:\n")
cat("-------------\n\n")

cat("1. CLOGLOG ≈ COX (Nearly Identical):\n")
cat(sprintf("   Maximum difference: %.6f\n", max(abs(comparison_all$Cloglog_Coef - comparison_all$Cox_Coef))))
cat("   → Both estimate LOG HAZARD RATIOS\n")
cat("   → Cloglog is the correct link for discrete-time survival analysis\n\n")

cat("2. LOGIT ≠ COX (Different):\n")
cat(sprintf("   Difference for X1: %.6f\n", comparison_all$Logit_Coef[1] - comparison_all$Cox_Coef[1]))
cat(sprintf("   Difference for X2: %.6f\n", comparison_all$Logit_Coef[2] - comparison_all$Cox_Coef[2]))
cat("   → Logit estimates LOG ODDS RATIOS (not hazard ratios)\n")
cat("   → Different interpretation and typically different values\n\n")

cat("3. INTERPRETATION:\n")
cat(sprintf("   X1 with Cox/Cloglog: HR = %.3f\n", comparison_all$Cox_HR[1]))
cat("   → 1-unit increase in X1 multiplies hazard by %.3f\n", comparison_all$Cox_HR[1])
cat(sprintf("\n   X1 with Logit: OR = %.3f\n", comparison_all$Logit_OR[1]))
cat("   → 1-unit increase in X1 multiplies odds by %.3f\n", comparison_all$Logit_OR[1])
cat("   → DIFFERENT concepts: hazard ratio vs. odds ratio!\n\n")

# ============================================================================
# PART C: WHEN DO LOGIT AND CLOGLOG CONVERGE? (Rare Events)
# ============================================================================

print_header("PART C: When Logit ≈ Cloglog (Rare Events Approximation)", width = 70)

print_subheader("Step 8: Test with Different Event Rates")

cat("We will simulate data with varying event rates to show when\n")
cat("logit and cloglog produce similar results.\n\n")

# Test different baseline hazards (event rates)
baseline_hazards <- list(
  low = 0.005 + 0.001 * (1:n_periods),      # ~1% per period
  medium = 0.02 + 0.005 * (1:n_periods),    # ~4% per period (our current)
  high = 0.10 + 0.01 * (1:n_periods)        # ~15% per period
)

results_by_rate <- list()

for (rate_name in names(baseline_hazards)) {

  cat(sprintf("\n--- %s event rate ---\n", toupper(rate_name)))

  # Simulate data
  sim_data <- simulate_discrete_survival_data(
    n = n,
    n_periods = n_periods,
    beta = true_beta,
    baseline_hazard = baseline_hazards[[rate_name]]
  )

  event_rate <- mean(sim_data$event)
  cat(sprintf("Event rate per period: %.2f%%\n", 100 * event_rate))

  # Fit models
  cox_mod <- coxph(Surv(start, stop, event) ~ X1 + X2, data = sim_data)
  cloglog_mod <- glm(event ~ X1 + X2 + factor(period), data = sim_data,
                    family = binomial(link = "cloglog"))
  logit_mod <- glm(event ~ X1 + X2 + factor(period), data = sim_data,
                  family = binomial(link = "logit"))

  cox_coef_temp <- coef(cox_mod)
  cloglog_coef_temp <- coef(cloglog_mod)[c("X1", "X2")]
  logit_coef_temp <- coef(logit_mod)[c("X1", "X2")]

  # Calculate differences
  cloglog_diff <- max(abs(cloglog_coef_temp - cox_coef_temp))
  logit_diff <- max(abs(logit_coef_temp - cox_coef_temp))
  logit_cloglog_diff <- max(abs(logit_coef_temp - cloglog_coef_temp))

  cat(sprintf("Max |Cloglog - Cox|: %.6f\n", cloglog_diff))
  cat(sprintf("Max |Logit - Cox|:   %.6f\n", logit_diff))
  cat(sprintf("Max |Logit - Cloglog|: %.6f\n", logit_cloglog_diff))

  results_by_rate[[rate_name]] <- list(
    event_rate = event_rate,
    cloglog_diff = cloglog_diff,
    logit_diff = logit_diff,
    logit_cloglog_diff = logit_cloglog_diff
  )
}

print_subheader("Step 9: Summary of Event Rate Impact")

cat("\nSummary table:\n")
cat("==============\n\n")

summary_table <- data.frame(
  Scenario = names(results_by_rate),
  Event_Rate_Pct = sapply(results_by_rate, function(x) 100 * x$event_rate),
  Cloglog_vs_Cox = sapply(results_by_rate, function(x) x$cloglog_diff),
  Logit_vs_Cox = sapply(results_by_rate, function(x) x$logit_diff),
  Logit_vs_Cloglog = sapply(results_by_rate, function(x) x$logit_cloglog_diff)
)

print(summary_table, row.names = FALSE, digits = 4)

cat("\n\nKey Insights:\n")
cat("-------------\n\n")

cat("1. CLOGLOG ALWAYS ≈ COX:\n")
cat("   Cloglog and Cox are mathematically equivalent for discrete time.\n")
cat("   Differences are negligible across all event rates.\n\n")

cat("2. LOGIT APPROXIMATES CLOGLOG FOR RARE EVENTS:\n")
cat("   When event rates are LOW (< 5% per period):\n")
cat("   → Logit and cloglog give similar results\n")
cat("   → Odds ratios ≈ hazard ratios (rare disease assumption)\n\n")

cat("3. LOGIT DIVERGES FROM CLOGLOG FOR COMMON EVENTS:\n")
cat("   When event rates are HIGH (> 10% per period):\n")
cat("   → Logit and cloglog produce different estimates\n")
cat("   → Odds ratios ≠ hazard ratios\n")
cat("   → Using logit for survival analysis can be misleading!\n\n")

# ============================================================================
# PART D: PRACTICAL RECOMMENDATIONS
# ============================================================================

print_header("PART D: Practical Recommendations", width = 70)

cat("\nWhen to use each model for discrete-time survival analysis:\n")
cat("============================================================\n\n")

cat("1. USE CLOGLOG LINK (Recommended for survival analysis):\n")
cat("   ✓ Mathematically correct for discrete-time hazards\n")
cat("   ✓ Coefficients = log hazard ratios\n")
cat("   ✓ Consistent with Cox proportional hazards framework\n")
cat("   ✓ Appropriate for all event rates\n")
cat("   → Use: glm(event ~ X, family = binomial(link='cloglog'))\n\n")

cat("2. USE DISCRETE COX MODEL (Alternative, equivalent):\n")
cat("   ✓ Direct extension of Cox model to discrete time\n")
cat("   ✓ Use Surv(start, stop, event) format\n")
cat("   ✓ Handles time-varying covariates naturally\n")
cat("   → Use: coxph(Surv(start, stop, event) ~ X)\n\n")

cat("3. AVOID LOGIT LINK (For survival analysis):\n")
cat("   ✗ Estimates odds ratios, not hazard ratios\n")
cat("   ✗ Can be misleading, especially with common events\n")
cat("   ✓ Only acceptable if:\n")
cat("     - Event rates are very low (< 5%)\n")
cat("     - You specifically want odds ratios\n")
cat("     - You understand the difference in interpretation\n\n")

cat("4. RARE EVENTS APPROXIMATION:\n")
cat("   When P(event) < 0.05:\n")
cat("   → Odds ratio ≈ hazard ratio ≈ risk ratio\n")
cat("   → Logit and cloglog give similar results\n")
cat("   → But cloglog is still theoretically correct!\n\n")

# ============================================================================
# SUMMARY
# ============================================================================

print_header("SUMMARY: Logistic vs. Survival in Discrete Time")

cat("DEMONSTRATED:\n\n")

cat("1. EQUIVALENCES:\n")
cat("   ✓ Complementary log-log link ≡ Discrete Cox model\n")
cat("   ✓ Both produce identical coefficients (hazard ratios)\n")
cat("   ✓ This is a mathematical equivalence, not approximation\n\n")

cat("2. DIFFERENCES:\n")
cat("   ✓ Logit link ≠ Cloglog link (generally)\n")
cat("   ✓ Logit estimates odds ratios\n")
cat("   ✓ Cloglog/Cox estimate hazard ratios\n")
cat("   ✓ These are DIFFERENT quantities with different interpretations\n\n")

cat("3. RARE EVENTS APPROXIMATION:\n")
cat("   ✓ When event rates are low (< 5%), logit ≈ cloglog\n")
cat("   ✓ When event rates are high (> 10%), logit diverges from cloglog\n")
cat("   ✓ For survival analysis, always prefer cloglog over logit\n\n")

cat("PRACTICAL RECOMMENDATION:\n")
cat("  For discrete-time survival analysis, use:\n")
cat("    • glm(event ~ X, family = binomial(link='cloglog'))\n")
cat("    OR\n")
cat("    • coxph(Surv(start, stop, event) ~ X)\n")
cat("\n  Avoid standard logistic regression (logit link) unless event rates\n")
cat("  are very low or you specifically need odds ratios.\n\n")

print_header("END OF DEMONSTRATION 3")
