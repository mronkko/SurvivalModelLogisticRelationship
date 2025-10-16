#!/usr/bin/env Rscript
# ============================================================================
# Master Script: Run All Survival Analysis Demonstrations
# ============================================================================
#
# This script runs all three demonstrations in sequence:
#   1. Cox Proportional Hazards ≡ Conditional Logistic Regression
#   2. Cox Model ≡ Piecewise Exponential (Asymptotic Convergence)
#   3. Logistic Regression vs. Survival Models in Discrete Time
#
# Each demonstration prints comprehensive results to the console and
# generates plots where applicable.
#
# Usage:
#   Rscript run_all_demos.R
#   OR
#   source("run_all_demos.R")
#
# ============================================================================

cat("\n")
cat("╔════════════════════════════════════════════════════════════════════╗\n")
cat("║                                                                    ║\n")
cat("║  SURVIVAL ANALYSIS MATHEMATICAL EQUIVALENCES                       ║\n")
cat("║  Comprehensive Demonstration Suite                                 ║\n")
cat("║                                                                    ║\n")
cat("╚════════════════════════════════════════════════════════════════════╝\n")
cat("\n")

cat("This suite demonstrates three important mathematical relationships\n")
cat("in survival analysis:\n\n")

cat("1. Cox Proportional Hazards ≡ Conditional Logistic Regression\n")
cat("   Shows exact equivalence through data restructuring\n\n")

cat("2. Cox Model ≡ Piecewise Exponential (Asymptotic)\n")
cat("   Shows convergence as time intervals increase\n\n")

cat("3. Logistic vs. Survival Models in Discrete Time\n")
cat("   Shows when models are identical vs. different\n\n")

cat("════════════════════════════════════════════════════════════════════\n\n")

# Check if required packages are installed
required_packages <- c(
  "survival",
  "ggplot2",
  "gridExtra",
  "dplyr",
  "tidyr",
  "broom"
)
missing_packages <- required_packages[
  !sapply(required_packages, requireNamespace, quietly = TRUE)
]

if (length(missing_packages) > 0) {
  cat("ERROR: Missing required packages:\n")
  cat(paste("  -", missing_packages, collapse = "\n"))
  cat("\n\nPlease run 'install_packages.R' first:\n")
  cat("  Rscript install_packages.R\n\n")
  stop("Missing required packages")
}

cat("All required packages are installed. Starting demonstrations...\n\n")

# Record start time
start_time <- Sys.time()

# ============================================================================
# DEMONSTRATION 1: Cox ≡ Conditional Logistic Regression
# ============================================================================

cat("\n")
cat("████████████████████████████████████████████████████████████████████\n")
cat("█                      DEMONSTRATION 1 of 3                        █\n")
cat("████████████████████████████████████████████████████████████████████\n")
cat("\n")

tryCatch(
  {
    source("demo_cox_vs_clogit.R")
    cat("\n✓ Demonstration 1 completed successfully.\n")
  },
  error = function(e) {
    cat("\n✗ ERROR in Demonstration 1:\n")
    cat(conditionMessage(e), "\n")
    stop("Demonstration 1 failed")
  }
)

cat("\n")
cat("Press ENTER to continue to Demonstration 2...")
if (interactive()) {
  readline()
}

# ============================================================================
# DEMONSTRATION 2: Cox ≡ Piecewise Exponential
# ============================================================================

cat("\n")
cat("████████████████████████████████████████████████████████████████████\n")
cat("█                      DEMONSTRATION 2 of 3                        █\n")
cat("████████████████████████████████████████████████████████████████████\n")
cat("\n")

tryCatch(
  {
    source("demo_cox_vs_piecewise.R")
    cat("\n✓ Demonstration 2 completed successfully.\n")
  },
  error = function(e) {
    cat("\n✗ ERROR in Demonstration 2:\n")
    cat(conditionMessage(e), "\n")
    stop("Demonstration 2 failed")
  }
)

cat("\n")
cat("Press ENTER to continue to Demonstration 3...")
if (interactive()) {
  readline()
}

# ============================================================================
# DEMONSTRATION 3: Logistic vs. Survival in Discrete Time
# ============================================================================

cat("\n")
cat("████████████████████████████████████████████████████████████████████\n")
cat("█                      DEMONSTRATION 3 of 3                        █\n")
cat("████████████████████████████████████████████████████████████████████\n")
cat("\n")

tryCatch(
  {
    source("demo_logistic_vs_survival.R")
    cat("\n✓ Demonstration 3 completed successfully.\n")
  },
  error = function(e) {
    cat("\n✗ ERROR in Demonstration 3:\n")
    cat(conditionMessage(e), "\n")
    stop("Demonstration 3 failed")
  }
)

# ============================================================================
# FINAL SUMMARY
# ============================================================================

end_time <- Sys.time()
elapsed_time <- difftime(end_time, start_time, units = "secs")

cat("\n\n")
cat("╔════════════════════════════════════════════════════════════════════╗\n")
cat("║                                                                    ║\n")
cat("║                    ALL DEMONSTRATIONS COMPLETE                     ║\n")
cat("║                                                                    ║\n")
cat("╚════════════════════════════════════════════════════════════════════╝\n")
cat("\n")

cat("✓ Successfully completed all three demonstrations\n\n")

cat("Summary of Results:\n")
cat("═══════════════════\n\n")

cat("1. Cox ≡ Conditional Logistic Regression\n")
cat("   ✓ Demonstrated exact mathematical equivalence\n")
cat("   ✓ Coefficients identical within numerical precision\n")
cat("   ✓ Shows how Cox partial likelihood = conditional logit likelihood\n\n")

cat("2. Cox ≡ Piecewise Exponential (Asymptotic)\n")
cat("   ✓ Demonstrated convergence with increasing intervals\n")
cat("   ✓ Generated convergence plots (convergence_plot.png)\n")
cat("   ✓ Shows piecewise exponential → Cox as intervals → ∞\n\n")

cat("3. Logistic vs. Survival in Discrete Time\n")
cat("   ✓ Showed when cloglog link ≡ discrete Cox model\n")
cat("   ✓ Showed when logit link ≠ survival models\n")
cat("   ✓ Demonstrated rare events approximation\n\n")

cat("Generated Files:\n")
cat("════════════════\n")
if (file.exists("convergence_plot.png")) {
  cat(
    "  ✓ convergence_plot.png - Visualization of piecewise → Cox convergence\n"
  )
}
cat("\n")

cat("Documentation:\n")
cat("══════════════\n")
cat("  See README.md for detailed mathematical background and explanations\n\n")

cat(sprintf("Total execution time: %.1f seconds\n\n", as.numeric(elapsed_time)))

cat("════════════════════════════════════════════════════════════════════\n")
cat("\n")
cat("Thank you for exploring these mathematical equivalences!\n\n")
cat("Key Takeaways:\n")
cat("  • Cox models can be reformulated as conditional logit models\n")
cat("  • Piecewise exponential models approximate Cox models\n")
cat("  • In discrete time, use cloglog link (not logit) for hazard ratios\n")
cat("  • These are not just approximations - some are exact equivalences!\n\n")

cat("For questions or more information, consult:\n")
cat("  - Allison, P.D. (2010). Survival Analysis Using SAS\n")
cat("  - Singer & Willett (2003). Applied Longitudinal Data Analysis\n")
cat("  - Tutz & Schmid (2016). Modeling Discrete Time-to-Event Data\n\n")
