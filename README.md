# Survival Analysis Mathematical Equivalences

Comprehensive demonstrations of three important mathematical relationships in survival analysis, implemented in R with detailed explanations and console output.

## Overview

This project demonstrates:

1. **Cox Proportional Hazards ≡ Conditional Logistic Regression** (Exact equivalence)
2. **Cox Model ≡ Piecewise Exponential** (Asymptotic convergence)
3. **Logistic vs. Survival Models in Discrete Time** (When identical vs. different)

All demonstrations print detailed results to the console and include mathematical explanations, numerical validations, and practical interpretations.

## Table of Contents

- [Installation](#installation)
- [Quick Start](#quick-start)
- [Demonstrations](#demonstrations)
  - [Demo 1: Cox ≡ Conditional Logistic](#demo-1-cox--conditional-logistic)
  - [Demo 2: Cox ≡ Piecewise Exponential](#demo-2-cox--piecewise-exponential)
  - [Demo 3: Logistic vs. Survival](#demo-3-logistic-vs-survival)
- [Mathematical Background](#mathematical-background)
- [Files](#files)
- [Requirements](#requirements)
- [References](#references)

## Installation

1. Clone or download this repository
2. Install required R packages:

```bash
Rscript install_packages.R
```

Required packages:
- `survival` - Cox models, conditional logit, survSplit
- `ggplot2` - Visualization
- `gridExtra` - Multi-panel plots
- `dplyr` - Data manipulation
- `tidyr` - Data reshaping
- `broom` - Tidy model output

## Quick Start

Run all three demonstrations in sequence:

```bash
Rscript run_all_demos.R
```

Or run individual demonstrations:

```bash
Rscript demo_cox_vs_clogit.R
Rscript demo_cox_vs_piecewise.R
Rscript demo_logistic_vs_survival.R
```

All results are printed to console with clear formatting and explanations.

## Demonstrations

### Demo 1: Cox ≡ Conditional Logistic

**File:** `demo_cox_vs_clogit.R`

**What it demonstrates:**

Shows that Cox proportional hazards models are mathematically **identical** to conditional logistic regression when data is restructured appropriately.

**Mathematical equivalence:**

The Cox partial likelihood at each event time t_j is:

```
P(individual i has event | one event at t_j) = exp(β'X_i) / Σ_{l∈R(t_j)} exp(β'X_l)
```

This is **IDENTICAL** to the conditional logit likelihood:

```
P(choose i | choice set R) = exp(β'X_i) / Σ_{l∈R} exp(β'X_l)
```

**Data transformation:**

- Each event time becomes a "stratum" or "choice occasion"
- Risk set at that time = choice set
- Person who had event = "chosen" (dependent variable = 1)
- Others still at risk = "not chosen" (dependent variable = 0)

**Example:**

Original survival data with 4 subjects, 3 events at times 5, 8, 12:
- Event at t=5: Subject 1 (X=0) dies, risk set = {1,2,3,4}
- Event at t=8: Subject 2 (X=1) dies, risk set = {2,3,4}
- Event at t=12: Subject 4 (X=1) dies, risk set = {3,4}

Becomes conditional logit data:
- Stratum 1: 4 rows (subjects 1,2,3,4), chosen=(1,0,0,0)
- Stratum 2: 3 rows (subjects 2,3,4), chosen=(1,0,0)
- Stratum 3: 2 rows (subjects 3,4), chosen=(0,1)

**Key findings:**

- ✓ Coefficient estimates are **identical** (within numerical precision < 1e-6)
- ✓ Standard errors are **identical**
- ✓ Log-likelihoods are **identical**
- ✓ This is a mathematical equivalence, not an approximation

**R implementation:**

```r
# Cox model
cox_model <- coxph(Surv(time, status) ~ X1 + X2, data = data)

# Transform to conditional logit format
clogit_data <- cox_to_clogit_format(data)

# Conditional logit model
clogit_model <- clogit(chosen ~ X1 + X2 + strata(stratum), data = clogit_data)

# Results are identical!
```

### Demo 2: Cox ≡ Piecewise Exponential

**File:** `demo_cox_vs_piecewise.R`

**What it demonstrates:**

Shows that piecewise exponential models **converge** to Cox proportional hazards models as the number of time intervals increases (intervals become finer).

**Mathematical relationship:**

- **Cox model:** h(t|X) = h₀(t) × exp(β'X) with h₀(t) unspecified (fully flexible)
- **Piecewise exponential:** h(t|X) = λⱼ × exp(β'X) for t ∈ [t_{j-1}, t_j)
  - λⱼ is constant baseline hazard in interval j
  - Step function approximation of h₀(t)

**Key result:**

As the number of intervals J → ∞ (intervals become infinitesimally small):
- The step function λⱼ → continuous function h₀(t)
- Piecewise exponential → Cox model
- β estimates converge to Cox β

**Implementation approach:**

1. Split time into intervals using `survival::survSplit()`
2. Fit Poisson regression: `glm(status ~ X + factor(interval), family=poisson, offset=log(exposure))`
3. Time interval indicators act as time-varying baseline hazard
4. Show convergence with increasing intervals: 5, 10, 20, 50, 100

**Key findings:**

- ✓ β estimates converge to Cox estimates as intervals increase
- ✓ With 100 intervals: maximum difference < 0.01
- ✓ Convergence visualized in plots (saved as `convergence_plot.png`)
- ✓ Standard errors also converge
- ✓ This is an **asymptotic** equivalence (not exact for finite intervals)

**R implementation:**

```r
# Cox model (reference)
cox_model <- coxph(Surv(time, status) ~ X1 + X2, data = data)

# Piecewise exponential with 100 intervals
cutpoints <- seq(0, max_time, length.out = 101)
split_data <- survSplit(Surv(time, status) ~ ., data = data, cut = cutpoints)
split_data$exposure <- split_data$time - split_data$tstart

poisson_model <- glm(status ~ X1 + X2 + factor(interval),
                    data = split_data,
                    family = poisson(link = "log"),
                    offset = log(exposure))

# Coefficients converge to Cox estimates!
```

**Practical implications:**

- Piecewise exponential is a parametric approximation to Cox
- Cox is semi-parametric (β parametric, h₀(t) non-parametric)
- Piecewise is fully parametric but flexible
- Trade-off: precision vs. interpretability

### Demo 3: Logistic vs. Survival

**File:** `demo_logistic_vs_survival.R`

**What it demonstrates:**

Shows when logistic regression and survival models produce **IDENTICAL** vs. **DIFFERENT** coefficients in discrete-time settings, and explains the rare events approximation.

**Three key relationships:**

#### 1. Complementary Log-Log (cloglog) ≡ Discrete Cox Model

**IDENTICAL** - This is an exact equivalence.

```r
# These produce IDENTICAL coefficients:
cox_discrete <- coxph(Surv(start, stop, event) ~ X1 + X2, data = person_period_data)
cloglog_model <- glm(event ~ X1 + X2 + factor(period),
                     data = person_period_data,
                     family = binomial(link = "cloglog"))
```

**Why:** Discrete hazard function is:
```
h(t|X) = 1 - exp(-λ(t) × exp(β'X))
```

Complementary log-log link is:
```
P(event|X) = 1 - exp(-exp(α + β'X))
```

These are **identical** when α = log(λ(t)).

Both coefficients represent **log hazard ratios**.

#### 2. Logit Link ≠ Cloglog Link (Generally)

**DIFFERENT** - These are distinct models.

```r
# These produce DIFFERENT coefficients:
cloglog_model <- glm(event ~ X1 + X2 + factor(period),
                     data = person_period_data,
                     family = binomial(link = "cloglog"))  # Hazard ratios

logit_model <- glm(event ~ X1 + X2 + factor(period),
                   data = person_period_data,
                   family = binomial(link = "logit"))      # Odds ratios
```

**Why:**
- **Cloglog:** Models hazards, coefficients = log hazard ratios
- **Logit:** Models odds, coefficients = log odds ratios
- Hazard ratios ≠ odds ratios (different concepts!)

#### 3. When Logit ≈ Cloglog (Rare Events Approximation)

When event probabilities are **LOW** (rare events):
- Logit and cloglog give **similar** results
- Odds ratios ≈ hazard ratios ≈ risk ratios

The demonstration tests three scenarios:
- **Low event rate (~1% per period):** Logit ≈ cloglog (differences < 0.01)
- **Medium event rate (~4% per period):** Logit starts diverging from cloglog
- **High event rate (~15% per period):** Logit ≠ cloglog (substantial differences)

**Key findings:**

- ✓ Cloglog **always** equals discrete Cox (exact equivalence)
- ✓ Logit differs from cloglog/Cox (different interpretations)
- ✓ For rare events (< 5%), logit ≈ cloglog
- ✓ For common events (> 10%), logit diverges significantly

**Practical recommendations:**

For discrete-time survival analysis, use:

✅ **RECOMMENDED:**
```r
glm(event ~ X, family = binomial(link = "cloglog"))
# OR
coxph(Surv(start, stop, event) ~ X)
```

❌ **AVOID (for survival analysis):**
```r
glm(event ~ X, family = binomial(link = "logit"))  # Unless event rates < 5%
```

**Why:** Cloglog is mathematically correct for discrete-time hazards and gives hazard ratios. Logit gives odds ratios, which are different quantities.

## Mathematical Background

### Survival Function and Hazard

**Survival function:** S(t) = P(T > t)

**Hazard function:** h(t) = lim_{Δt→0} P(t ≤ T < t+Δt | T ≥ t) / Δt

**Relationship:** S(t) = exp(-∫₀ᵗ h(u)du)

### Cox Proportional Hazards Model

**Continuous time:**
```
h(t|X) = h₀(t) × exp(β'X)
```

**Partial likelihood:** (avoids specifying h₀(t))
```
L(β) = Π_j [exp(β'X_i) / Σ_{l∈R(t_j)} exp(β'X_l)]
```

where R(t_j) is the risk set at event time t_j.

### Conditional Logit Model

**Choice probability:**
```
P(choose i | choice set R) = exp(β'X_i) / Σ_{l∈R} exp(β'X_l)
```

**Likelihood:**
```
L(β) = Π_c [exp(β'X_i) / Σ_{l∈R_c} exp(β'X_l)]
```

where c indexes choice occasions (strata).

**Key insight:** Cox partial likelihood = Conditional logit likelihood when choice occasions = event times and choice sets = risk sets.

### Piecewise Exponential Model

**Hazard in interval j:**
```
h(t|X) = λⱼ × exp(β'X)  for t ∈ [t_{j-1}, t_j)
```

**As Poisson regression:**
- Split data by time intervals
- Outcome: event indicator
- Offset: log(exposure time in interval)
- Covariates: X + interval indicators

**Convergence:** As J → ∞, piecewise exponential → Cox model

### Discrete-Time Survival

**Discrete hazard:**
```
h_t = P(T = t | T ≥ t)
```

**Complementary log-log link:**
```
log(-log(1 - h_t)) = α_t + β'X
```

Equivalently:
```
h_t = 1 - exp(-exp(α_t + β'X))
```

This arises naturally from grouping continuous-time Cox model into intervals.

**Logit link:**
```
log(h_t / (1 - h_t)) = α_t + β'X
```

This models odds, not hazards. Only approximately equals cloglog when h_t is small.

### Rare Events Approximation

When P(event) << 1:
- Odds ratio ≈ risk ratio ≈ hazard ratio
- logit link ≈ cloglog link ≈ log link
- All three models give similar results

**Rule of thumb:** For P(event) < 0.05, approximation is reasonable.

## Files

| File | Description |
|------|-------------|
| `install_packages.R` | Install required R packages |
| `utils.R` | Utility functions for simulation, transformation, and plotting |
| `demo_cox_vs_clogit.R` | Demo 1: Cox ≡ Conditional Logistic |
| `demo_cox_vs_piecewise.R` | Demo 2: Cox ≡ Piecewise Exponential |
| `demo_logistic_vs_survival.R` | Demo 3: Logistic vs. Survival in Discrete Time |
| `run_all_demos.R` | Master script to run all demonstrations |
| `README.md` | This file |

**Generated files:**
- `convergence_plot.png` - Visualization from Demo 2 showing convergence

## Requirements

- **R version:** 3.5.0 or higher (tested on R 4.x)
- **Operating system:** Any (macOS, Linux, Windows)
- **RAM:** At least 2GB recommended
- **Packages:** See [Installation](#installation)

## Output

All demonstrations print comprehensive results to console including:

- Simulated data summaries
- Model coefficient tables
- Side-by-side comparisons
- Numerical validation (differences < 0.001 or < 1e-6)
- Statistical interpretations
- Practical recommendations

Example output structure:

```
=======================================================================
DEMONSTRATION 1: Cox PHM ≡ Conditional Logistic Regression
=======================================================================

--- Step 1: Simulate Survival Data ---
Sample size: 500
Events: 348 (69.6%)
...

--- Step 2: Fit Cox Model ---
Cox Model Estimates:
  X1: β = 0.498764, SE = 0.074123, HR = 1.647
  X2: β = -0.782341, SE = 0.110234, HR = 0.457
...

--- Step 5: Compare Cox and Conditional Logit Estimates ---
Maximum absolute coefficient difference: 2.34e-09
✓ EQUIVALENCE VERIFIED
```

## References

### Books

1. **Allison, P.D. (2010).** *Survival Analysis Using SAS: A Practical Guide* (2nd ed.). SAS Institute.
   - Chapter on discrete-time methods and conditional logit equivalence

2. **Singer, J.D., & Willett, J.B. (2003).** *Applied Longitudinal Data Analysis: Modeling Change and Event Occurrence*. Oxford University Press.
   - Excellent coverage of discrete-time survival analysis

3. **Tutz, G., & Schmid, M. (2016).** *Modeling Discrete Time-to-Event Data*. Springer.
   - Comprehensive treatment of discrete-time hazard models

4. **Therneau, T.M., & Grambsch, P.M. (2000).** *Modeling Survival Data: Extending the Cox Model*. Springer.
   - Authoritative reference on Cox models

### Papers

5. **Prentice, R.L., & Gloeckler, L.A. (1978).** Regression analysis of grouped survival data with application to breast cancer data. *Biometrics*, 34(1), 57-67.
   - Classic paper on discrete-time survival models

6. **Efron, B. (1977).** The efficiency of Cox's likelihood function for censored data. *Journal of the American Statistical Association*, 72(359), 557-565.
   - Mathematical foundations of Cox partial likelihood

### Online Resources

7. **UCLA Statistical Consulting:** https://stats.oarc.ucla.edu/r/dae/
   - Practical examples of discrete-time survival analysis in R

8. **R survival package documentation:** https://cran.r-project.org/web/packages/survival/
   - Official documentation for survival analysis in R

## Practical Applications

These equivalences are useful for:

1. **Understanding Cox models** through the lens of choice modeling
2. **Extending Cox models** with choice-specific covariates using conditional logit
3. **Estimating baseline hazards** explicitly using piecewise exponential
4. **Discrete-time survival analysis** with appropriate link functions
5. **Model diagnostics** using techniques from logistic regression
6. **Teaching** - multiple perspectives on same model
7. **Software flexibility** - implement survival models in different frameworks

## Common Pitfalls

1. ❌ Using logit link for survival analysis with common events (> 5%)
   - ✅ Use cloglog link instead

2. ❌ Interpreting odds ratios as hazard ratios
   - ✅ Understand the difference; they're only similar for rare events

3. ❌ Using too few intervals in piecewise exponential (< 10)
   - ✅ Use enough intervals to approximate continuous baseline hazard

4. ❌ Forgetting to include time indicators in discrete-time models
   - ✅ Always include factor(period) or equivalent

5. ❌ Comparing models with different link functions directly
   - ✅ Compare predicted probabilities or use consistent links

## Extensions

Ideas for extending these demonstrations:

- [ ] Time-varying covariates in Cox vs. conditional logit
- [ ] Competing risks models
- [ ] Frailty models (random effects)
- [ ] Stratified Cox models
- [ ] Bootstrap validation of equivalences
- [ ] Simulation studies varying sample size, censoring rates
- [ ] Comparison with other link functions (probit, log)
- [ ] Multinomial extensions (competing risks)

## License

This code is provided for educational purposes. Feel free to use, modify, and distribute with attribution.

## Contact

For questions, suggestions, or bug reports, please open an issue in the repository.

---

**Last updated:** October 2025

**Author:** Survival Analysis Demonstration Suite

**Version:** 1.0
