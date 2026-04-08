# Actuarial Risk Modelling Project | Loss Distribution & Tail Risk Analysis

> **Insurance Risk Modelling: Claims Distribution Fitting & Extreme Value Analysis**
> Author: Saishan Naick

## What This Repo Demonstrates

This project develops a structured actuarial risk modelling framework
for insurance claim severity and tail risk analysis, combining
distribution fitting with extreme value theory to support pricing,
reserving, and capital modelling decisions.

Two core modelling components are implemented:

1.  **Claims Severity Modelling**

Fits Weibull, Gamma, and Lognormal distributions to 1,743 insurance
claims using maximum likelihood estimation, supported by rigorous
goodness-of-fit diagnostics and fitted vs empirical validation.

-   Enables statistically robust severity modelling for pricing and
    reserve adequacy.

2.  **Extreme Value Analysis (Rainfall Data)**

Applies GEV (block maxima) and GPD (peaks-over-threshold) frameworks to
48 years of daily rainfall data, with return level estimation at 10-,
20-, 50-, and 100-year horizons.

-   Quantifies tail risk exposure for catastrophe modelling, reinsurance
    structuring, and capital assessment.

The framework integrates MLE, model validation, and tail estimation
techniques to produce decision-relevant insights aligned with non-life
insurance applications.

------------------------------------------------------------------------

## Repository Structure

```         
Insurance-Loss-Modelling-Severity-Extreme-Value/
├── 01_claims_distribution_fitting.R    # Full MLE pipeline: Weibull, Gamma, Lognormal
├── METHODOLOGY.md                      # Detailed statistical methodology notes
├── Claims_data.csv                     # 1,743 insurance claim severities
├── Rainfall_data.csv                   # Daily rainfall, SW England 1914–1962
└── README.md
```

------------------------------------------------------------------------

## Key Techniques

| Technique | Tool | Output |
|------------------------|------------------------|------------------------|
| MLE via `fitdistr()` | `MASS` package | Parameter estimates, SEs, CIs, vcov |
| MLE via `nlm()` | Base R | Fisher information matrix, numerical Hessian |
| Q-Q and P-P plots | Base R | Distributional goodness-of-fit diagnostics |
| GEV / Gumbel fitting | `ismev` | Annual & monthly maxima, diagnostic plots |
| GPD / Exponential fitting | `ismev`, `MASS` | Threshold exceedances, 20-year return level |
| Hypothesis testing (ξ = 0) | Wald CI | Model selection: GEV → Gumbel, GPD → Exponential |

------------------------------------------------------------------------

## Key Findings

### Claims Severity

-   **Gamma distribution selected** (shape = 2.51, rate = 0.00100) —
    best QQ/PP fit and smallest estimator variances among Weibull,
    Gamma, and Lognormal
-   `fitdistr()` and `nlm()` yield near-identical MLEs; `nlm()`
    covariance extracted from the numerical Hessian confirms asymptotic
    equivalence
-   P(claim \> 5,000) ≈ 8.9%; median claim ≈ R2,183

### Extreme Rainfall

-   Annual maxima: **Gumbel adequate** (ξ = 0.107, CI includes 0);
    100-year return level = **88.0 mm**
-   Monthly maxima: **Gumbel adequate** (ξ ≈ -0.002); 100-year
    equivalent = **83.5 mm**
-   GPD fit: σ = 7.74, ξ = 0.085; Exponential also adequate (20-year RL
    = **65.6 mm**)

------------------------------------------------------------------------

## How to Run

``` r
# Install required packages
install.packages(c("MASS", "fitdistrplus", "ismev"))

# Source the main script (ensure data files are in working directory)
source("01_claims_distribution_fitting.R")
```

------------------------------------------------------------------------

## Actuarial Applications & Risk Implications

These techniques are foundational to: 
-**Non-life pricing**: Fitting severity distributions for pure premium calculation 
-**Reinsurance**: Excess-of-loss layer pricing using tail probabilities
-**Catastrophe risk modelling**: Return-level estimation for storm/flood exposure
-**Capital modelling**: Calibrating loss distributions for Solvency II/SAM internal models
