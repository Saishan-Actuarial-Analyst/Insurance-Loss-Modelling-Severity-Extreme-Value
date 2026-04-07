# Methodology: Claims Distribution Fitting & Extreme Value Analysis

## Overview

This document outlines the statistical framework used to model insurance claim severity and quantify tail risk exposure. The analysis focuses on distribution fitting, parameter estimation, and extreme value modelling to support applications in pricing, reserving, and capital assessment.

The methodology combines classical actuarial techniques with modern statistical approaches to ensure robust modelling of both central claim behaviour and extreme loss events. Emphasis is placed on model selection, goodness-of-fit validation, and tail adequacy, which are critical in accurately capturing risk in insurance portfolios.

---

## Part A: Claims Severity Distribution Fitting

### Dataset
- **n = 1,743** general insurance claims
- Right-skewed, heavy-tailed distribution — typical of property/liability severity

### Distributions Fitted
Three parametric families were compared:

| Distribution | Parameters | MLE Method |
|---|---|---|
| Weibull | shape α, scale β | `fitdistr()` and `nlm()` |
| Gamma | shape α, rate λ | `fitdistr()` and `nlm()` |
| Lognormal | meanlog μ, sdlog σ | `fitdistr()` |

### MLE Methods Compared

**`fitdistr()` (MASS package)**
Uses Nelder-Mead optimisation internally. Returns estimates, standard errors, and the variance-covariance matrix directly. 95% CIs obtained via `confint()`.

**`nlm()` (base R)**
Direct numerical minimisation of the negative log-likelihood. Starting values supplied via method of moments. Fisher information matrix extracted from the Hessian at convergence:

$$\widehat{\text{Cov}}(\hat{\boldsymbol{\theta}}) = \left[-\frac{\partial^2 \ell}{\partial \boldsymbol{\theta}^2}\right]^{-1} = \mathbf{H}^{-1}$$

The `nlm()` results are compared to `fitdistr()` — estimates are near-identical; `nlm()` shows slightly higher variance due to sensitivity to starting values.

### Goodness-of-Fit Diagnostics

**Q-Q Plot**: Theoretical quantiles (from the fitted model) vs empirical quantiles. Deviations from the 45° line indicate poor fit in the tails.

**P-P Plot**: Fitted cumulative probabilities vs empirical cumulative probabilities. Sensitive to fit in the body of the distribution.

### Key Results

| Distribution | Shape/Mean | Rate/SD | Log-Lik |
|---|---|---|---|
| Weibull | α = 1.694 | β = 2834 | — |
| **Gamma** | **α = 2.512** | **λ = 0.00100** | **Best** |
| Lognormal | μ = 7.613 | σ = 0.706 | Worst |

**Conclusion**: The Gamma distribution provides the best fit — most stable QQ/PP plots, smallest estimator variances. Lognormal shows the largest deviations in the tails.

### Fitted Statistics vs Empirical

| Statistic | Fitted Gamma | Empirical |
|---|---|---|
| P(2000 < X < 4000) | ~0.449 | empirical count / n |
| P(X > 5000) | ~0.089 | empirical count / n |
| 5th percentile | ~580 | quantile(data, 0.05) |
| 50th percentile | ~2183 | quantile(data, 0.50) |
| 95th percentile | ~7420 | quantile(data, 0.95) |

---

## Part B: Extreme Rainfall – GEV/Gumbel & GPD/Exponential

### Dataset
- Daily rainfall accumulations from south-west England, **1914–1962** (n ≈ 17,532 observations)
- Source: `ismev` package context

### Methodology: Block Maxima (GEV / Gumbel)

The **Generalised Extreme Value (GEV)** distribution is fitted to annual and monthly maxima:

$$F(z) = \exp\left\{-\left[1 + \xi\left(\frac{z - \mu}{\sigma}\right)\right]^{-1/\xi}\right\}$$

**Gumbel test**: A Wald-type CI test at 5% significance for H₀: ξ = 0. If 0 ∈ CI(ξ), the Gumbel (ξ = 0) is fitted as the more parsimonious model.

**Annual maxima result**: CI = (-0.106, 0.320) → **Gumbel fitted** (μ = 41.35, σ = 10.14)

**Monthly maxima result**: CI = (-0.051, 0.047) → **Gumbel fitted** (μ = 17.51, σ = 9.30)

### Return Levels (Gumbel)

$$r_T = \mu - \sigma \log\left(-\log\left(1 - \frac{1}{T}\right)\right)$$

| Return Period | Annual (mm) | Monthly (mm) |
|---|---|---|
| 10-year | 64.18 | 62.01 |
| 20-year | 71.48 | 68.48 |
| 50-year | 80.93 | 77.02 |
| 100-year | 88.02 | 83.47 |

### Methodology: Peaks-Over-Threshold (GPD / Exponential)

The **Generalised Pareto Distribution (GPD)** models excesses over the 97.5th percentile threshold u = 21.6 mm:

$$H(y) = 1 - \left(1 + \frac{\xi y}{\sigma}\right)^{-1/\xi}, \quad y > 0$$

**GPD fit**: σ = 7.74, ξ = 0.085; 435 exceedances

**Exponential test**: CI for ξ = (-0.011, 0.181) → **Exponential fitted** (ξ = 0 special case)

**20-year return level:**
- GPD: 72.17 mm
- Exponential: 65.61 mm

---

## Actuarial Applications & Risk Implications: 

- **MLE via `fitdistr` vs `nlm`**: Demonstrates equivalence and robustness of both methods — critical for professional credibility in pricing and reserving.
- **GEV/GPD duality**: Block maxima vs POT are the two fundamental paradigms in extreme value theory. Both were applied and compared.
- **Return levels**: Directly inform catastrophe risk pricing, reinsurance attachment points, and capital modelling under Solvency II / SAM frameworks.
