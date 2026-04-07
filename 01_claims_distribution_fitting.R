# =============================================================================
# Insurance Loss Modelling: Distribution Fitting & Extreme Value Theory
# Quantitative Risk Analysis | Severity Modelling | Tail Risk Estimation
# Author: Saishan Naick
# =============================================================================
# Covers:
#   Part A – Fitting Weibull, Gamma, Lognormal to claims severity data
#             via fitdistr() and nlm() (MLE); QQ/PP diagnostics
#   Part B – Fitting GEV/Gumbel (annual & monthly maxima) and GPD/Exponential
#             to extreme rainfall data; return level estimation
# =============================================================================

library(MASS)
library(fitdistrplus)
library(ismev)

# =============================================================================
# PART A: CLAIMS SEVERITY DATA – DISTRIBUTION FITTING (n = 1 743 claims)
# =============================================================================

# --- 1. Import & visual inspection -------------------------------------------
data        <- read.csv("Claims_data.csv", header = TRUE, sep = "")
claims.data <- data[, 1]

hist(claims.data, breaks = 200,
     main  = "Histogram of Claims Data",
     xlab  = "Size of claim",
     ylab  = "Density",
     freq  = FALSE,
     col   = "steelblue")

cat("Summary statistics:\n")
print(summary(claims.data))
cat("Skewness:", moments::skewness(claims.data), "\n")
cat("Kurtosis:", moments::kurtosis(claims.data), "\n")

# =============================================================================
# --- 2. WEIBULL DISTRIBUTION --------------------------------------------------
# =============================================================================

# Method 1: fitdistr (Nelder–Mead MLE)
model.weibull.fd <- fitdistr(claims.data, "weibull")
cat("\n--- Weibull via fitdistr ---\n")
print(model.weibull.fd)
cat("Variance-covariance matrix:\n"); print(model.weibull.fd$vcov)
confint(model.weibull.fd)

# Method 2: nlm – direct numerical minimisation of negative log-likelihood
neglogL.weibull <- function(theta) {
  -sum(dweibull(claims.data, theta[1], theta[2], log = TRUE))
}
alpha.init <- (log(-log(0.25)) - log(-log(0.75))) /
  (log(quantile(claims.data, 0.75, names = FALSE)) -
     log(quantile(claims.data, 0.25, names = FALSE)))
beta.init  <- quantile(claims.data, 0.75, names = FALSE) /
  ((-log(0.25))^(1 / alpha.init))

model.weibull.nlm <- nlm(neglogL.weibull, c(alpha.init, beta.init), hessian = TRUE)
fisher.w  <- model.weibull.nlm$hessian
cov.w     <- solve(fisher.w)
cat("\n--- Weibull via nlm ---\n")
cat("Estimates:", model.weibull.nlm$estimate, "\n")
cat("Std errors:", sqrt(diag(cov.w)), "\n")
cat("95% CI shape: [",
    model.weibull.nlm$estimate[1] - 1.96 * sqrt(cov.w[1, 1]), ",",
    model.weibull.nlm$estimate[1] + 1.96 * sqrt(cov.w[1, 1]), "]\n")
cat("95% CI scale: [",
    model.weibull.nlm$estimate[2] - 1.96 * sqrt(cov.w[2, 2]), ",",
    model.weibull.nlm$estimate[2] + 1.96 * sqrt(cov.w[2, 2]), "]\n")

# Goodness-of-fit plots – Weibull
x <- seq(0, 12000, 100); y <- seq(0, 1, 0.01)
hist(claims.data,
     main  = "Claims Data – Fitted Weibull Density",
     xlab  = "Size of claims", ylab  = "Density",
     col   = "lightgreen", breaks = 100, freq = FALSE)
lines(x, dweibull(x, model.weibull.nlm$estimate[1],
                  model.weibull.nlm$estimate[2]),
      col = "blue", lwd = 2)

qqplot(sapply(y, function(p) qweibull(p, model.weibull.nlm$estimate[1],
                                      model.weibull.nlm$estimate[2])),
       sapply(y, function(p) quantile(claims.data, p, names = FALSE)),
       main = "Q-Q Plot – Weibull",
       xlab = "Theoretical quantiles", ylab = "Empirical quantiles",
       pch  = 20, col = "steelblue")
abline(0, 1, col = "red", lwd = 2)

# =============================================================================
# --- 3. GAMMA DISTRIBUTION ----------------------------------------------------
# =============================================================================

# Method 1: fitdistr
model.gamma.fd <- fitdistr(claims.data, "gamma")
cat("\n--- Gamma via fitdistr ---\n")
print(model.gamma.fd)
cat("Shape:", model.gamma.fd$estimate[1],
    "  Rate:", model.gamma.fd$estimate[2], "\n")
cat("Variance-covariance matrix:\n"); print(model.gamma.fd$vcov)
confint(model.gamma.fd)

# Method 2: nlm with moment-based starting values
neglogL.gamma <- function(theta) {
  -sum(dgamma(claims.data, theta[1], theta[2], log = TRUE))
}
n         <- length(claims.data)
alpha0    <- (n / (n - 1)) * (mean(claims.data) / sd(claims.data))^2
lambda0   <- 1 / (((n - 1) / n) * (var(claims.data) / mean(claims.data)))
model.gamma.nlm <- nlm(neglogL.gamma, c(alpha0, lambda0), hessian = TRUE)
fisher.g  <- model.gamma.nlm$hessian
cov.g     <- solve(fisher.g)

cat("\n--- Gamma via nlm ---\n")
cat("Estimates:", model.gamma.nlm$estimate, "\n")
cat("Std errors:", sqrt(diag(cov.g)), "\n")
C.I.alpha <- c(model.gamma.nlm$estimate[1] - 1.96 * sqrt(cov.g[1, 1]),
               model.gamma.nlm$estimate[1] + 1.96 * sqrt(cov.g[1, 1]))
C.I.lam   <- c(model.gamma.nlm$estimate[2] - 1.96 * sqrt(cov.g[2, 2]),
               model.gamma.nlm$estimate[2] + 1.96 * sqrt(cov.g[2, 2]))
cat("95% CI alpha:", C.I.alpha, "\n")
cat("95% CI lambda:", C.I.lam, "\n")
cat("Covariance matrix from nlm:\n"); print(cov.g)

# Diagnostics
hist(claims.data, main = "Claims Data – Fitted Gamma Density",
     xlab = "Size of claims", ylab = "Density",
     col = "blue", breaks = 100, freq = FALSE)
lines(x, dgamma(x, model.gamma.nlm$estimate[1],
                model.gamma.nlm$estimate[2]), col = "red", lwd = 2)

qqplot(sapply(y, function(p) qgamma(p, model.gamma.fd$estimate[1],
                                    model.gamma.fd$estimate[2])),
       sapply(y, function(p) quantile(claims.data, p, names = FALSE)),
       main = "Q-Q Plot – Gamma",
       xlab = "Theoretical quantiles", ylab = "Empirical quantiles",
       pch  = 20, col = "steelblue")
abline(0, 1, col = "red", lwd = 2)

# P-P plot
probs.emp  <- function(q) length(claims.data[claims.data <= q]) / length(claims.data)
probs.fit  <- function(k) pgamma(k, model.gamma.fd$estimate[1],
                                 model.gamma.fd$estimate[2])
plot(sapply(x, probs.fit), sapply(x, probs.emp),
     main = "P-P Plot – Gamma",
     xlab = "Fitted cumulative probabilities",
     ylab = "Empirical cumulative probabilities",
     pch  = 20, col = "steelblue")
abline(0, 1, col = "red", lwd = 2)

# =============================================================================
# --- 4. LOGNORMAL DISTRIBUTION ------------------------------------------------
# =============================================================================

model.lnorm <- fitdistr(claims.data, "lognormal")
cat("\n--- Lognormal via fitdistr ---\n")
print(model.lnorm)
cat("Variance-covariance matrix:\n"); print(model.lnorm$vcov)
confint(model.lnorm)

hist(claims.data, main = "Claims Data – Fitted Lognormal Density",
     xlab = "Size of claims", ylab = "Density",
     col = "green", breaks = 100, freq = FALSE)
lines(x, dlnorm(x, model.lnorm$estimate[1],
                model.lnorm$estimate[2]), col = "red", lwd = 2)

qqplot(sapply(y, function(p) qlnorm(p, model.lnorm$estimate[1],
                                    model.lnorm$estimate[2])),
       sapply(y, function(p) quantile(claims.data, p, names = FALSE)),
       main = "Q-Q Plot – Lognormal",
       xlab = "Theoretical quantiles", ylab = "Empirical quantiles",
       pch  = 20, col = "steelblue")
abline(0, 1, col = "red", lwd = 2)

# =============================================================================
# --- 5. FITTED VS EMPIRICAL STATISTICS (Best-fit: Gamma) ----------------------
# =============================================================================

cat("\n=== Probability & Percentile Estimates: Fitted Gamma vs Empirical ===\n")

# P(2000 < X < 4000)
p.fit.2to4   <- pgamma(4000, model.gamma.fd$estimate[1],
                       model.gamma.fd$estimate[2]) -
                pgamma(2000, model.gamma.fd$estimate[1],
                       model.gamma.fd$estimate[2])
p.emp.2to4   <- mean(claims.data > 2000 & claims.data < 4000)
cat("P(2000 < X < 4000): Fitted =", round(p.fit.2to4, 4),
    "| Empirical =", round(p.emp.2to4, 4), "\n")

# P(X > 5000)
p.fit.gt5000 <- 1 - pgamma(5000, model.gamma.fd$estimate[1],
                            model.gamma.fd$estimate[2])
p.emp.gt5000 <- mean(claims.data > 5000)
cat("P(X > 5000):          Fitted =", round(p.fit.gt5000, 4),
    "| Empirical =", round(p.emp.gt5000, 4), "\n")

# Percentiles: 5th, 50th, 95th
for (p.val in c(0.05, 0.50, 0.95)) {
  fit.q <- qgamma(p.val, model.gamma.fd$estimate[1],
                  model.gamma.fd$estimate[2])
  emp.q <- quantile(claims.data, p.val, names = FALSE)
  cat(sprintf("%2.0f%% percentile: Fitted = %8.2f | Empirical = %8.2f\n",
              p.val * 100, fit.q, emp.q))
}

# =============================================================================
# PART B: EXTREME RAINFALL – GEV, GUMBEL, GPD, EXPONENTIAL
# =============================================================================

# --- 1. Import & reformat ----------------------------------------------------
rainfall.data1 <- read.csv("Rainfall_data.csv", header = TRUE, sep = ",")
date           <- as.Date(rainfall.data1$Date, "%d/%m/%Y")
rainfall.data  <- data.frame(
  day      = as.numeric(format(date, "%d")),
  month    = as.numeric(format(date, "%m")),
  year     = as.numeric(format(date, "%Y")),
  rainfall = rainfall.data1$Rainfall
)
cat("\nRainfall data: n =", nrow(rainfall.data), "daily observations (1914–1962)\n")

# =============================================================================
# --- 2. GEV / GUMBEL – ANNUAL MAXIMA -----------------------------------------
# =============================================================================

maxdata       <- aggregate(rainfall.data$rainfall, by = list(rainfall.data$year),
                           FUN = function(x) c(length(x), max(x)))
annualmaxima  <- data.frame(year = maxdata$Group.1,
                            n    = maxdata$x[, 1],
                            z    = maxdata$x[, 2])

cat("\nFitting GEV to annual maxima...\n")
model.gev <- gev.fit(annualmaxima$z)

# Hypothesis test: H0: xi = 0 (Gumbel is adequate)
xi    <- model.gev$mle[3]
se.xi <- model.gev$se[3]
ci.xi <- xi + c(-1, 1) * qnorm(0.975) * se.xi
cat("GEV xi =", round(xi, 4), "  95% CI:", round(ci.xi, 4), "\n")
cat("0 inside CI?", ci.xi[1] < 0 & ci.xi[2] > 0,
    "=> Gumbel is adequate\n")

# Fit Gumbel (xi = 0 restricted)
model.gum <- gum.fit(annualmaxima$z)
cat("\nGumbel parameters: mu =", round(model.gum$mle[1], 4),
    "  sigma =", round(model.gum$mle[2], 4), "\n")
gum.diag(model.gum)

# Return levels from Gumbel
r.l.gum <- function(mu, sigma, p) mu - sigma * log(-log(1 - p))
mu    <- model.gum$mle[1]; sigma <- model.gum$mle[2]

cat("\nAnnual return levels (Gumbel):\n")
for (T.ret in c(10, 20, 50, 100)) {
  cat(sprintf("  %3d-year RL: %.4f mm\n", T.ret, r.l.gum(mu, sigma, 1 / T.ret)))
}

# =============================================================================
# --- 3. GEV / GUMBEL – MONTHLY MAXIMA ----------------------------------------
# =============================================================================

maxdata.m     <- aggregate(rainfall.data$rainfall,
                           by  = list(rainfall.data$month, rainfall.data$year),
                           FUN = function(x) c(length(x), max(x)))
monthlymaxima <- data.frame(month = maxdata.m$Group.1, year = maxdata.m$Group.2,
                             n = maxdata.m$x[, 1], z = maxdata.m$x[, 2])

model.gev.m <- gev.fit(monthlymaxima$z)
xi.m        <- model.gev.m$mle[3]
se.xi.m     <- model.gev.m$se[3]
ci.xi.m     <- xi.m + c(-1, 1) * qnorm(0.975) * se.xi.m
cat("\nMonthly GEV xi =", round(xi.m, 6), "  95% CI:", round(ci.xi.m, 6))
cat("\n0 inside CI? => Gumbel adequate for monthly maxima:", ci.xi.m[1] < 0 & ci.xi.m[2] > 0, "\n")

model.gum.m <- gum.fit(monthlymaxima$z)
gum.diag(model.gum.m)

mu.m <- model.gum.m$mle[1]; sigma.m <- model.gum.m$mle[2]
cat("\nMonthly return levels (Gumbel – expressed in return-months):\n")
for (T.ret in c(10, 20, 50, 100)) {
  months <- T.ret * 12
  cat(sprintf("  %3d-year (%4d-month) RL: %.5f mm\n",
              T.ret, months, r.l.gum(mu.m, sigma.m, 1 / months)))
}

# =============================================================================
# --- 4. GPD – EXCESSES OVER 97.5TH PERCENTILE --------------------------------
# =============================================================================

x       <- rainfall.data$rainfall
t.gpd   <- quantile(x, 0.975, names = FALSE)   # threshold = 21.6 mm
cat("\nGPD threshold (97.5th pctile):", t.gpd, "\n")

model.gpd <- gpd.fit(x, t.gpd)
cat("\nGPD estimates: sigma =", model.gpd$mle[1],
    "  xi =", model.gpd$mle[2], "\n")
cat("Number of exceedances:", model.gpd$nexc, "\n")
gpd.diag(model.gpd)

# 20-year return level (GPD)
n.years    <- 48    # length of record in years
m.20       <- (length(x) / n.years) * 20
p.exceed   <- model.gpd$rate

return.gpd <- function(m) {
  t.gpd + (model.gpd$mle[1] / model.gpd$mle[2]) *
    ((m * p.exceed)^model.gpd$mle[2] - 1)
}
cat("\n20-year GPD return level:", round(return.gpd(m.20), 4), "mm\n")

# =============================================================================
# --- 5. EXPONENTIAL (SPECIAL CASE GPD xi = 0) --------------------------------
# =============================================================================

xi.gpd     <- model.gpd$mle[2]
se.gpd.xi  <- model.gpd$se[2]
ci.gpd.xi  <- xi.gpd + c(-1, 1) * qnorm(0.975) * se.gpd.xi
cat("\nGPD xi =", round(xi.gpd, 5), "  95% CI:", round(ci.gpd.xi, 5))
cat("\n0 inside CI? => Exponential adequate:", ci.gpd.xi[1] < 0 & ci.gpd.xi[2] > 0, "\n")

y <- (x - t.gpd)[x > t.gpd]
fitted_exp <- fitdistr(y, "exponential")
cat("Exponential rate:", round(fitted_exp$estimate, 6), "\n")

k <- seq(0, 80, 0.01)
hist(y, main = "Excesses over 21.6 mm – Fitted Exponential",
     xlab = "y", ylab = "f(x)", breaks = 10, freq = FALSE, xlim = c(0, 80))
lines(k, dexp(k, fitted_exp$estimate[1]), col = "red", lwd = 2)
legend("topright", legend = "Fitted Exponential", col = "red", lwd = 2)

# 20-year return level (Exponential)
sigma.exp  <- 1 / fitted_exp$estimate[1]
rl.exp <- function(thresh, sigmat, m, p) thresh + sigmat * log(m * p)
cat("20-year Exponential return level:",
    round(rl.exp(t.gpd, sigma.exp, m.20, model.gpd$rate), 4), "mm\n")

# =============================================================================
# END
# =============================================================================
cat("\nScript complete.\n")
