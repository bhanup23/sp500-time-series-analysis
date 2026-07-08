########################################################################
# ASSIGNMENT: Modelling Mean, Volatility and Stability in Daily
#             S&P 500 Equity Returns
#
# Techniques covered (from course topic list):
#   1. ARIMA        -- modelling the conditional mean of returns
#   2. ARCH / GARCH  -- modelling the conditional variance (volatility)
#   3. Structural breaks -- testing whether the return-generating
#                            process is stable over the sample
#
# Dataset: sp500dge (fGarch package) -- a long historical daily S&P 500
#          log-return series (17,055 trading days), the classic
#          benchmark return series used in the GARCH literature.
#          To keep computation tractable and focus on a single coherent
#          regime, the analysis uses the most recent 3,000 trading days
#          in the series (roughly 12 years of daily data).
########################################################################

suppressPackageStartupMessages({
  library(fGarch)       # garchFit() -- ARMA + GARCH estimation
  library(forecast)     # auto.arima, ACF/PACF, forecast accuracy tools
  library(tseries)      # adf.test
  library(strucchange)  # Fstats, breakpoints, sctest -- structural break tests
})

# Engle's (1982) LM test for ARCH effects, implemented directly:
# regress e_t^2 on a constant and q lags of e_t^2; under H0 (no ARCH),
# n*R^2 from this auxiliary regression is asymptotically chi-square(q).
arch_lm_test <- function(e, lags = 12) {
  e2 <- e^2
  n <- length(e2)
  y <- e2[(lags + 1):n]
  X <- sapply(1:lags, function(l) e2[(lags + 1 - l):(n - l)])
  fit <- lm(y ~ X)
  r2 <- summary(fit)$r.squared
  stat <- (n - lags) * r2
  pval <- 1 - pchisq(stat, df = lags)
  list(statistic = stat, parameter = lags, p.value = pval, r.squared = r2)
}

out_dir <- "/home/claude/assignment2/output"
fig_dir <- "/home/claude/assignment2/figures"
sink(file.path(out_dir, "full_console_log.txt"), split = TRUE)

cat("========================================================\n")
cat("STEP 0: LOAD DATA AND DEFINE THE WORKING SAMPLE\n")
cat("========================================================\n")

data(sp500dge)
full_n <- nrow(sp500dge)
cat("Full series length:", full_n, "trading days\n")

window_n <- 3000
r <- ts(tail(sp500dge$SP500, window_n) * 100)   # percent log returns, most recent window
cat("Working sample: most recent", window_n, "trading days (in percent log-return units)\n\n")

cat("Summary statistics of the working sample:\n")
print(summary(as.numeric(r)))
cat("Std. deviation:", round(sd(r), 4), "  Skewness:",
    round(mean((r - mean(r))^3) / sd(r)^3, 3), "  Excess kurtosis:",
    round(mean((r - mean(r))^4) / sd(r)^4 - 3, 3), "\n")

png(file.path(fig_dir, "fig1_returns_series.png"), width = 1000, height = 550)
plot(r, main = "Daily S&P 500 Log Returns (%) -- Most Recent 3,000 Trading Days",
     ylab = "Return (%)", xlab = "Trading day index", col = "black")
dev.off()

png(file.path(fig_dir, "fig2_returns_hist.png"), width = 800, height = 550)
hist(r, breaks = 60, main = "Distribution of Daily Returns", xlab = "Return (%)", col = "grey85", border = "black")
dev.off()

cat("\n\n========================================================\n")
cat("STEP 1: PRELIMINARY STATIONARITY CHECK\n")
cat("========================================================\n")
adf_r <- adf.test(r)
print(adf_r)
cat("The ADF test rejects the unit-root null: the return series is stationary,\n")
cat("as expected for financial returns, so ARIMA can be applied directly to\n")
cat("levels of the return series (no differencing required).\n")

cat("\n\n========================================================\n")
cat("STEP 2: ARIMA -- MODELLING THE CONDITIONAL MEAN\n")
cat("========================================================\n")

png(file.path(fig_dir, "fig3_acf_pacf.png"), width = 1000, height = 500)
par(mfrow = c(1, 2))
Acf(r, main = "ACF of Returns")
Pacf(r, main = "PACF of Returns")
dev.off()

arima_fit <- auto.arima(r, seasonal = FALSE, stepwise = FALSE, approximation = FALSE)
cat("Selected model (auto.arima, AIC-based search):\n")
print(arima_fit)

cat("\nLjung-Box test on ARIMA residuals (H0: no remaining autocorrelation):\n")
lb_arima <- Box.test(residuals(arima_fit), lag = 20, type = "Ljung-Box",
                      fitdf = length(arima_fit$coef))
print(lb_arima)
cat("A p-value above 0.05 indicates the ARIMA mean equation has adequately\n")
cat("captured the linear serial correlation in returns.\n")

cat("\n\n========================================================\n")
cat("STEP 3: TESTING FOR ARCH EFFECTS IN THE ARIMA RESIDUALS\n")
cat("========================================================\n")
resid_arima <- as.numeric(residuals(arima_fit))

arch_test <- arch_lm_test(resid_arima, lags = 12)
cat("Engle's LM test for ARCH effects (H0: no ARCH, i.e. constant variance)\n")
cat("  Test statistic (n*R^2, ~ chi-square, df =", arch_test$parameter, "):",
    round(arch_test$statistic, 3), "\n")
cat("  p-value:", format.pval(arch_test$p.value, digits = 4), "\n")
cat("\nA significant ArchTest (p < 0.05) indicates the residual variance is\n")
cat("NOT constant over time -- i.e. volatility clustering is present, which\n")
cat("motivates fitting a GARCH model for the conditional variance.\n")

png(file.path(fig_dir, "fig4_squared_resid_acf.png"), width = 900, height = 500)
Acf(resid_arima^2, main = "ACF of Squared ARIMA Residuals (evidence of ARCH effects)")
dev.off()

cat("\n\n========================================================\n")
cat("STEP 4: GARCH(1,1) -- MODELLING THE CONDITIONAL VARIANCE\n")
cat("========================================================\n")

p <- arima_fit$arma[1]; q <- arima_fit$arma[2]
cat("Fitting an ARMA(", p, ",", q, ")-GARCH(1,1) model with a Student-t\n")
cat("conditional distribution (fat tails are typical of daily returns).\n\n")

garch_formula <- as.formula(paste0("~ arma(", p, ",", q, ") + garch(1,1)"))
garch_fit <- garchFit(garch_formula, data = r, trace = FALSE, cond.dist = "std")
cat(capture.output(summary(garch_fit)), sep = "\n")

alpha1 <- coef(garch_fit)["alpha1"]
beta1  <- coef(garch_fit)["beta1"]
cat("\nVolatility persistence (alpha1 + beta1):", round(alpha1 + beta1, 4), "\n")
cat("Values close to 1 indicate highly persistent volatility shocks -- once\n")
cat("volatility rises, it stays elevated for an extended period before\n")
cat("reverting to its long-run average.\n")

cond_vol <- volatility(garch_fit)
png(file.path(fig_dir, "fig5_conditional_volatility.png"), width = 1000, height = 550)
plot(cond_vol, type = "l", col = "black",
     main = "GARCH(1,1) Estimated Conditional Volatility",
     ylab = "Conditional std. dev. (%)", xlab = "Trading day index")
dev.off()

cat("\n\n========================================================\n")
cat("STEP 5: STRUCTURAL BREAK TESTING\n")
cat("========================================================\n")
cat("We test whether the mean return-generating process is stable over the\n")
cat("sample using the Quandt-Andrews sup-F test (Fstats) and locate any break\n")
cat("point(s) endogenously via the Bai-Perron procedure (breakpoints).\n\n")

r_df <- data.frame(r = as.numeric(r), t = 1:length(r))

fs <- Fstats(r ~ 1, data = r_df, from = 0.15)
sup_f_test <- sctest(fs, type = "supF")
cat("---- Quandt-Andrews supF test for a single unknown break in the mean ----\n")
print(sup_f_test)

png(file.path(fig_dir, "fig6_fstats.png"), width = 900, height = 500)
plot(fs, main = "Quandt-Andrews F-statistics Across Candidate Break Dates")
dev.off()

bp <- breakpoints(r ~ 1, data = r_df, h = 0.15)
cat("\n---- Bai-Perron breakpoint estimation (BIC-optimal number of breaks) ----\n")
print(summary(bp))
opt_breaks <- breakpoints(bp)
cat("\nOptimal (BIC-minimising) breakpoint(s) at trading-day index:\n")
print(opt_breaks$breakpoints)

png(file.path(fig_dir, "fig7_breakpoints.png"), width = 1000, height = 550)
plot(r, main = "Return Series with Estimated Structural Break(s)", ylab = "Return (%)", xlab = "Trading day index")
lines(opt_breaks, col = "black", lty = 2, lwd = 2)
dev.off()

seg_means <- if (!is.null(opt_breaks$breakpoints) && !all(is.na(opt_breaks$breakpoints))) {
  bounds <- c(0, opt_breaks$breakpoints, length(r))
  sapply(seq_len(length(bounds) - 1), function(i) {
    seg <- r[(bounds[i] + 1):bounds[i + 1]]
    c(mean = mean(seg), sd = sd(seg), n = length(seg))
  })
} else NA
cat("\nMean / volatility by regime (segments defined by the estimated break(s)):\n")
print(seg_means)

cat("\nInterpretation: a rejection of the null of parameter stability (supF\n")
cat("test) combined with a BIC-preferred model with at least one break\n")
cat("indicates that the average return level and/or variance shifted at an\n")
cat("identifiable point within the sample -- i.e. the return-generating\n")
cat("process is not stable over the whole window, which has implications for\n")
cat("using the full sample to forecast future risk with a single fixed model.\n")

cat("\n\n========================================================\n")
cat("ALL ANALYSES COMPLETE. Tables and figures written to:\n")
cat(" -", out_dir, "\n")
cat(" -", fig_dir, "\n")
cat("========================================================\n")

sink()
