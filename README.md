# S&P 500 Returns: Mean, Volatility & Stability

**Question:** Are daily stock returns predictable in their average level, in
their volatility, or neither — and is the underlying process stable over
time? This project answers all three using ARIMA, GARCH, and formal
structural-break tests on a long daily S&P 500 return series.

---

## Techniques

| # | Technique | What it answers |
|---|---|---|
| 1 | ARIMA | Is there linear structure in the *mean* of returns? |
| 2 | ARCH-LM test + GARCH(1,1) | Is the *variance* of returns time-varying and persistent? |
| 3 | Quandt-Andrews supF + Bai-Perron (BIC) | Does the process shift at some point in the sample? |

## Result summary

- Returns are stationary and close to white noise in the mean — ARIMA(5,0,0)
  captures only weak serial correlation.
- Strong ARCH effects are present (Engle's LM test, p < 0.001). A GARCH(1,1)
  fit gives volatility persistence α₁+β₁ ≈ 0.97 — shocks to volatility decay
  slowly.
- No structural break is found in the mean (supF p = 0.855; BIC prefers the
  zero-break model). A large single-day crash shows up as an outlier
  absorbed by the fat-tailed error distribution, not a permanent shift.

## Repository layout

```
scripts/  analysis.R                                    — full R script, self-contained
report/   SP500_ARIMA_GARCH_StructuralBreak_Report.docx  — write-up
results/
  full_console_log.txt   — complete R console output
  tables/                — GARCH coefficients & structural break test results (CSV)
  figures/                — return series, histogram, ACF/PACF, volatility, breakpoints (PNG)
```

## Data

`sp500dge` from the R package **fGarch** — a long historical daily S&P 500
log-return series (17,055 observations), a standard benchmark dataset in the
GARCH literature. No external download needed. The analysis uses the most
recent 3,000 trading days to keep estimation and the structural-break search
computationally tractable.

## Running it

```r
install.packages(c("fGarch", "forecast", "tseries", "strucchange"))
source("scripts/analysis.R")
```

Outputs (console log, tables, figures) are written to `results/`.
