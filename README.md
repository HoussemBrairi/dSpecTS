# dSpecTS

**Distance Spectrum Analysis for Time Series**

`dSpecTS` provides nonparametric lag-window estimators of the **distance spectrum**—defined as the Fourier transform of the squared auto-distance covariance function—for detecting and characterizing nonlinear serial dependence in the frequency domain.

## Installation

You can install the development version of `dSpecTS` from GitHub with:

```r
# install.packages("remotes")
remotes::install_github("HoussemBrairi/dSpecTS")
```

## Example: Nonlinear ARCH(2) Process

Classical spectral estimators (such as the periodogram) are flat and uninformative for processes with zero autocorrelation. In contrast, `dspec()` uncovers nonlinear dependence across frequencies:

```r
library(dSpecTS)

# Simulate an ARCH(2) process (linearly uncorrelated, nonlinearly dependent)
set.seed(42)
n <- 1024
eta <- runif(n + 100, -sqrt(3), sqrt(3))
x <- numeric(n + 100)
for (t in 3:(n + 100)) {
  x[t] <- sqrt(0.5 + 0.55 * x[t - 2]^2) * eta[t]
}
x <- x[101:(n + 100)]

# Estimate and plot the distance spectrum using the Parzen lag window
fit <- dspec(x, p = 100, kernel = "parzen", bias = TRUE)
print(fit)
```

## Main Features

* **Lag windows (`kernel`):** `"parzen"` (default), `"bartlett"`, `"trapezoidal"`, `"cubic"`, and `"cosine"`.
* **Estimator variants (`bias`):** Supports both the biased V-statistic (`bias = TRUE`) and unbiased U-statistic (`bias = FALSE`) auto-distance covariance formulations.
* **S3 workflow:** Returns an object of class `"dspec"` with dedicated `print()` and `plot()` methods.

## Roadmap

Upcoming releases will extend `dSpecTS` with:
* Frequency-domain hypothesis tests and confidence bands for serial dependence.
* Cross-distance spectra and spectral matrices for multivariate time series.

## Citation

If you use `dSpecTS` in your research, please cite:

> Brairi, H. E., & Medkour, T. (2026). Distance Spectrum for Time Series: A Fourier Analysis of Auto-Distance Covariance. *Journal of Time Series Analysis*.

```bibtex
@article{BrairiMedkour2026,
  author  = {Brairi, Houssem Eddine and Medkour, Tarek},
  title   = {Distance Spectrum for Time Series: A Fourier Analysis of Auto-Distance Covariance},
  journal = {Journal of Time Series Analysis},
  year    = {2026}
}
```
