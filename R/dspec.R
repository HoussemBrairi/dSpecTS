#' Distance Spectrum Estimator for Univariate Time Series
#'
#' Computes the lag-window distance spectrum estimator for a strictly stationary
#' univariate time series via the Fourier transform of the squared
#' auto-distance covariance sequence.
#'
#' @param x A numeric vector representing the univariate time series (no
#'   missing values).
#' @param p Integer truncation lag / bandwidth parameter
#'   (\eqn{1 \le p < \text{length}(x)}).
#' @param kernel Character string specifying the lag window. One of
#'   \code{"parzen"} (default), \code{"bartlett"}, \code{"trapezoidal"},
#'   \code{"cubic"}, or \code{"cosine"}.
#' @param bias Logical; if \code{TRUE} (default), uses the biased V-statistic
#'   auto-distance covariance. If \code{FALSE}, uses the unbiased U-statistic.
#' @param plot Logical; if \code{TRUE} (default), plots the estimated distance
#'   spectrum.
#' @param omega_range Numeric vector of length 2 specifying the angular
#'   frequency range in radians. Defaults to \code{c(0, pi)}.
#' @param n_freq Integer number of frequency grid points. Defaults to
#'   \code{floor(length(x) / 2)}.
#' @param main Plot title used when \code{plot = TRUE}.
#'
#' @return An object of S3 class \code{"dspec"} containing:
#' \item{spec}{Numeric vector of estimated distance spectrum ordinates.}
#' \item{omega}{Numeric vector of angular frequencies in radians.}
#' \item{V2}{Numeric vector of squared auto-distance covariances for lags
#'   \code{0:p}.}
#' \item{p}{Truncation lag used.}
#' \item{kernel}{Name of the lag window applied.}
#' \item{bias}{Logical indicating whether the V-statistic was used.}
#' \item{n}{Sample size of \code{x}.}
#'
#' @references
#' Brairi, H. E., & Medkour, T. (2026). Distance Spectrum for Time Series:
#' A Fourier Analysis of Auto-Distance Covariance.
#' \emph{Journal of Time Series Analysis}.
#'
#' Fokianos, K., & Pitsillou, M. (2017). Consistent Testing for Pairwise
#' Dependence in Time Series. \emph{Technometrics}, 59(2), 262--270.
#'
#' @importFrom dCovTS ADCV
#' @importFrom graphics axis plot
#' @export
#'
#' @examples
#' # Nonlinear ARCH(2) process (uncorrelated linearly, dependent nonlinearly)
#' set.seed(42)
#' n <- 300
#' eta <- runif(n + 100, -sqrt(3), sqrt(3))
#' x <- numeric(n + 100)
#' for (t in 3:(n + 100)) {
#'   x[t] <- sqrt(0.5 + 0.55 * x[t - 2]^2) * eta[t]
#' }
#' x <- x[101:(n + 100)]
#'
#' fit <- dspec(x, p = 25, kernel = "parzen")
#' print(fit)
dspec <- function(x,
                  p,
                  kernel = c("parzen", "bartlett", "trapezoidal", "cubic", "cosine"),
                  bias = TRUE,
                  plot = TRUE,
                  omega_range = c(0, pi),
                  n_freq = floor(length(x) / 2),
                  main = "Distance Spectrum Estimator") {

  # --- Input validation ---
  stopifnot(is.numeric(x), length(x) >= 5, !anyNA(x))
  stopifnot(is.numeric(p), length(p) == 1, p >= 1, p == floor(p))
  stopifnot(is.logical(bias), length(bias) == 1, !is.na(bias))
  stopifnot(is.logical(plot), length(plot) == 1, !is.na(plot))
  stopifnot(is.numeric(omega_range), length(omega_range) == 2,
            omega_range[1] < omega_range[2])
  stopifnot(is.numeric(n_freq), length(n_freq) == 1, n_freq >= 2)

  n <- length(x)
  if (p >= n) stop("p must be smaller than length(x). Choose p < n.")
  kernel <- match.arg(kernel)

  # --- Lag window weights on (0, 1] ---
  h <- seq_len(p)
  az <- h / p
  c_cut <- 0.5

  w <- switch(kernel,
              bartlett    = 1 - az,
              parzen      = ifelse(az <= 0.5, 1 - 6 * az^2 + 6 * az^3, 2 * (1 - az)^3),
              trapezoidal = ifelse(az <= c_cut, 1, (1 - az) / (1 - c_cut)),
              cosine      = ifelse(az <= c_cut, 1, 0.5 * (1 + cos(pi * (az - c_cut) / (1 - c_cut)))),
              cubic       = {
                t_val <- (az - c_cut) / (1 - c_cut)
                ifelse(az <= c_cut, 1, 1 - 3 * t_val^2 + 2 * t_val^3)
              }
  )

  # --- Auto-distance covariance via dCovTS::ADCV ---
  x_centered <- x - mean(x)
  adcv_raw <- as.vector(dCovTS::ADCV(x_centered, MaxLag = p, unbiased = !bias))
  V2 <- if (bias) adcv_raw^2 else adcv_raw

  # --- Vectorized lag-window distance spectrum ---
  Omega <- seq(omega_range[1], omega_range[2], length.out = floor(n_freq))
  vw <- V2[h + 1L] * w
  S <- V2[1L] + 2 * as.vector(cos(outer(Omega, h)) %*% vw)

  res <- structure(
    list(
      spec   = S,
      omega  = Omega,
      V2     = V2,
      p      = p,
      kernel = kernel,
      bias   = bias,
      n      = n
    ),
    class = "dspec"
  )

  if (plot) {
    plot(res, main = main)
    return(invisible(res))
  }
  res
}

#' Plot Method for Distance Spectrum Objects
#'
#' @param x An object of class \code{"dspec"}.
#' @param main Plot title.
#' @param xlab X-axis label.
#' @param ylab Y-axis label.
#' @param ... Additional graphical parameters passed to
#'   \code{\link[graphics]{plot}}.
#'
#' @export
plot.dspec <- function(x,
                       main = "Distance Spectrum Estimator",
                       xlab = expression(omega),
                       ylab = expression(hat(S)(omega)),
                       ...) {
  is_pi_range <- isTRUE(all.equal(range(x$omega), c(0, pi)))

  plot(x$omega, x$spec,
       type = "l",
       main = main,
       xlab = xlab,
       ylab = ylab,
       xaxt = if (is_pi_range) "n" else "s",
       ...)

  if (is_pi_range) {
    axis(1, at = c(0, pi / 2, pi), labels = expression(0, pi / 2, pi))
  }
  invisible(x)
}

#' Print Method for Distance Spectrum Objects
#'
#' @param x An object of class \code{"dspec"}.
#' @param ... Unused.
#'
#' @export
print.dspec <- function(x, ...) {
  cat("Distance Spectrum Estimate (dSpecTS)\n")
  cat("  Sample size (n): ", x$n, "\n", sep = "")
  cat("  Truncation lag:  ", x$p, "\n", sep = "")
  cat("  Lag window:      ", x$kernel, "\n", sep = "")
  cat("  ADCV estimator:  ", if (x$bias) "Biased (V-statistic)" else "Unbiased (U-statistic)", "\n", sep = "")
  cat("  Frequencies:     ", length(x$omega), " points on [",
      round(min(x$omega), 3), ", ", round(max(x$omega), 3), "]\n", sep = "")
  invisible(x)
}
