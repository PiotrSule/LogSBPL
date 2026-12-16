#' PDF of the Log-SBPL Distribution
#'
#' Computes the probability density function (PDF) of the five-parameter
#' Log-Skew Bimodal Power Laplace (Log-SBPL) distribution on \eqn{(0, \infty)}.
#'
#' @param x Numeric vector of positive quantiles (\eqn{x > 0}).
#' @param m Threshold parameter (\eqn{m > 0}).
#' @param sigma Scale parameter (\eqn{\sigma > 0}).
#' @param a Branch scale asymmetry parameter (\eqn{a > 0}).
#' @param b Tail-decay shape parameter (\eqn{b > 0}).
#' @param c Valley/cusp shape parameter (\eqn{c > -1}).
#' @param log Logical; if \code{TRUE}, probabilities \eqn{p} are given as \eqn{\log(p)}.
#'
#' @return A numeric vector of density values evaluated at \code{x}.
#' @examples
#' x <- seq(0.5, 2.0, length.out = 100)
#' y <- dlogSBPL(x, m = 1.0, sigma = 0.25, a = 1.1, b = 1.2, c = -0.25)
#' plot(x, y, type = "l")
#' @export
dlogSBPL <- function(x, m = 1, sigma = 1, a = 1, b = 1, c = 0, log = FALSE) {
  if (any(m <= 0) || any(sigma <= 0) || any(a <= 0) || any(b <= 0) || any(c <= -1)) {
    warning("Parameters must satisfy m > 0, sigma > 0, a > 0, b > 0, and c > -1.")
    return(rep(NaN, length(x)))
  }
  
  n <- length(x)
  log_pdf <- rep(-Inf, n)
  log_pdf[is.na(x)] <- NA
  valid <- !is.na(x) & (x > 0)
  
  s <- (c + 1) / b
  c1 <- c + 1
  log_a_sum <- c1 * abs(log(a)) + log1p(exp(-2 * c1 * abs(log(a))))
  log_C <- log_a_sum + lgamma(s)
  
  # 1. Left branch: 0 < x < m
  idx_l <- which(valid & (x < m))
  if (length(idx_l) > 0) {
    xl <- x[idx_l]
    u <- log(m / xl) / sigma
    log_pdf[idx_l] <- log(b) - log(xl) - log(sigma) - log_C +
      c * log(u) - ((a * u)^b)
  }
  
  # 2. Right branch: x > m
  idx_r <- which(valid & (x > m))
  if (length(idx_r) > 0) {
    xr <- x[idx_r]
    v <- log(xr / m) / sigma
    log_pdf[idx_r] <- log(b) - log(xr) - log(sigma) - log_C +
      c * log(v) - ((v / a)^b)
  }
  
  # 3. Boundary point x == m
  idx_m <- which(valid & (x == m))
  if (length(idx_m) > 0) {
    if (c > 0) {
      log_pdf[idx_m] <- -Inf
    } else if (c == 0) {
      log_pdf[idx_m] <- log(b) - log(m) - log(sigma) - log_C
    } else {
      log_pdf[idx_m] <- Inf
    }
  }
  
  if (log) return(log_pdf) else return(exp(log_pdf))
}

#' CDF of the Log-SBPL Distribution
#'
#' Computes the cumulative distribution function (CDF) of the five-parameter
#' Log-Skew Bimodal Power Laplace (Log-SBPL) distribution via regularized incomplete gamma functions.
#'
#' @param q Numeric vector of positive quantiles (\eqn{q > 0}).
#' @param m Threshold parameter (\eqn{m > 0}).
#' @param sigma Scale parameter (\eqn{\sigma > 0}).
#' @param a Branch scale asymmetry parameter (\eqn{a > 0}).
#' @param b Tail-decay shape parameter (\eqn{b > 0}).
#' @param c Valley/cusp shape parameter (\eqn{c > -1}).
#' @param lower.tail Logical; if \code{TRUE} (default), probabilities are \eqn{P(X \le q)}.
#' @param log.p Logical; if \code{TRUE}, probabilities \eqn{p} are given as \eqn{\log(p)}.
#'
#' @return A numeric vector of cumulative probabilities evaluated at \code{q}.
#' @importFrom stats pgamma
#' @examples
#' plogSBPL(c(0.8, 1.0, 1.2), m = 1.0, sigma = 0.25, a = 1.2, b = 1.5, c = 1.0)
#' @export
plogSBPL <- function(q, m = 1, sigma = 1, a = 1, b = 1, c = 0, lower.tail = TRUE, log.p = FALSE) {
  if (any(m <= 0) || any(sigma <= 0) || any(a <= 0) || any(b <= 0) || any(c <= -1)) {
    warning("Parameters must satisfy m > 0, sigma > 0, a > 0, b > 0, and c > -1.")
    return(rep(NaN, length(q)))
  }
  
  n <- length(q)
  cdf <- rep(0, n)
  cdf[is.na(q)] <- NA
  valid <- !is.na(q) & (q > 0)
  
  s <- (c + 1) / b
  pm <- 1 / (1 + a^(2 * (c + 1)))
  
  # 1. Left branch: 0 < q <= m
  idx_l <- which(valid & (q <= m))
  if (length(idx_l) > 0) {
    z_l <- (a * log(m / q[idx_l]) / sigma)^b
    cdf[idx_l] <- pm * pgamma(z_l, shape = s, rate = 1, lower.tail = FALSE)
  }
  
  # 2. Right branch: q > m
  idx_r <- which(valid & (q > m))
  if (length(idx_r) > 0) {
    z_r <- (log(q[idx_r] / m) / (a * sigma))^b
    cdf[idx_r] <- pm + (1 - pm) * pgamma(z_r, shape = s, rate = 1, lower.tail = TRUE)
  }
  
  if (!lower.tail) cdf <- 1 - cdf
  if (log.p) return(log(cdf)) else return(cdf)
}

#' Quantile Function of the Log-SBPL Distribution
#'
#' Evaluates the exact quantile function (inverse CDF) of the five-parameter
#' Log-Skew Bimodal Power Laplace (Log-SBPL) distribution.
#'
#' @param p Numeric vector of probabilities (\eqn{0 < p < 1}).
#' @param m Threshold parameter (\eqn{m > 0}).
#' @param sigma Scale parameter (\eqn{\sigma > 0}).
#' @param a Branch scale asymmetry parameter (\eqn{a > 0}).
#' @param b Tail-decay shape parameter (\eqn{b > 0}).
#' @param c Valley/cusp shape parameter (\eqn{c > -1}).
#' @param lower.tail Logical; if \code{TRUE} (default), probabilities are \eqn{P(X \le q)}.
#' @param log.p Logical; if \code{TRUE}, probabilities \eqn{p} are given as \eqn{\log(p)}.
#'
#' @return A numeric vector of quantiles corresponding to probability levels \code{p}.
#' @importFrom stats qgamma
#' @examples
#' qlogSBPL(c(0.05, 0.25, 0.50, 0.75, 0.95), m = 10, sigma = 0.35, a = 1.2, b = 2.0, c = 1.0)
#' @export
qlogSBPL <- function(p, m = 1, sigma = 1, a = 1, b = 1, c = 0, lower.tail = TRUE, log.p = FALSE) {
  if (any(m <= 0) || any(sigma <= 0) || any(a <= 0) || any(b <= 0) || any(c <= -1)) {
    warning("Parameters must satisfy m > 0, sigma > 0, a > 0, b > 0, and c > -1.")
    return(rep(NaN, length(p)))
  }
  
  u <- if (log.p) exp(p) else p
  if (!lower.tail) u <- 1 - u
  
  n <- length(u)
  res <- rep(NaN, n)
  res[is.na(u)] <- NA
  res[!is.na(u) & u == 0] <- 0
  res[!is.na(u) & u == 1] <- Inf
  
  valid <- !is.na(u) & (u > 0) & (u < 1)
  s <- (c + 1) / b
  pm <- 1 / (1 + a^(2 * (c + 1)))
  
  # 1. Lower branch: 0 < u <= pm
  idx_l <- which(valid & (u <= pm))
  if (length(idx_l) > 0) {
    ql <- qgamma(u[idx_l] / pm, shape = s, rate = 1, lower.tail = FALSE)
    res[idx_l] <- m * exp(-(sigma / a) * (ql^(1 / b)))
  }
  
  # 2. Upper branch: pm < u < 1
  idx_r <- which(valid & (u > pm))
  if (length(idx_r) > 0) {
    qr <- qgamma((u[idx_r] - pm) / (1 - pm), shape = s, rate = 1, lower.tail = TRUE)
    res[idx_r] <- m * exp((a * sigma) * (qr^(1 / b)))
  }
  
  return(res)
}

#' Random Variable Generation for the Log-SBPL Distribution
#'
#' Generates independent random draws from the five-parameter Log-SBPL distribution.
#'
#' @param n Integer number of observations to generate.
#' @param m Threshold parameter (\eqn{m > 0}).
#' @param sigma Scale parameter (\eqn{\sigma > 0}).
#' @param a Branch scale asymmetry parameter (\eqn{a > 0}).
#' @param b Tail-decay shape parameter (\eqn{b > 0}).
#' @param c Valley/cusp shape parameter (\eqn{c > -1}).
#'
#' @return A numeric vector of length \code{n} containing simulated positive variates.
#' @importFrom stats runif
#' @examples
#' set.seed(42)
#' x <- rlogSBPL(500, m = 10, sigma = 0.35, a = 1.2, b = 2.0, c = 1.0)
#' hist(x, breaks = 20, probability = TRUE)
#' @export
rlogSBPL <- function(n, m = 1, sigma = 1, a = 1, b = 1, c = 0) {
  if (length(n) > 1) n <- length(n)
  qlogSBPL(runif(n), m = m, sigma = sigma, a = a, b = b, c = c)
}

#' Modes and Anti-Mode of the Log-SBPL Distribution (Theorem 3)
#'
#' Computes the interior mode(s) and the anti-modal valley of the Log-SBPL distribution.
#'
#' @param m Threshold parameter (\eqn{m > 0}).
#' @param sigma Scale parameter (\eqn{\sigma > 0}).
#' @param a Branch scale asymmetry parameter (\eqn{a > 0}).
#' @param b Tail-decay shape parameter (\eqn{b > 0}).
#' @param c Valley/cusp shape parameter (\eqn{c > -1}).
#'
#' @return A list indicating the morphological regime and exact mode coordinates.
#' @importFrom stats uniroot
#' @examples
#' mlogSBPL(m = 10, sigma = 0.35, a = 1.2, b = 2.0, c = 1.0)
#' @export
mlogSBPL <- function(m = 1, sigma = 1, a = 1, b = 1, c = 0) {
  if (c <= 0) {
    return(list(regime = "Unimodal", mode = m, anti_mode = NA))
  }
  
  # Lower mode x_mod1 in (0, m): b * a^b * u1^b - sigma * u1 - c = 0
  f_u1 <- function(u) b * (a^b) * (u^b) - sigma * u - c
  upper_u1 <- max(10, ((c + sigma) / (b * a^b))^(1 / b) * 3 + 5)
  u1 <- uniroot(f_u1, lower = 0, upper = upper_u1)$root
  x_mod1 <- m * exp(-sigma * u1)
  
  # Upper mode x_mod2 in (m, Inf): b * a^(-b) * v2^b + sigma * v2 - c = 0
  f_v2 <- function(v) b * (a^(-b)) * (v^b) + sigma * v - c
  upper_v2 <- max(10, (c / (b * a^(-b)))^(1 / b) * 2 + 5)
  v2 <- uniroot(f_v2, lower = 0, upper = upper_v2)$root
  x_mod2 <- m * exp(sigma * v2)
  
  list(regime = "Bimodal", lower_mode = x_mod1, anti_mode = m, upper_mode = x_mod2)
}

#' Ordinary Moments of the Log-SBPL Distribution (Theorem 4)
#'
#' Computes the \eqn{r}-th ordinary moment \eqn{E[X^r]} using exact existence criteria,
#' closed-form rational formulas for \eqn{b = 1}, and quadrature for \eqn{b > 1}.
#'
#' @param r Integer moment order (\eqn{r \in \mathbb{Z} \setminus \{0\}}).
#' @param m Threshold parameter (\eqn{m > 0}).
#' @param sigma Scale parameter (\eqn{\sigma > 0}).
#' @param a Branch scale asymmetry parameter (\eqn{a > 0}).
#' @param b Tail-decay shape parameter (\eqn{b > 0}).
#' @param c Valley/cusp shape parameter (\eqn{c > -1}).
#'
#' @return Numeric value of the \eqn{r}-th ordinary moment (or \code{Inf} if it diverges).
#' @importFrom stats integrate
#' @examples
#' elogSBPL(r = 1, m = 10, sigma = 0.12, a = 1.2, b = 1.0, c = 1.0)
#' elogSBPL(r = 2, m = 10, sigma = 0.35, a = 1.2, b = 2.0, c = 1.0)
#' @export
elogSBPL <- function(r = 1, m = 1, sigma = 1, a = 1, b = 1, c = 0) {
  if (any(m <= 0) || any(sigma <= 0) || any(a <= 0) || any(b <= 0) || any(c <= -1)) {
    warning("Parameters must satisfy m > 0, sigma > 0, a > 0, b > 0, and c > -1.")
    return(NaN)
  }
  if (r == 0) return(1)
  
  if (b < 1) return(Inf)
  if (b == 1 && (r <= -a / sigma || r >= 1 / (a * sigma))) return(Inf)
  
  # Closed-form rational formula for b == 1
  if (b == 1) {
    c1 <- c + 1
    denom_a <- a^c1 + a^(-c1)
    t1 <- (a^c1) / ((1 - r * a * sigma)^c1)
    t2 <- (a^(-c1)) / ((1 + r * sigma / a)^c1)
    return((m^r / denom_a) * (t1 + t2))
  }
  
  
#  High-precision numerical integration for b > 1
  
  int_l <- integrate(function(x) (x^r) * dlogSBPL(x, m, sigma, a, b, c),
                     lower = 0, upper = m, rel.tol = 1e-10)$value
  int_r <- integrate(function(x) (x^r) * dlogSBPL(x, m, sigma, a, b, c),
                     lower = m, upper = Inf, rel.tol = 1e-10)$value
  int_l + int_r
}
#' Summary Characteristics of the Log-SBPL Distribution (Corollary 1)
#'
#' Computes the population mean, variance, skewness, and kurtosis of the Log-SBPL distribution.
#'
#' @param m Threshold parameter (\eqn{m > 0}).
#' @param sigma Scale parameter (\eqn{\sigma > 0}).
#' @param a Branch scale asymmetry parameter (\eqn{a > 0}).
#' @param b Tail-decay shape parameter (\eqn{b > 0}).
#' @param c Valley/cusp shape parameter (\eqn{c > -1}).
#'
#' @return A list with components \code{mean}, \code{variance}, \code{skewness}, and \code{kurtosis}.
#' @examples
#' slogSBPL(m = 10, sigma = 0.12, a = 1.2, b = 1.0, c = 1.0)
#' slogSBPL(m = 10, sigma = 0.35, a = 1.2, b = 2.0, c = 1.0)
#' @export
slogSBPL <- function(m = 1, sigma = 1, a = 1, b = 1, c = 0) {
  m1 <- elogSBPL(1, m, sigma, a, b, c)
  m2 <- elogSBPL(2, m, sigma, a, b, c)
  m3 <- elogSBPL(3, m, sigma, a, b, c)
  m4 <- elogSBPL(4, m, sigma, a, b, c)
  var_x  <- if (is.finite(m2)) m2 - m1^2 else Inf
  skew_x <- if (is.finite(m3)) (m3 - 3 * m1 * m2 + 2 * m1^3) / (var_x^1.5) else NA
  kurt_x <- if (is.finite(m4)) (m4 - 4 * m1 * m3 + 6 * (m1^2) * m2 - 3 * m1^4) / (var_x^2) else NA
  list(mean = m1, variance = var_x, skewness = skew_x, kurtosis = kurt_x)
}
#' PDF of the Ratio of Two Independent Log-SBPL Variables (Theorem 5)
#'
#' Evaluates the PDF of \eqn{I = X_2 / X_1} for independent Log-SBPL random variables.
#'
#' @param z Numeric vector of positive ratio values (\eqn{z > 0}).
#' @param m1,sigma1,a1,b1,c1 Parameters of the denominator variable \eqn{X_1}.
#' @param m2,sigma2,a2,b2,c2 Parameters of the numerator variable \eqn{X_2}.
#'
#' @return Numeric vector of PDF values for the ratio \eqn{I}.
#' @importFrom stats integrate
#' @examples
#' dratio_logSBPL(c(0.9, 1.05, 1.3), 10, 0.25, 1.1, 2.0, 1.0, 11, 0.28, 0.9, 2.2, 1.2)
#' @export
dratio_logSBPL <- function(z, m1, sigma1, a1, b1, c1, m2, sigma2, a2, b2, c2) {
  sapply(z, function(zi) {
    if (is.na(zi)) return(NA_real_)
    if (zi <= 0) return(0)
    integrate(function(x) x * dlogSBPL(zi * x, m2, sigma2, a2, b2, c2) *
                dlogSBPL(x, m1, sigma1, a1, b1, c1),
              lower = 0, upper = Inf, rel.tol = 1e-8)$value
  })
}
#' CDF of the Ratio of Two Independent Log-SBPL Variables (Theorem 5)
#'
#' Evaluates the CDF of \eqn{I = X_2 / X_1} for independent Log-SBPL random variables.
#'
#' @param z Numeric vector of positive ratio values (\eqn{z > 0}).
#' @param m1,sigma1,a1,b1,c1 Parameters of the denominator variable \eqn{X_1}.
#' @param m2,sigma2,a2,b2,c2 Parameters of the numerator variable \eqn{X_2}.
#'
#' @return Numeric vector of CDF values for the ratio \eqn{I}.
#' @importFrom stats integrate
#' @examples
#' pratio_logSBPL(c(0.8, 1.0, 1.2), 10, 0.25, 1.1, 2.0, 1.0, 11, 0.28, 0.9, 2.2, 1.2)
#' @export
pratio_logSBPL <- function(z, m1, sigma1, a1, b1, c1, m2, sigma2, a2, b2, c2) {
  sapply(z, function(zi) {
    if (is.na(zi)) return(NA_real_)
    if (zi <= 0) return(0)
    integrate(function(x) plogSBPL(zi * x, m2, sigma2, a2, b2, c2) *
                dlogSBPL(x, m1, sigma1, a1, b1, c1),
              lower = 0, upper = Inf, rel.tol = 1e-8)$value
  })
}
#' Summary Characteristics of the Ratio I = X2 / X1 (Theorem 5)
#'
#' Computes the mean, variance, skewness, and kurtosis of the ratio \eqn{I = X_2 / X_1}
#' of two independent Log-SBPL variables.
#'
#' @param m1,sigma1,a1,b1,c1 Parameters of the denominator variable \eqn{X_1}.
#' @param m2,sigma2,a2,b2,c2 Parameters of the numerator variable \eqn{X_2}.
#'
#' @return A list with components \code{mean}, \code{variance}, \code{skewness}, and \code{kurtosis}.
#' @examples
#' sratio_logSBPL(10, 0.10, 1.2, 1.0, 1.0, 12, 0.12, 0.9, 1.0, 0.8)
#' @export
sratio_logSBPL <- function(m1, sigma1, a1, b1, c1, m2, sigma2, a2, b2, c2) {
  mr <- sapply(1:4, function(r) {
    elogSBPL(r, m2, sigma2, a2, b2, c2) * elogSBPL(-r, m1, sigma1, a1, b1, c1)
  })
  var_i  <- if (is.finite(mr[2])) mr[2] - mr[1]^2 else Inf
  skew_i <- if (is.finite(mr[3])) (mr[3] - 3 * mr[1] * mr[2] + 2 * mr[1]^3) / (var_i^1.5) else NA
  kurt_i <- if (is.finite(mr[4])) (mr[4] - 4 * mr[1] * mr[3] + 6 * (mr[1]^2) * mr[2] - 3 * mr[1]^4) / (var_i^2) else NA
  list(mean = mr[1], variance = var_i, skewness = skew_i, kurtosis = kurt_i)
}
#' Goodness-of-Fit EDF Statistics for the Log-SBPL Distribution
#'
#' Computes the Kolmogorov-Smirnov (KS), Anderson-Darling (AD), and Cramer-von Mises (CVM)
#' empirical distribution function test statistics.
#'
#' @param x Numeric vector of positive sample observations.
#' @param m,sigma,a,b,c Parameters of the fitted Log-SBPL distribution.
#'
#' @return Named numeric vector with elements \code{KS}, \code{AD}, and \code{CVM}.
#' @examples
#' set.seed(42)
#' x <- rlogSBPL(100, m = 10, sigma = 0.35, a = 1.2, b = 2.0, c = 1.0)
#' calc_gof_SBPL(x, m = 10, sigma = 0.35, a = 1.2, b = 2.0, c = 1.0)
#' @export
calc_gof_SBPL <- function(x, m, sigma, a, b, c) {
  u <- sort(plogSBPL(x, m = m, sigma = sigma, a = a, b = b, c = c))
  u <- pmin(pmax(u, 1e-12), 1 - 1e-12)
  n <- length(u)
  i <- seq_len(n)
  ks  <- max(pmax(i / n - u, u - (i - 1) / n))
  ad  <- -n - mean((2 * i - 1) * (log(u) + log(1 - rev(u))))
  cvm <- 1 / (12 * n) + sum((u - (2 * i - 1) / (2 * n))^2)
  c(KS = ks, AD = ad, CVM = cvm)
}
#' Profile Multi-Start Maximum Likelihood Estimation for Log-SBPL
#'
#' Estimates the five parameters \eqn{(m, \sigma, a, b, c)} of the Log-SBPL
#' distribution by maximum likelihood using a multi-start profile optimization scheme
#' (Nelder-Mead followed by box-constrained L-BFGS-B) and computes information criteria
#' (AICc, AIC, BIC, HQIC) alongside parametric bootstrap goodness-of-fit tests.
#'
#' @param x Numeric vector of positive sample observations (\eqn{x_i > 0}).
#' @param B_boot Integer number of parametric bootstrap replications (default \code{2000}; set \code{0} to skip).
#' @param seed Optional integer random seed.
#'
#' @return A list containing \code{par}, \code{logLik}, \code{AICc}, \code{AIC}, \code{BIC}, \code{HQIC}, \code{GOF}, and \code{p_values}.
#' @importFrom stats optim median quantile runif sd
#' @examples
#' set.seed(42)
#' x <- rlogSBPL(120, m = 10, sigma = 0.35, a = 1.2, b = 2.0, c = 1.0)
#' fit <- mle_logSBPL(x, B_boot = 100)
#' print(fit$par)
#' @export
mle_logSBPL <- function(x, B_boot = 2000, seed = 42) {
  if (!is.null(seed)) set.seed(seed)
  x <- x[is.finite(x) & x > 0]
  n <- length(x)
  med  <- median(x)
  sd_l <- sd(log(x))
  if (!is.finite(sd_l) || sd_l <= 0) sd_l <- 0.5

  eps_m <- max(2e-3, 0.015 * sd_l * med)
  low <- c(min(x) * 0.7, 0.01, 0.1, 0.15, -0.85)
  upp <- c(max(x) * 1.3, 10.0, 10.0, 8.0, 6.0)
  
  
  nll <- function(par) {
    if (any(par <= low) || any(par >= upp)) return(1e12)
    if (par[5] != 0 && any(abs(x - par[1]) < eps_m)) return(1e12)
    val <- -sum(dlogSBPL(x, m = par[1], sigma = par[2], a = par[3],
                         b = par[4], c = par[5], log = TRUE))
    if (is.finite(val)) val else 1e12
  }
  
  mq <- as.numeric(quantile(x, probs = c(0.35, 0.50, 0.65)))
  starts <- list(
    c(med,   sd_l,       1.0, 1.0,  0.0),
    c(med,   sd_l * 0.8, 1.0, 0.8, -0.3),
    c(mq[1], sd_l * 0.7, 1.3, 1.8,  1.0),
    c(mq[2], sd_l * 0.7, 1.0, 2.0,  1.2),
    c(mq[3], sd_l * 0.7, 0.7, 1.8,  1.0)
  )
  best <- list(value = Inf, par = c(med, sd_l, 1.0, 1.0, 0.0))
  for (st in starts) {
    st_in <- pmin(pmax(st, low + 1e-5), upp - 1e-5)
    r_nm <- tryCatch(
      optim(st_in, nll, method = "Nelder-Mead", control = list(maxit = 5000)),
      error = function(e) NULL
    )
    cand <- if (!is.null(r_nm) && is.finite(r_nm$value)) r_nm$par else st_in
    cand <- pmin(pmax(cand, low + 1e-5), upp - 1e-5)
    r_bf <- tryCatch(
      optim(cand, nll, method = "L-BFGS-B", lower = low, upper = upp, control = list(maxit = 5000)),
      error = function(e) NULL
    )
    if (!is.null(r_bf) && is.finite(r_bf$value) && r_bf$value < best$value) {
      best <- r_bf
    }
  }
  par_hat <- unname(best$par)
  names(par_hat) <- c("m", "sigma", "a", "b", "c")
  ll_hat <- -best$value
  
 # Information criteria (k = 5)
  
  aic  <- 10 - 2 * ll_hat
  aicc <- aic + (2 * 5 * 6) / max(1, n - 5 - 1)
  bic  <- 5 * log(n) - 2 * ll_hat
  hqic <- 10 * log(log(n)) - 2 * ll_hat
  gof_obs <- calc_gof_SBPL(x, par_hat[1], par_hat[2], par_hat[3], par_hat[4], par_hat[5])
  if (B_boot > 0) {
    boot_mat <- replicate(B_boot, {
      xb <- qlogSBPL(runif(n), m = par_hat[1], sigma = par_hat[2], a = par_hat[3],
                     b = par_hat[4], c = par_hat[5])
      calc_gof_SBPL(xb, par_hat[1], par_hat[2], par_hat[3], par_hat[4], par_hat[5])
    })
    p_vals <- c(
      p_KS  = mean(boot_mat["KS", ]  >= gof_obs["KS"]),
      p_AD  = mean(boot_mat["AD", ]  >= gof_obs["AD"]),
      p_CVM = mean(boot_mat["CVM", ] >= gof_obs["CVM"])
    )
  } else {
    p_vals <- c(p_KS = NA_real_, p_AD = NA_real_, p_CVM = NA_real_)
  }
  list(
    par = par_hat,
    logLik = ll_hat,
    AICc = aicc,
    AIC = aic,
    BIC = bic,
    HQIC = hqic,
    GOF = gof_obs,
    p_values = p_vals
  )
}