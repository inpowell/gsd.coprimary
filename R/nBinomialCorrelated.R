#' Generate a normal approximation to correlated binomial trials
#'
#' `nBinomialCorrelated()` computes an approximate standardised normal
#' distribution for correlated 2-sample binomial trials, and returns a list of
#' elements that can be passed to `gsDesign`. In all cases, a higher probability
#' is assumed to be better.
#'
#' The null hypothesis for each trial is: \deqn{H_0 : p_1 - p_2 \leq
#' \varepsilon} against alternative \deqn{H_1 : p_1 - p_2 > \varepsilon.}
#'
#' If \eqn{\varepsilon < 0}, this corresponds to a non-inferiority test with
#' margin \eqn{-\varepsilon}. If \eqn{\varepsilon = 0}, then this corresponds to
#' a superiority test. In the rare cases when \eqn{\varepsilon > 0}, this
#' corresponds to a super-superiority test.
#'
#' The fixed-sample size required for as the `n.fix` argument to `gsDesign` is
#' calculated using the Farrington-Manning
#' [(1990)](https://doi.org/10.1002/sim.4780091208) method. Let \eqn{\hat\delta
#' = \hat{p}_1 - \hat{p}_2 - \delta_0} be the vector of estimated differences
#' from the null hypothesis, with estimated standard errors \eqn{\hat\sigma_0 /
#' \sqrt{N}} estimated from the Farrington-Manning method with total
#' sample size \eqn{N}, and \eqn{\hat\Delta = \hat\delta / \hat\sigma_0} (taking
#' division elementwise). Under the alternative hypothesis, the differences
#' \eqn{\hat\Delta} have asymptotic distribution
#'
#' \deqn{\sqrt{N} (\hat\Delta - \mathtt{alt\_mean}) \to N(\mathbf{0},
#' \mathtt{alt\_vcov}).}
#'
#' If `fix_sigma0` is true, then \eqn{\sigma_0} is treated as fixed instead of
#' estimated from \eqn{\hat{p}_1} and \eqn{\hat{p}_2}, and \eqn{\hat\Delta =
#' \hat\delta / \sigma_0}. This has a slight effect on `alt_vcov` as gradient
#' terms from \eqn{\sigma_0(\hat{p}_1, \hat{p}_2)} are not included in the delta
#' method.
#'
#' Parameters `p1`, `p2`, `beta` and `delta0` are all recycled to a common
#' length. The `correlation` parameter should be square with rows and columns
#' equal to this common length. Matching between parameters is by position;
#' names are not considered, but may be returned.
#'
#' @param p1 The event probabilities in the experimental group under the
#'   alternative hypothesis (one for each outcome).
#' @param p2 The event probabilities in the control group under the alternative
#'   hypothesis (one for each outcome).
#' @param correlation A square, symmetric matrix of correlations. See Warning.
#' @param alpha One-sided type I error. Two-sided tests are not supported with
#'   this function.
#' @param beta Type II error for each outcome.
#' @param delta0 The difference in probabilities (experimental - control) under
#'   the null hypothesis.
#' @param ratio Randomisation ratio of experimental group compared to control.
#' @param scale The scale of the test used. Currently only `"Difference"` is
#'   implemented.
#' @param ... Ignored.
#' @param tol Tolerance for checking correlation matrices are positive
#'   semi-definite.
#' @param fix_sigma0 Should variation from estimating `sigma0` under MLE be
#'   included in the delta method variance of standardised differences? See
#'   Details.
#'
#' @section Warning:
#'
#'   `correlation` is checked for basic properties of correlation matrices (one
#'   along diagonals, symmetric, and positive semi-definite). However, this
#'   function does NOT check if such correlations are admissible for the given
#'   marginal probabilities `p1` and `p2`. Checking this is exponential in the
#'   number of trials except in special cases. See, for example, Huber and Marić
#'   [(2019)](https://doi.org/10.1186/s40488-019-0091-5).
#'
#' @returns A data frame with the following columns:
#'
#'   \item{`n`}{A vector with total sample size required for each marginal
#'      trial specified}
#'   \item{`n1`}{A vector with sample size for group 1 (experimental) required
#'      for each marginal trial specified}
#'   \item{`n2`}{A vector with sample size for group 2 (control) required for
#'      each marginal trial specified}
#'   \item{`alpha`}{The type I error for each test, as input (always equal)}
#'   \item{`sided`}{Whether the test is one- or two-sided (NOTE: always 1)}
#'   \item{`beta`}{The marginal type II error for each test, as input}
#'   \item{`Power`}{The marginal power for each test}
#'   \item{`sigma0`}{The standard deviation of the treatment effect difference
#'      under the null hypothesis times `sqrt(n)`}
#'   \item{`sigma1`}{As for `sigma0`, except under the alternative hypothesis}
#'   \item{`p1`,`p2`}{Event probabilities under alternative hypothesis,
#'      as input}
#'   \item{`delta0`}{Differences in event probabilities under null hypothesis,
#'      as input}
#'   \item{`p10`, `p20`}{Event probabilities used for the null hypothesis
#'      corresponding to `p1` and `p2` respectively}
#'   \item{`alt_mean`}{The mean of the standardised test statistic
#'      `(p1 - p2 - delta0) / sigma0` under the alternative hypothesis}
#'   \item{`alt_vcov`}{(matrix column) The variance-covariance matrix of the
#'      standardised test statistic in `alt_mean` under the alternative
#'      hypothesis.}
#'
#' @export
#'
#' @references
#'
#'  - Farrington, C.P. and Manning, G. (1990) ‘Test statistics and sample size
#' formulae for comparative binomial trials with null hypothesis of non‐zero
#' risk difference or non‐unity relative risk’, Statistics in Medicine, 9(12),
#' pp. 1447–1454. Available at: [https://doi.org/10.1002/sim.4780091208]().
#'
#'  - Huber, M., Marić, N. Admissible Bernoulli correlations. J Stat Distrib
#' App 6, 2 (2019). [https://doi.org/10.1186/s40488-019-0091-5]()
#'
#' @importFrom cli cli_abort
#' @importFrom tibble tibble
#' @importFrom vctrs vec_recycle
#' @importFrom stats qnorm
nBinomialCorrelated <- function(p1, p2, correlation, alpha = 0.025, beta = 0.1, delta0 = 0, ratio = 1, scale = c("Difference"), ..., tol = 1e-8, fix_sigma0 = FALSE) {
  scale <- match.arg(scale)
  K <- length(p1) # Number of outcomes

  p1 <- vec_recycle(p1, K)
  p2 <- vec_recycle(p2, K)
  beta <- vec_recycle(beta, K)
  delta0 <- vec_recycle(delta0, K)

  if (K != length(p2) || K != length(delta0) || K != nrow(correlation)) {
    cli_abort(c(
      "{.var p1}, {.var p2}, {.var delta0} and {.var correlation} must be conformable.",
      i = "{.var p1} has length {length(p1)}",
      i = "{.var p2} has length {length(p2)}",
      i = "{.var delta0} has length {length(delta0)}",
      i = "{.var correlation} has {nrow(correlation)} row{?s}"
    ))
  }

  if (nrow(correlation) != ncol(correlation)) {
    cli_abort("{.var correlation} must be a square matrix.")
  }

  if (!isTRUE(all.equal(diag(correlation, names = FALSE), rep_len(1, K)))) {
    cli_abort("Diagonal entries of {.var correlation} must be 1.")
  }

  if (!isSymmetric(correlation)) {
    cli_abort("{.var correlation} must be symmetric.")
  }

  if (any(eigen(correlation, symmetric = TRUE, only.values = TRUE)$values < -tol)) {
    cli_abort("{.var correlation} must be positive semi-definite.")
  }

  # Farrington-Manning MLE probabilities under null hypothesis
  a <- 1 + ratio
  b <- -(1 + ratio + p1 + ratio * p2 + delta0 * (ratio + 2))
  c <- delta0^2 + delta0 * (2 * p1 + ratio + 1) + p1 + ratio * p2
  d <- -p1 * delta0 * (1 + delta0)

  v <- b^3 / (3 * a)^3 - b * c / (6 * a^2) + d / (2 * a)
  u <- sign(v) * sqrt(b^2 / (3 * a)^2 - c / (3 * a))
  w <- (base::pi + acos(v / u^3)) / 3

  p10 <- 2 * u * cos(w) - b / 3 / a
  p20 <- p10 - delta0

  # Sample size
  za <- qnorm(alpha, lower.tail = FALSE)
  zb <- qnorm(beta, lower.tail = FALSE)
  n1 <- (za * sqrt(p10 * (1 - p10) + p20 * (1 - p20) / ratio) +
           zb * sqrt(p1 * (1 - p1) + p2 * (1 - p2) / ratio))^2 /
    (p1 - p2 - delta0)^2
  n2 <- ratio * n1
  n <- n1 + n2

  # Null and alternative asymptotic variances
  sigma0 <- sqrt((1 + ratio) * (p10 * (1 - p10) + p20 * (1 - p20) / ratio))
  sigma1 <- sqrt((1 + ratio) * (p1 * (1 - p1) + p2 * (1 - p2) / ratio))

  # Mean of test statistic Z under alternative hypothesis
  Z <- (p1 - p2 - delta0) / sigma0

  # Calculate gradients of standardised differences
  if (fix_sigma0) {
    dZ_dp1 = 1 / sigma0
    dZ_dp2 = -1 / sigma0
  } else {
    # Gradients of null probabilities -- note as p10 and p20 differ by a
    # constant, dp10/dp1 = dp20/dp1. Found by implicit differentiation of
    # a p10^3 + b p10^2  + c p10 + d = 0
    dp0_dp1 <- (p10^2 - (2 * delta0 + 1) * p10 + delta0 * (1 + delta0)) /
      (3 * a * p10^2 + 2 * b * p10 + c)
    dp0_dp2 <- -ratio * p10 * (1 - p10) /
      (3 * a * p10^2 + 2 * b * p10 + c)

    dsigma0_dp1 <- ((1 - 2 * p10) + (1 - 2 * p20) / ratio) * (1 + ratio) / 2 / sigma0 * dp0_dp1
    dsigma0_dp2 <- ((1 - 2 * p10) + (1 - 2 * p20) / ratio) * (1 + ratio) / 2 / sigma0 * dp0_dp2

    dZ_dp1 = ( 1 - Z * dsigma0_dp1) / sigma0
    dZ_dp2 = (-1 - Z * dsigma0_dp2) / sigma0
  }

  gradient <- cbind(diag(dZ_dp1, nrow = K), diag(dZ_dp2, nrow = K))

  ### Calculate asymptotic variance from CLT + delta method
  # CLT on correlated Bernoulli variables as combined sample size N -> Inf:
  vcov12  <- matrix(0, nrow = 2 * K, ncol = 2 * K)
  v1 <- diag(sqrt((1 + ratio) * p1 * (1 - p1)), nrow = K)
  vcov12[1:K, 1:K] <- v1 %*% correlation %*% v1
  v2 <- diag(sqrt((1 + ratio) * p2 * (1 - p2) / ratio), nrow = K)
  vcov12[(K+1):(2*K), (K+1):(2*K)] <- v2 %*% correlation %*% v2

  # And now the delta method:
  vcov <- gradient %*% tcrossprod(vcov12, gradient)

  tibble(
    n = n,
    n1 = n1,
    n2 = n2,
    alpha = alpha,
    sided = 1, # alternative not yet handled
    beta = beta,
    Power = 1 - beta,
    sigma0 = sigma0,
    sigma1 = sigma1,
    p1 = p1,
    p2 = p2,
    delta0 = delta0,
    p10 = p10,
    p20 = p20,
    alt_mean = Z,
    alt_vcov = vcov
  )
}
