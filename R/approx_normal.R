#' Generate a normal approximation to correlated binomial trials
#'
#' `approx_normal()` computes an approximate standardised normal distribution
#' for correlated 2-sample binomial trials, and returns a list of elements that
#' can be passed to `gsDesign`. In _all_ cases, a higher probability is assumed
#' to be better.
#'
#' The null hypothesis for each trial is:
#'
#' \deqn{H_0 : p_1 - p_2 \leq \varepsilon}
#'
#' against alternative
#'
#' \deqn{H_1 : p_1 - p_2 > \varepsilon.}
#'
#' If \eqn{\varepsilon < 0}, this corresponds to a non-inferiority test with
#' margin \eqn{-\varepsilon}. If \eqn{\varepsilon = 0}, then this corresponds to
#' a superiority test. In the rare cases when \eqn{\varepsilon > 0}, this
#' corresponds to a super-superiority test. The standardised effect size for the
#' test statistics is calculated using Blackwelder's (1982) method, _unlike_ the
#' parent `gsDesign` package's `nNormal()` function, which uses the
#' Farrington-Manning (1990) method.
#'
#' @param p1 The event probability in the experimental group under the
#'   alternative hypothesis.
#' @param p2 The event probability in the control group under the alternative
#'   hypothesis.
#' @param delta0 The difference in probabilities (experimental - control) under
#'   the null hypothesis.
#' @param correlation A square, symmetric matrix of correlations. See Warning.
#' @param ratio Randomisation ratio of experimental group compared to control.
#'
#' @section Warning:
#'
#'   `correlation` is checked for basic properties of correlation matrices (one
#'   along diagonals, symmetric, and positive semi-definite). However, this
#'   function does NOT check if such correlations are admissible for the given
#'   marginal probabilities `p1` and `p2`. Checking this is exponential in the
#'   number of trials except in special cases. See, for example, [Huber and
#'   Marić (2019)](https://doi.org/10.1186/s40488-019-0091-5).
#'
#' @returns A list with 4 elements:
#'
#'  - `delta`: the difference in means of the normal test statistics under the
#'     alternative hypothesis, standardised to have variance 1 and correlation
#'     given below
#'  - `delta1`: the non-standardised risk difference under the alternative
#'     hypothesis
#'  - `delta0`: the non-standardised risk difference under the null hypothesis
#'  - `correlation`: the correlation of the normal test statistics with means
#'     `delta`
#'
#' @export
#'
#' @references
#'
#'  - Blackwelder, W.C. (1982) ‘“Proving the null hypothesis” in clinical
#' trials’, Controlled Clinical Trials, 3(4), pp. 345–353. Available at:
#' [https://doi.org/10.1016/0197-2456(82)90024-1]().
#'
#'  - Farrington, C.P. and Manning, G. (1990) ‘Test statistics and sample size
#' formulae for comparative binomial trials with null hypothesis of non‐zero
#' risk difference or non‐unity relative risk’, Statistics in Medicine, 9(12),
#' pp. 1447–1454. Available at: [https://doi.org/10.1002/sim.4780091208]().
#'
#'  - Huber, M., Marić, N. Admissible Bernoulli correlations. J Stat Distrib
#' App 6, 2 (2019). [https://doi.org/10.1186/s40488-019-0091-5]()
approx_normal <- function(p1, p2, delta0, correlation, ratio = 1) {
  check_correlation(correlation)
  delta1 <- p1 - p2

  sd1 <- sqrt(p1 * (1 - p1))
  sd2 <- sqrt(p2 * (1 - p2))

  sd1_M <- diag(sd1, nrow = length(sd1), ncol = length(sd1))
  sd2_M <- diag(sd2, nrow = length(sd2), ncol = length(sd2))

  Sigma <- (1 + ratio) * sd1_M %*% correlation %*% sd1_M +
    (1 + ratio) / ratio * sd2_M %*% correlation %*% sd2_M

  se <- sqrt(diag(Sigma))
  normcorr <- cov2cor(Sigma)

  delta <- (delta1 - delta0) / se
  if (any(nodiff <- delta == 0)) {
    cli_abort(
      message = "Every element of p1 - p2 must be different to delta0",
      class = "gsdcpmy_error_incompatible_value"
    )
  }

  list(
    delta = delta,
    delta1 = delta1,
    delta0 = delta0,
    correlation = normcorr
  )
}

check_correlation <- function(X) {
  if (!is.matrix(X)) {
    cli_abort(
      "Correlation must be a matrix",
      class = "gsdcpmy_error_correlation_matrix"
    )
  }

  if (any(diag(X) != 1)) {
    cli_abort(
      "Diagonals of a correlation matrix must be one",
      class = "gsdcpmy_error_correlation_diag"
    )
  }

  if (!isSymmetric(unname(X))) {
    cli_abort(
      "Correlation matrix must be symmetric",
      class = "gsdcpmy_error_correlation_symmetry"
    )
  }

  # Throw an error if Cholesky decomposition fails (test for positive
  # semi-definiteness)
  invisible(chol(X, pivot = FALSE))
}
