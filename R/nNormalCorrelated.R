#' Find the distribution of correlated trials for differences in means
#'
#' `nNormalCorrelated()` finds the multivariate normal distribution for
#' correlated 2-sample trials of the differences in means of normally-distrubted
#' variables with known variance, and returns a list of elements that can be
#' passed to `gsDesign()`.
#'
#' The null hypothesis for each trial is: \deqn{H_0 : μ_1 - μ_2 \leq
#' \varepsilon} against alternative \deqn{H_1 : μ_1 - μ_2 > \varepsilon.}
#'
#' If \eqn{\varepsilon < 0}, this corresponds to a non-inferiority test with
#' margin \eqn{-\varepsilon}. If \eqn{\varepsilon = 0}, then this corresponds to
#' a superiority test. In the rare cases when \eqn{\varepsilon > 0}, this
#' corresponds to a super-superiority test.
#'
#' This sample size calculation assumes that the covariance matrix under
#' experimental and control arms is known. See Kieser
#' [(2020, equation 3.5)](https://doi.org/10.1007/978-3-030-49528-2).
#'
#' Parameters `delta1`, `beta` and `delta0` are all recycled to a common length.
#' The `vcov1` and `vcov2` parameters should be square with rows and columns
#' equal to this common length. Matching between parameters is by position;
#' names are not considered, but may be returned.
#'
#' @param delta1 Difference between sample means under the alternative
#'   hypothesis.
#' @param vcov1 Covariance matrix of outcome for a single patient in the
#'   experimental arm.
#' @param vcov2 Covariance matrix of outcome for a single patient in the control
#'   arm. If `NULL` (default), use the same covariance matrix as the
#'   experimental arm (i.e. `vcov1`).
#' @param alpha One-sided type I error. Two-sided tests are not supported with
#'   this function.
#' @param beta Type II error for each outcome.
#' @param ratio Randomisation ratio of experimental group compared to control.
#' @param delta0 Difference between sample means under the null hypothesis.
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
#'   \item{`vcov1`}{The variance-covariance matrix of the outcome in the
#'      experimental group, as input.}
#'   \item{`vcov2`}{The variance-covariance matrix of the outcome in the control
#'      group, as input.}
#'   \item{`delta1`}{The difference in means between experimental and control
#'      group under the alternative hypothesis, as input.}
#'   \item{`delta0`}{The difference in means between experimental and control
#'      group under the null hypothesis, as input.}
#'   \item{`alt_mean`}{The mean of the (non-standardised) test statistic
#'      \eqn{μ_1 - μ_2 - δ_0} under the alternative hypothesis.}
#'   \item{`alt_vcov`}{(matrix column) The variance-covariance matrix of the
#'      test statistic in `alt_mean` under the alternative hypothesis.}
#'
#' @export
#'
#' @references
#'
#' - Kieser, M. (2020) Methods and Applications of Sample Size Calculation and
#' Recalculation in Clinical Trials. Cham: Springer International Publishing
#' (Springer Series in Pharmaceutical Statistics). Available at:
#' [https://doi.org/10.1007/978-3-030-49528-2]().
#'
#' @importFrom cli cli_abort
#' @importFrom tibble tibble
#' @importFrom vctrs vec_recycle
#' @importFrom stats qnorm
nNormalCorrelated <- function(
    delta1 = c(0.2, 0.2),
    vcov1 = diag(nrow = length(delta1)),
    vcov2 = NULL,
    alpha = 0.025,
    beta = 0.1,
    ratio = 1,
    delta0 = c(0, 0)) {
  K <- length(delta1)

  beta <- vec_recycle(beta, K)
  delta0 <- vec_recycle(delta0, K)

  check_covariance(vcov1)
  if (is.null(vcov2)) {
    vcov2 <- vcov1
  } else {
    check_covariance(vcov2)
  }

  if (K != length(beta) || K != length(delta0) || K != nrow(vcov1) || K != nrow(vcov2)) {
    cli_abort(c(
      "{.var beta}, {.var delta0}, {.var vcov1} and {.var vcov2} must be conformable.",
      i = "{.var beta} has length {length(beta)}",
      i = "{.var delta0} has length {length(delta0)}",
      i = "{.var vcov1} has {nrow(vcov1)} row{?s}",
      i = "{.var vcov2} has {nrow(vcov2)} row{?s}"
    ))
  }

  alt_mean <- delta1 - delta0
  alt_vcov <- (1 + ratio) * vcov1 + (1 + ratio) * vcov2 / ratio

  se <- sqrt(diag(alt_vcov))
  std_diff <- alt_mean / se

  n <- ((qnorm(alpha, lower.tail = FALSE) + qnorm(beta, lower.tail = FALSE)) / std_diff)^2
  n1 <- n / (1 + ratio)
  n2 <- n * ratio / (1 + ratio)

  tibble(
    n = n,
    n1 = n1,
    n2 = n2,
    alpha = alpha,
    sided = 1, # alternative not yet handled
    beta = beta,
    Power = 1 - beta,
    vcov1 = vcov1,
    vcov2 = vcov2,
    delta1 = delta1,
    delta0 = delta0,
    alt_mean = alt_mean,
    alt_vcov = alt_vcov
  )
}
