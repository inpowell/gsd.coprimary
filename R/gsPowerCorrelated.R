#' Calculate power for a correlated fixed-sample design
#'
#' Given a vector of test statistic means under the one-sided alternative
#' hypothesis and an asymptotic covariance matrix, calculate the power to reject
#' the null hypothesis.
#'
#' This function considers a trial where the first \eqn{N_k} participants are
#' randomised to and assessed for outcome \eqn{k}. Thus, the means for outcomes
#' \eqn{k} and \eqn{k'} have \eqn{\min(N_k, N_{k'})} observations in common, and
#' may accordingly be correlated.
#'
#' @param N Total sample size (experimental + control) for each outcome.
#'   Recycled to length of `alt_mean`.
#' @param alt_mean Mean of test statistics under the alternative hypothesis.
#' @param alt_vcov Asymptotic variance-covariance matrix for test statistics
#'   under the alternative hypothesis. Will internally be divided by `N`.
#' @param alpha Type I error for null hypothesis rejection.
#'
#' @export
#'
#' @importFrom mvtnorm pmvnorm
#' @importFrom purrr rep_along
#' @importFrom stats qnorm cov2cor
fsPowerCorrelated <- function(N, alt_mean, alt_vcov, alpha = 0.025) {
  K <- length(alt_mean)
  N <- vec_recycle(N, K)

  test_mean <- alt_mean
  test_vcov <- alt_vcov / outer(N, N, pmax) # Hadamard division
  bounds <- qnorm(alpha, lower.tail = FALSE)

  test_sd <- sqrt(diag(test_vcov))
  test_corr <- cov2cor(test_vcov)
  test_std <- test_mean / test_sd

  pmvnorm(lower = bounds, upper = Inf, mean = test_std, sigma = test_corr)
}

#' Calculate power for a correlated group-sequential design
#'
#' Given a list of group-sequential design objects from [gsDesign::gsDesign()],
#' and the mean and covariance of the fixed-sample test statistics under the
#' alternative hypothesis, calculate the probability that the null hypothesis is
#' rejected.
#'
#' All designs are assumed to have interim analyses at the same timepoints.
#' However, for purely numerical reasons, it is the responsibility of the user
#' to ensure the sample sizes are the same in each design.
#'
#' @param designs A list of group-sequential designs from [gsDesign::gsDesign()]
#'   with equal information time vectors.
#' @param alt_mean The asymptotic mean of the standardised differences
#'   corresponding to each design under the alternative hypothesis.
#' @param alt_vcov The covariance matrix of the standardised differences
#'   corresponding to each design, under the alternative hypothesis. For total
#'   sample size \eqn{N}, we assume \eqn{\sqrt{N}(\Delta - \mu) \to
#'   \mathcal{N}(0, \Sigma)}, where \eqn{\Delta} is a vector of standardised
#'   difference estimates \eqn{\mu} is `alt_mean` and \eqn{\Sigma} is
#'   `alt_vcov`. Under the null hypothesis, the diagonal elements of the
#'   asymptotic variance of \eqn{\Delta} are 1 and the mean is the zero vector.
#'
#' @param framework The framework under which to reject the null hypothesis when
#'   efficacy bounds are crossed at interim analyses. When "simultaneous" (the
#'   default), all efficacy bounds must be crossed at the same interim analysis
#'   to reject the null hypothesis. When "cumulative", once an outcome's
#'   efficacy bound has been crossed, the specific null hypothesis is
#'   permanently rejected and only the remaining outcomes are assessed at later
#'   analyses.
#'
#' @export
#'
#' @importFrom cli cli_abort
#' @importFrom dplyr filter
#' @importFrom mvtnorm pmvnorm GenzBretz
#' @importFrom purrr map map2 map_lgl map_dbl attr_getter
#' @importFrom stats cov2cor
gsPowerCorrelated <- function(designs, alt_mean, alt_vcov, framework = c("simultaneous", "cumulative")) {
  timing <- designs[[1]]$timing
  if (any(map_lgl(designs, \(x) !isTRUE(all.equal(x$timing, timing))))) {
    cli_abort("All designs must have equal {.var timing} points")
  }

  framework <- match.arg(framework)

  k <- length(timing)
  j <- length(designs)

  N <- unlist(map(designs, \(x) x$n.I))

  idx_outcome <- rep(seq_along(alt_mean), each = k)
  times <- rep(timing, times = j)
  idx_times <- rep(seq_len(k), times = j)

  tests_vcov <- (1 / outer(N, N, pmax)) * alt_vcov[idx_outcome, idx_outcome] # sic elementwise multiplication
  tests_sd <- sqrt(diag(tests_vcov))
  tests_corr <- cov2cor(tests_vcov)

  tests_std <- alt_mean[idx_outcome] / tests_sd

  # Efficacy and futility bounds
  futility <- do.call(cbind, map(designs, c('lower', 'bound')))
  efficacy <- do.call(cbind, map(designs, c('upper', 'bound')))

  # Regions where the null hypothesis is rejected
  subregions <- list_subregions(futility, efficacy, framework = framework)
  rejections <- subregions[subregions$reject,]

  # Probabilities of rejecting the null hypothesis
  get_prob <- function(lower, upper) {
    repeat {
      # For extreme tail probabilities, GenzBretz can return NaN -- use repeat
      # to confirm that tail probability is small. See
      # https://stackoverflow.com/a/78460790
      ret <- pmvnorm(
        as.vector(lower), as.vector(upper),
        mean = tests_std, corr = tests_corr,
        keepAttr = TRUE,
        algorithm = GenzBretz(
          maxpts = getOption('gsdcpmy.power.maxpts', 25000),
          abseps = getOption('gsdcpmy.power.abseps', 1e-6) / sqrt(length(rejections))
        )
      )
      if (is.finite(ret)) return(ret)
    }
  }

  integrals <- map2(rejections$lower, rejections$upper, get_prob)

  structure(
    sum(unlist(integrals)),
    error = sqrt(crossprod(map_dbl(integrals, attr_getter('error'))))
  )
}

#' Find expected sample size under given mean and covariance
#'
#' For a given set of designs, find the expected sample size if the true
#' distribution of the test statistics has a given mean and covariance. This can
#' be used to test the expected sample size under the null hypothesis, the
#' alternative hypothesis, or any other scenarios.
#'
#' @param designs List of designs, as output by [gsDesignCorrelated()].
#' @param mean Vector of outcome means to calculate expected sample size for;
#'   one for each outcome in the order of `designs`.
#' @param vcov Covariance matrix for expected sample size calculation;
#'   conformable to `mean`.
#' @param framework Framework for early rejection of the null hypothesis. By
#'   default, surmised from the attributes of `designs`.
#'
#' @returns The expected number of participants for the trial to reach a
#'   conclusion.
#' @export
gsNCorrelated <- function(designs, mean, vcov, framework = NULL) {
  timing <- designs[[1]]$timing
  if (any(map_lgl(designs, \(x) !isTRUE(all.equal(x$timing, timing))))) {
    cli_abort("All designs must have equal {.var timing} points")
  }

  if (missing(framework)) {
    framework <- attr(designs, "framework")
  }

  framework <- match.arg(framework, choices = c("simultaneous", "cumulative"))

  k <- length(timing)
  j <- length(designs)

  N <- unlist(map(designs, \(x) x$n.I))

  idx_outcome <- rep(seq_along(mean), each = k)
  times <- rep(timing, times = j)
  idx_times <- rep(seq_len(k), times = j)

  tests_vcov <- (1 / outer(N, N, pmax)) * vcov[idx_outcome, idx_outcome] # sic elementwise multiplication
  tests_sd <- sqrt(diag(tests_vcov))
  tests_corr <- cov2cor(tests_vcov)

  tests_std <- mean[idx_outcome] / tests_sd

  # Efficacy and futility bounds
  futility <- do.call(cbind, map(designs, c('lower', 'bound')))
  efficacy <- do.call(cbind, map(designs, c('upper', 'bound')))

  # Regions where the trial finishes
  subregions <- list_subregions(futility, efficacy, framework = framework)

  # Probabilities of rejecting the null hypothesis
  get_prob <- function(lower, upper) {
    repeat {
      # For extreme tail probabilities, GenzBretz can return NaN -- use repeat
      # to confirm that tail probability is small. See
      # https://stackoverflow.com/a/78460790
      ret <- pmvnorm(
        as.vector(lower), as.vector(upper),
        mean = tests_std, corr = tests_corr,
        keepAttr = TRUE,
        algorithm = GenzBretz(
          maxpts = getOption('gsdcpmy.power.maxpts', 25000),
          abseps = getOption('gsdcpmy.power.abseps', 1e-6) / sqrt(length(designs))
        )
      )
      if (is.finite(ret)) return(ret)
    }
  }

  subregions$p <- map2(subregions$lower, subregions$upper, get_prob)

  subregions$N <- N[idx_outcome == 1L][subregions$stage]
  EN <- weighted.mean(subregions$N, w = unlist(subregions$p))
  return(EN)
}

#' Identify all hypothesis acceptance and rejection regions
#'
#' `list_subregions()` partitions the test statistic parameter space into
#' exhaustive and mutually exclusive axis-aligned regions. Along with the lower
#' and upper bounds for each region, the function returns which regions
#' correspond to acceptance or rejection of the null hypothesis, and which
#' analysis the conclusion could be arrived at.
#'
#' @param futility,efficacy A matrix of futility and efficacy bounds
#'   (respectively), with each row corresponding to an analysis, and each column
#'   corresponding to an outcome, with later rows indicating later analyses.
#' @param framework The framework used to reject or continue to the next
#'   timepoint
#'
#' @returns A tibble, with the following columns: \describe{
#'
#'  \item{lower}{(List) Matrix of lower bounds of the region, shaped as for input
#'  `futility`. Must be flattened e.g. with [as.vector()] before use with
#'  [pmvnorm()][mvtnorm::pmvnorm()].}
#'  \item{upper}{(List) Matrix of upper bounds of the region, as for `lower`.}
#'  \item{stage}{(Integer) Analysis number at which the null hypothesis is accepted or
#'  rejected in this region}
#'  \item{reject}{(Logical) Whether the null hypothesis is rejected (TRUE) or accepted
#'  (FALSE) in this region.}
#'
#' }
#'
#' @keywords internal
#' @importFrom cli cli_abort
#' @importFrom purrr list_transpose
#' @importFrom tibble as_tibble
list_subregions <- function(futility, efficacy, framework) {

  if (ncol(futility) != ncol(efficacy)) {
    cli_abort(c(
      '{.var futility} and {.var efficacy} must have the same number of columns',
      i = 'Number of columns should be number of outcomes'
    ))
  }
  n_outcomes <- ncol(futility)

  if (nrow(futility) != nrow(efficacy)) {
    cli_abort(c(
      '{.var futility} and {.var efficacy} must have the same number of rows',
      i = 'Number of rows should be number of analyses'
    ))
  }
  n_analyses <- nrow(futility)

  if (!isTRUE(all.equal(futility[n_analyses,], efficacy[n_analyses,]))) {
    cli_abort('{.var futility} and {.var efficacy} bounds must be equal at final analysis')
  }

  lower <- matrix(-Inf, nrow = n_analyses, ncol = n_outcomes)
  upper <- matrix(Inf, nrow = n_analyses, ncol = n_outcomes)
  reject <- rep(NA, n_outcomes)
  stage <- 0L

  regions <- .list_subregions(futility, efficacy, framework, lower, upper, reject, stage)

  as_tibble(list_transpose(regions))
}

# Recursive implementation for list_subregions
.list_subregions <- function(
    futility,
    efficacy,
    framework = c("simultaneous", "cumulative"),
    lower, upper, reject, stage) {
  n_analyses <- nrow(futility)
  n_outcomes <- ncol(futility)

  # Base case (i) - any outcome's null hypothesis should be accepted
  if (isTRUE(any(!reject))) {
    return(list(list(
      lower = lower,
      upper = upper,
      stage = stage,
      reject = FALSE
    )))
  }

  # Base case (ii) - all outcomes' null hypotheses can be rejected
  if (isTRUE(all(reject))) {
    return(list(list(
      lower = lower,
      upper = upper,
      stage = stage,
      reject = TRUE
    )))
  }

  # Recursive case - split into subregions
  next_stage <- stage + 1L
  if (next_stage < n_analyses) {
    next_rejects <- as.matrix(expand.grid(replicate(n_outcomes, c(FALSE, NA, TRUE), simplify = FALSE)))
  } else {
    next_rejects <- as.matrix(expand.grid(replicate(n_outcomes, c(FALSE, TRUE), simplify = FALSE)))
  }

  ret <- list()

  for (branch in seq_len(nrow(next_rejects))) {
    next_reject <- next_rejects[branch,]
    child_lower <- lower
    child_upper <- upper

    # Futile regions
    futile <- next_reject %in% FALSE
    child_lower[next_stage, futile] <- -Inf
    child_upper[next_stage, futile] <- futility[next_stage, futile]

    # Continuation regions
    continue <- next_reject %in% NA
    child_lower[next_stage, continue] <- futility[next_stage, continue]
    child_upper[next_stage, continue] <- efficacy[next_stage, continue]

    # Efficacious regions
    efficacious <- next_reject %in% TRUE
    child_lower[next_stage, efficacious] <- efficacy[next_stage, efficacious]
    child_upper[next_stage, efficacious] <- Inf

    stopifnot(all(futile | continue | efficacious))

    # Determine overall rejection status based on framework
    framework_reject <- switch(
      framework,
      "simultaneous" = reject_simultaneous(next_reject, reject),
      "cumulative" =   reject_cumulative(next_reject, reject)
    )

    ret <- c(ret, Recall(futility, efficacy, framework, child_lower, child_upper, framework_reject, next_stage))
  }

  return(ret)
}

# Rejection rules ---------------------------------------------------------

# Each of the reject_* functions has the signature function(current_rejections,
# past_rejections) where both arguments are logical vectors, and returns a
# vector for each outcome which is TRUE if the marginal null hypothesis could be
# rejected, FALSE if it must be accepted, and NA if trial must continue to next
# interim analysis.

#' Rejects null hypothesis if all efficacy bounds are crossed at the current
#' timepoint
#' @keywords internal
reject_simultaneous <- function(current_rejections, past_rejections) {
  current_rejections
}

#' Rejects null hypothesis if all efficacy bounds have been crossed either now
#' or at previous timepoints
#' @keywords internal
reject_cumulative <- function(current_rejections, past_rejections) {
  ret <- current_rejections
  ret[past_rejections] <- TRUE
  ret
}
