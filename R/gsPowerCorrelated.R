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
#' @importFrom purrr map map_lgl map_dbl attr_getter
#' @importFrom cli cli_abort
#' @importFrom mvtnorm pmvnorm GenzBretz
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
  futility <- unlist(map(designs, \(x) x$lower$bound))
  efficacy <- unlist(map(designs, \(x) x$upper$bound))

  if (!isTRUE(all.equal(futility[times == 1], efficacy[times == 1]))) {
    cli_abort("Efficacy and futility bounds at final analysis must be equal.")
  }

  # Regions where the null hypothesis is rejected
  rejections <- find_rejects(idx_outcome, timing, futility, efficacy, framework = framework)

  integrals <- map(rejections, function(bounds) pmvnorm(
    lower = bounds$lower, upper = bounds$upper,
    mean = tests_std, corr = tests_corr,
    keepAttr = TRUE,
    algorithm = GenzBretz(
      maxpts = getOption('gsdcpmy.power.maxpts', 25000),
      abseps = getOption('gsdcpmy.power.abseps', 1e-6) / sqrt(length(rejections))
    )
  ))

  structure(
    sum(unlist(integrals)),
    error = crossprod(map_dbl(integrals, attr_getter('error')))
  )
}

#' Find where the null hypothesis is rejected
#'
#' `find_rejects()` recurses over the test statistic parameter space to find
#' axis-aligned regions where the null hypothesis is rejected. At each
#' timepoint, one or more interim analyses takes place (one for each outcome
#' being formally tested).
#'
#' @param outcome A vector of outcome identifiers for each interim analysis
#' @param timing A vector of information times for each interim analysis
#' @param futility A vector of futility bounds for each interim analysis
#' @param efficacy A vector of efficacy bounds for each interim analysis
#' @param framework The framework used to reject or continue to the next
#'   timepoint
#' @param subregion Recursive parameter - which subregion are we searching for
#' @param past_rejected Recursive parameter - which outcomes' efficacy bounds
#'   have been crossed previously
#' @param last_time Recursive parameter - what was the latest timepoint checked
#'
#' @returns A list, with each element containing a 2-vector list `lower` and
#'   `upper` containing the lower and upper bounds of the region where the null
#'   hypothesis is rejected.
#'
#' @keywords internal
#' @importFrom cli cli_abort
find_rejects <- function(
    outcome,
    timing,
    futility,
    efficacy,
    framework = c("simultaneous", "cumulative"),
    subregion = NULL, past_rejected = NULL, last_time = 0) {
  n_outcomes <- length(unique(outcome))
  if (is.null(subregion) && last_time == 0) {
    subregion <- list(
      lower = rep_len(-Inf, length(outcome)),
      upper = rep_len(Inf, length(outcome))
    )
    past_rejected <- rep(FALSE, n_outcomes)
  }

  current_time <- min(timing[timing > last_time])
  current <- current_time == timing

  # Base case -- final analysis rejects null hypothesis if all statistics are
  # above efficacy bounds, accepts otherwise
  if (current_time == 1) {
    subregion$lower[current] <- efficacy[current]
    return(list(subregion))
  }

  framework <- match.arg(framework)
  # Alternative case (i) -- interim analysis may reject, accept or continue
  reject_regions <- list()

  # candidate rejections (TRUE) or continues (FALSE) -- null acceptances can be ignored
  candidates <- as.matrix(do.call(expand.grid, replicate(length(outcome[current]), c(TRUE, FALSE), simplify = FALSE)))
  for (row in seq_len(nrow(candidates))) {
    reject <- candidates[row,]

    current_subregion <- subregion
    current_subregion$lower[current] <- ifelse(reject, efficacy[current], futility[current])
    current_subregion$upper[current] <- ifelse(reject,               Inf, efficacy[current])

    current_rejected <- rep(FALSE, n_outcomes)
    current_rejected[outcome[current]] <- reject

    framework_reject <- switch(
      framework,
      "simultaneous" = reject_simultaneous(current_rejected, past_rejected),
      "cumulative" =   reject_cumulative(current_rejected, past_rejected)
    )

    if (framework_reject) {
      # Add rejection region if we can reject null hypothesis here early
      reject_regions <- append(reject_regions, list(current_subregion))
    } else {
      # Recurse and add rejection regions at later analyses
      reject_regions <- append(reject_regions, Recall(
        outcome, timing, futility, efficacy, framework = framework,
        subregion = current_subregion, past_rejected = current_rejected, last_time = current_time
      ))
    }
  }

  return(reject_regions)
}


# Rejection rules ---------------------------------------------------------

# Each of the reject_* functions has the signature function(current_rejections,
# past_rejections) where both arguments are logical vectors, and returns a
# single logical TRUE to reject the null hypothesis, or FALSE to continue the
# trial to next analysis.

#' Rejects null hypothesis if all efficacy bounds are crossed at the current
#' timepoint
#' @keywords internal
reject_simultaneous <- function(current_rejections, past_rejections) {
  all(current_rejections)
}

#' Rejects null hypothesis if all efficacy bounds have been crossed either now
#' or at previous timepoints
#' @keywords internal
reject_cumulative <- function(current_rejections, past_rejections) {
  all(current_rejections | past_rejections)
}
