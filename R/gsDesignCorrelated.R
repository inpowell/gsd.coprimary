#' Design a group-sequential trial with correlated outcomes
#'
#' From a specification of the mean and covariance of multiple effect measures
#' under the alternative hypothesis, generate stopping boundaries and total
#' sample size for a group sequential trial with chosen interim analysis points.
#'
#' The sample size for the trial is determined from the (possibly asymptotic)
#' mean and covariance under the alternative hypothesis, given as `alt_mean` and
#' `alt_vcov`. See the section on Distributional Assumptions for specification
#' of these.
#'
#' @section Distributional Assumptions:
#'
#'   Consider a general null hypothesis \eqn{H_0 : μ_1 - μ_2 \leq \varepsilon}.
#'   If \eqn{\varepsilon < 0}, this corresponds to a non-inferiority test with
#'   margin \eqn{-\varepsilon}. If \eqn{\varepsilon = 0}, then this corresponds
#'   to a superiority test. In the rare cases when \eqn{\varepsilon > 0}, this
#'   corresponds to a super-superiority test. (When dealing with multiple
#'   outcomes, consider these parameters as vectors with operations applied
#'   elementwise.)
#'
#'   Let \eqn{δ = μ_1 - μ_2 - \varepsilon} be estimated by \eqn{\hat{δ}},
#'   with standard error under the null hypothesis given by \eqn{σ_0 /
#'   \sqrt{N}}, where \eqn{N} is the _total_ sample size of the trial. (Note
#'   that \eqn{σ_0} relates to the _difference_ between groups, not the standard
#'   error of the means themselves.)
#'
#'   This package parametrises effect sizes using the standardised differences
#'   \eqn{\Delta = \delta / σ_0}, estimated by \eqn{\hat\Delta = \hat{\delta} /
#'   σ_0} or \eqn{\hat{\delta} / \hat{\sigma}_0}. Under the null hypothesis, we
#'   assume for total sample size \eqn{N}, that \deqn{\sqrt{N}(\hat{\Delta} - 0)
#'   \xrightarrow{d} \mathcal{N}(0, \Sigma_0),} where \eqn{\Sigma_0} is a
#'   covariance matrix with ones along its diagonal. Under the alternative
#'   hypothesis, we assume \deqn{\sqrt{N}(\hat{\Delta} - \delta_1)
#'   \xrightarrow{d} \mathcal{N}(0, \Sigma_1),} where \eqn{\delta_1} is given by
#'   the user as `alt_mean`, and \eqn{\Sigma_1} is given by the user as
#'   `alt_vcov`.
#'
#'   One further assumption we make is that, if an interim analysis takes place
#'   with total sample size \eqn{N_1}, and a later interim analysis takes place
#'   with total sample size \eqn{N_2 > N_1}, then the estimated differences
#'   \eqn{\hat\Delta_1} and \eqn{\hat\Delta_2} respectively at each timepoint
#'   are correlated with (asymptotic) covariance matrix \deqn{
#'   \mathrm{Var}\begin{pmatrix}
#'      \hat{\Delta}_1 \\ \hat{\Delta}_2
#'   \end{pmatrix} \approx
#'   \begin{pmatrix}
#'      N_1^{-1} \Sigma & N_2^{-1} \Sigma \\
#'      N_2^{-1} \Sigma & N_2^{-1} \Sigma
#'   \end{pmatrix}}
#'   where \eqn{\Sigma = \Sigma_0} or \eqn{\Sigma_1} is the asymptotic variance
#'   of \eqn{\hat{\Delta}} as above. This means that for a single outcome
#'   analysed at two timepoints, the correlation between the two timepoints is
#'   \eqn{\sqrt{N_1 / N_2}}.
#'
#' @param k Number of analyses planned, including interim and final. Passed to
#'   [gsDesign::gsDesign()].
#' @param alpha Overall type I error for combined analyses, controlled using the
#'   min-test. Always one-sided.
#' @param beta_overall Overall type II error, with 0.1 corresponding to overall
#'   90% power. Outcome-specific powers are determined internally by iteration.
#' @param timing Relative timing of interim analyses. Passed to
#'   [gsDesign::gsDesign()].
#' @param framework Determines when the null hypothesis is rejected when
#'   efficacy bounds are crossed. `simultaneous` requires all efficacy bounds to
#'   be crossed at the same timepoint, and is the default. `cumulative` rejects
#'   the null hypothesis when every outcome's efficacy bound has been crossed at
#'   a current or previous interim analysis.
#' @param alt_mean The mean standardised differences under the alternative
#'   hypothesis. Under the null hypothesis, the corresponding mean would be the
#'   zero vector. See section Distributional Assumptions.
#' @param alt_vcov The asymptotic covariance matrix of the standardised
#'   differences under the alternative hypothesis. Under the null hypothesis,
#'   the corresponding matrix would have ones along the diagonal. See section
#'   Distributional Assumptions.
#' @param sfu A spending function or character string indicating how the
#'   efficacy bounds are calculated, or a list of multiple such inputs when
#'   these should differ between outcomes. See documentation for
#'   [gsDesign::gsDesign()].
#' @param sfupar Further parameters for the efficacy bound functions in `sfu`.
#'   Can be specified as a list if parameters should differ between outcomes.
#' @param sfl A spending function or character string indicating how the
#'   futility bounds are calculated, or a list of multiple such inputs when
#'   these should differ between outcomes. See documentation for
#'   [gsDesign::gsDesign()].
#' @param sflpar Further parameters for the futility bound functions in `sfl`.
#'   Can be specified as a list if parameters should differ between outcomes.
#' @param delta1 The alternative hypothesis parameters on the natural parameter
#'   scale (e.g. if `alt_mean` and `alt_vcov` have been rescaled).
#' @param delta0 The null hypothesis parameters on the natural parameter scale,
#'   as for `delta1`.
#'
#' @returns A list of design objects from [gsDesign::gsDesign()], with
#'   additional attributes
#'
#'   \item{N}{The total calculated sample size}
#'   \item{calculated_beta}{The true power as estimated from
#'   [gsPowerCorrelated()]}
#'   \item{nloptr}{The optimisation object returned from
#'   [`nloptr`][nloptr::nloptr-package]}
#'
#'   Users are advised to check the `nloptr` output to ensure the algorithm has
#'   converged to acceptable power and equal sample sizes for each outcome.
#'
#' @export
#'
#' @importFrom nloptr nloptr
#' @importFrom cli cli_abort
#' @importFrom gsDesign sfHSD
gsDesignCorrelated <- function(
    # Common parameters
    k = 3,
    alpha = 0.025,
    beta_overall = 0.1,
    timing = 1,
    framework = c("simultaneous", "cumulative"),
    # Design-specific parameters
    alt_mean = c(PO1 = 0.2, PO2 = 0.2),
    alt_vcov = rbind(c(1, 0.5), c(0.5, 1)),
    sfu = sfHSD,
    sfupar = -4,
    sfl = sfHSD,
    sflpar = -2,
    delta1 = 1,
    delta0 = 0) {
  if (!missing(k) && length(k) != 1L)
    cli_abort("Parameter {.var k} must have length 1", class = 'gsdcpmy_error_incompatible_size')

  if (length(alpha) != 1L)
    cli_abort("Parameter {.var alpha} must have length 1", class = 'gsdcpmy_error_incompatible_size')

  if (length(beta_overall) != 1L)
    cli_abort("Parameter {.var beta_overall} must have length 1", class = 'gsdcpmy_error_incompatible_size')

  if (beta_overall <= 0 || beta_overall >= 1)
    cli_abort("Parameter {.var beta_overall} must be between 0 and 1", class = 'gsdcpmy_error_incompatible_value')

  framework <- match.arg(framework)

  n_outcomes <- length(alt_mean)

  # Initialise designs
  beta_max <- beta_overall
  beta0 <- 1 - (1 - beta_overall)^(1 / n_outcomes)

  delta <- alt_mean / sqrt(diag(alt_vcov))

  # Convenience functions to build designs and pass to optimiser
  build_designs <- function(beta) {
    gsDesign_build_multi(k, alpha, timing, beta, delta, sfu = sfu, sfupar = sfupar, sfl = sfl, sflpar = sflpar, delta0 = delta0, delta1 = delta1)
  }

  get_n <- function(beta) {
    des <- build_designs(beta)
    map_dbl(des, \(x) x$n.I[x$k])
  }

  get_beta_overall <- function(beta) {
    des <- build_designs(beta)
    1 - gsPowerCorrelated(des, alt_mean, alt_vcov, framework)
  }

  get_objective <- function(beta) mean(get_n(beta))
  constrain_equal_n <- function(beta) diff(get_n(beta))
  constrain_lt0_beta_overshoot <- function(beta) get_beta_overall(beta) - beta_overall

  # Find optimal betas
  opt <- nloptr(
    x0 = rep(beta0, n_outcomes),
    eval_f = get_objective,
    lb = rep(1e-6, n_outcomes), # Default tolerance for gsDesign()
    ub = rep(beta_max, n_outcomes),
    eval_g_ineq = constrain_lt0_beta_overshoot,
    eval_g_eq = constrain_equal_n,
    opts = list(
      algorithm = "NLOPT_LN_COBYLA",
      maxeval = getOption('gsdcpmy.optim.max_eval', 1000),
      xtol_rel = 0,
      xtol_abs = 0,
      ftol_abs = getOption('gsdcpmy.optim.ftol_abs_size', 1e-4),
      ftol_rel = getOption('gsdcpmy.optim.ftol_rel_size', 1e-5),
      tol_constraints_eq = getOption('gsdcpmy.optim.tol_eq_size', 1e-2),
      tol_constraints_ineq = getOption('gsdcpmy.optim.tol_power', 0),
      print_level = getOption('gsdcpmy.optim.print_level', 0)
    )
  )

  structure(
    build_designs(opt$solution),
    N = opt$objective,
    calculated_beta = get_beta_overall(opt$solution),
    nloptr = opt
  )
}

#' @importFrom cli cli_abort
#' @importFrom vctrs vec_recycle_common
#' @importFrom purrr pmap
#' @importFrom gsDesign gsDesign
gsDesign_build_multi <- function(
    # Common parameters
    k,
    alpha,
    timing,
    # Design-specific parameters
    beta,
    delta = 0,
    n.fix = 1,
    sfu,
    sfupar,
    sfl,
    sflpar,
    delta0,
    delta1
) {
  # convert common parameters to lists for recycling
  k <- list(k)
  alpha <- list(alpha)
  timing <- list(timing)

  # Some parameters could be vectors or higher-order objects that we are happy
  # recycling if (and only if) length 1
  if (!is.list(sfu))
    sfu <- list(sfu)
  if (!is.list(sfupar))
    sfupar <- list(sfupar)
  if (!is.list(sfl))
    sfl <- list(sfl)
  if (!is.list(sflpar))
    sflpar <- list(sflpar)

  design_pars <- vec_recycle_common(
    delta = delta,
    beta = beta,
    sfu = sfu,
    sfupar = sfupar,
    sfl = sfl,
    sflpar = sflpar,
    delta0 = delta0,
    delta1 = delta1,
    k = k,
    alpha = alpha,
    timing = timing
  )

  n_designs <- length(design_pars$delta)

  designs <- pmap(design_pars, gsDesign)
  names(designs) <- names(delta)

  designs
}
