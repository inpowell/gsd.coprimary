#' Title
#'
#' @param k
#' @param alpha
#' @param beta_overall
#' @param timing
#' @param framework
#' @param alt_mean
#' @param alt_vcov
#' @param sfu
#' @param sfupar
#' @param sfl
#' @param sflpar
#' @param delta1
#' @param delta0
#'
#' @returns
#' @export
#'
#' @examples
#' @importFrom nloptr nloptr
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
    lb = rep(0, n_outcomes),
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
      tol_constraints_ineq = getOption('gsdcpmy.optim.tol_power', 1e-5),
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
