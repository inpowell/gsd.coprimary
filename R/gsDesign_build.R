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
  if (!missing(k) && length(k) != 1L)
    cli_abort("Parameter {.var k} must have length 1", class = 'gsdcpmy_error_incompatible_size')

  if (length(alpha) != 1L)
    cli_abort("Parameter {.var alpha} must have length 1", class = 'gsdcpmy_error_incompatible_size')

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
    beta = beta,
    delta = delta,
    n.fix = n.fix,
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
