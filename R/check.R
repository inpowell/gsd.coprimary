#' @importFrom rlang ensym
#' @importFrom cli cli_abort
check_covariance <- function(mat, name = ensym(mat), tol = 1e-8) {
  force(name)

  if (nrow(mat) != ncol(mat)) {
    cli_abort("{.var {name}} must be a square matrix.")
  }
  if (!isSymmetric(mat)) {
    cli_abort("{.var {name}} must be symmetric.")
  }
  if (any(eigen(mat, symmetric = TRUE, only.values = TRUE)$values < -tol)) {
    cli_abort("{.var {name}} must be positive semi-definite.")
  }

  invisible(TRUE)
}
