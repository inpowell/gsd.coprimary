test_that("nBinomialCorrelated returns superset of gsDesign::nBinomial", {
  p1 <- seq(0.05, 0.95, by = 0.1)
  p2 <- p1 * c(1, 0.7)
  delta0 <- p1 * c(-0.5, 0)
  beta <- seq(0.1, 0.2, length.out = length(p1))
  alpha <- 0.025
  ratio <- 2

  correlation <- diag(1, nrow = length(p1))

  expected <- nBinomial(
    p1 = p1, p2 = p2,
    alpha = alpha,
    beta = beta,
    delta0 = delta0,
    ratio = ratio,
    sided = 1,
    outtype = 3,
    scale = "Difference"
  )

  observed <- nBinomialCorrelated(
    p1 = p1, p2 = p2,
    correlation = correlation,
    alpha = alpha,
    beta = beta,
    delta0 = delta0,
    ratio = ratio,
    scale = "Difference"
  )

  expect_equal(
    as.data.frame(observed[, names(expected)]),
    expected
  )
})

test_that("nBinomialCorrelated gives sample sizes as from reference", {
  # See Farrington and Manning (1990): https://doi.org/10.1002/sim.4780091208

  p1 <-     rep(c( 0.1,  0.2, 0.5,  0.1,  0.25,  0.02, 0.05), each = 3)
  p2 <-     rep(c( 0.1,  0.1, 0.1,  0.05, 0.05,  0.01, 0.01), each = 3)
  delta0 <- rep(c(-0.2, -0.1, 0.2, -0.05, 0.1,  -0.01, 0.02), each = 3)

  ratio <-  rep(c(2/3, 1, 3/2), times = 7)

  correlation <- diag(1, nrow = length(p1))

  n1 <- c(63, 46, 34, 75, 57, 45, 94, 78,  67, 168, 128, 101, 235, 197, 173, 914, 695, 544, 1357, 1151, 1018)
  n2 <- c(42, 46, 52, 50, 57, 68, 62, 78, 101, 112, 128, 151, 156, 197, 260, 609, 695, 816,  905, 1151, 1527)

  out <- nBinomialCorrelated(
    p1 = p1, p2 = p2, correlation = correlation,
    alpha = 0.05, beta = 0.1,
    delta0 = delta0,
    ratio = ratio,
    scale = "Difference",
    fix_sigma0 = TRUE
  )

  # Sizes in paper rounded to nearest integer, not rounded up
  expect_equal(round(out$n1), n1)
  expect_equal(round(out$n2), n2)
})
