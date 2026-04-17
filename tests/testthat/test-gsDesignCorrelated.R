test_that("gsDesign_build_multi fails for inconsistent parameter lengths", {
  expect_error(gsDesign_build_multi(
    k = c(4,5),
    alpha = 0.025,
    timing = 1,
    beta = c(PO1 = 0.1, PO2 = 0.1),
    delta = c(PO1 = 0.1, PO2 = 0.2),
    sfu = sfStep, sfupar = c(0, 1, 0, 1), # No early efficacy
    sfl = sfHSD, sflpar = -2,
    delta1 = delta,
    delta0 = c(PO1 = 0, PO2 = 0)
  ), class = 'gsdcpmy_error_incompatible_size')

  expect_error(gsDesign_build_multi(
    k = 2,
    alpha = c(0.025, 0.05),
    timing = 1,
    beta = c(PO1 = 0.1, PO2 = 0.1),
    delta = c(PO1 = 0.1, PO2 = 0.2),
    sfu = sfStep, sfupar = c(0, 1, 0, 1), # No early efficacy
    sfl = sfHSD, sflpar = -2,
    delta1 = c(PO1 = 0.1, PO2 = 0.1),
    delta0 = c(PO1 = 0, PO2 = 0)
  ), class = 'gsdcpmy_error_incompatible_size')

  expect_error(gsDesign_build_multi(
    k = 2,
    alpha = 0.025,
    timing = 1,
    beta = c(PO1 = 0.1, PO2 = 0.1),
    delta = c(PO1 = 0.1, PO2 = 0.2, PO3 = 0.3),
    sfu = sfStep, sfupar = c(0, 1, 0, 1), # No early efficacy
    sfl = sfHSD, sflpar = -2,
    delta1 = c(PO1 = 0.1, PO2 = 0.2, PO3 = 0.3),
    delta0 = c(PO1 = 0, PO2 = 0)
  ), class = 'vctrs_error_incompatible_size')
})

test_that("gsDesign_build_multi wraps parent gsDesign", {
  # This test should error if gsDesign changes default parameters after time of
  # writing - will want human review, particularly for test.type parameter
  design1 <- gsDesign(
    k = 3,
    test.type = 4,
    alpha = 0.025,
    beta = 0.1,
    astar = 0,
    delta = 0.1,
    timing = 1,
    sfu = sfHSD,
    sfupar = -4,
    sfl = sfHSD,
    sflpar = -2,
    tol = 1e-06,
    r = 18,
    n.I = 0,
    maxn.IPlan = 0,
    nFixSurv = 0,
    endpoint = NULL,
    delta1 = 0.1,
    delta0 = 0,
    overrun = 0,
    usTime = NULL,
    lsTime = NULL
  )

  design2 <- gsDesign(
    k = 3,
    test.type = 4,
    alpha = 0.025,
    beta = 0.1,
    astar = 0,
    delta = 0.2,
    timing = 1,
    sfu = sfHSD,
    sfupar = -4,
    sfl = sfHSD,
    sflpar = -2,
    tol = 1e-06,
    r = 18,
    n.I = 0,
    maxn.IPlan = 0,
    nFixSurv = 0,
    endpoint = NULL,
    delta1 = 0.2,
    delta0 = 0,
    overrun = 0,
    usTime = NULL,
    lsTime = NULL
  )

  designlist <- gsDesign_build_multi(
    k = 3,
    alpha = 0.025,
    timing = 1,
    beta = 0.1,
    delta = c(PO1 = 0.1, PO2 = 0.2),
    sfu = list(sfHSD, sfHSD), sfupar = list(-4, -4),
    sfl = list(sfHSD, sfHSD), sflpar = list(-2, -2),
    delta1 = c(PO1 = 0.1, PO2 = 0.2),
    delta0 = c(PO1 = 0, PO2 = 0)
  )

  expect_equal(designlist, list(PO1 = design1, PO2 = design2))
})
