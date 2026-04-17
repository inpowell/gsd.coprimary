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

test_that("gsDesignCorrelated matches Asakura et al (2017)", {
  # https://doi.org/10.1002/bimj.201600026

  skip_on_cran() # This is a computationally heavy, slow test

  withr::local_options(list(
    gsdcpmy.optim.ftol_abs_size = 1e-5,
    gsdcpmy.optim.ftol_rel_size = 1e-6,
    gsdcpmy.optim.tol_eq_size = 1e-3,
    gsdcpmy.optim.tol_power = 5e-6
  ))

  # Due to different scaling between package (which uses total sample size,
  # includes ratio effect in alt_vcov) and paper (uses group 1 sample size,
  # keeps ratio effect as separate variance), we need to rescale by dividing
  # published differences Δ by 2.
  alt_mean <- c("ADAS-Cog" = 0.2, "ADCS-ADL" = 0.2) / 2

  # Design #1-1

  # correlation = 0.0
  des0 <- gsDesignCorrelated(
    k = 4,
    alpha = 0.025,
    beta_overall = 0.04,
    alt_mean = alt_mean,
    alt_vcov = rbind(c(1, 0), c(0, 1)),
    framework = "cumulative",
    sfu = sfLDOF,
    sfl = sfLDOF,
    delta0 = c(0, 0),
    delta1 = alt_mean
  )

  expect_equal(des0[[1]]$n.I[4] / 2, 836, tolerance = 1e-3)
  expect_equal(des0[[1]]$lower$bound, c(-2.459, -0.195, 1.083, 2.014), tolerance = 1e-3)
  expect_equal(des0[[1]]$upper$bound, c( 4.333,  2.963, 2.359, 2.014), tolerance = 1e-3)

  # correlation = 0.3
  des3 <- gsDesignCorrelated(
    k = 4,
    alpha = 0.025,
    beta_overall = 0.04,
    alt_mean = alt_mean,
    alt_vcov = rbind(c(1, 0.3), c(0.3, 1)),
    framework = "cumulative",
    sfu = sfLDOF,
    sfl = sfLDOF,
    delta0 = c(0, 0),
    delta1 = alt_mean
  )

  expect_equal(des3[[1]]$n.I[4] / 2, 831, tolerance = 1e-3)
  expect_equal(des3[[1]]$lower$bound, c(-2.441, -0.186, 1.086, 2.014), tolerance = 1e-3)
  expect_equal(des3[[1]]$upper$bound, c( 4.333,  2.963, 2.359, 2.014), tolerance = 1e-3)

  # correlation = 0.5
  des5 <- gsDesignCorrelated(
    k = 4,
    alpha = 0.025,
    beta_overall = 0.04,
    alt_mean = alt_mean,
    alt_vcov = rbind(c(1, 0.5), c(0.5, 1)),
    framework = "cumulative",
    sfu = sfLDOF,
    sfl = sfLDOF,
    delta0 = c(0, 0),
    delta1 = alt_mean
  )

  expect_equal(des5[[1]]$n.I[4] / 2, 824, tolerance = 1e-3)
  expect_equal(des5[[1]]$lower$bound, c(-2.412, -0.172, 1.092, 2.014), tolerance = 1e-3)
  expect_equal(des5[[1]]$upper$bound, c( 4.333,  2.963, 2.359, 2.014), tolerance = 1e-3)

  # correlation = 0.8
  des8 <- gsDesignCorrelated(
    k = 4,
    alpha = 0.025,
    beta_overall = 0.04,
    alt_mean = alt_mean,
    alt_vcov = rbind(c(1, 0.8), c(0.8, 1)),
    framework = "cumulative",
    sfu = sfLDOF,
    sfl = sfLDOF,
    delta0 = c(0, 0),
    delta1 = alt_mean
  )

  expect_equal(des8[[1]]$n.I[4] / 2, 798, tolerance = 1e-3)
  expect_equal(des8[[1]]$lower$bound, c(-2.322, -0.128, 1.110, 2.014), tolerance = 1e-3)
  expect_equal(des8[[1]]$upper$bound, c( 4.333,  2.963, 2.359, 2.014), tolerance = 1e-3)

  # correlation = 1.0 very numerically unstable -- leaving it out

  # Design #1-4 -- uneven timing with correlation 0.5
  des_uneven <- gsDesignCorrelated(
    k = 3,
    timing = c(0.25, 0.5, 1),
    alpha = 0.025,
    beta_overall = 0.04,
    alt_mean = alt_mean,
    alt_vcov = rbind(c(1, 0.5), c(0.5, 1)),
    framework = "cumulative",
    sfu = sfLDOF,
    sfl = sfLDOF,
    delta0 = c(0, 0),
    delta1 = alt_mean
  )
  expect_equal(des_uneven[[1]]$n.I[3] / 2, 796, tolerance = 1e-3)
  # slightly higher tolerance
  expect_equal(des_uneven[[1]]$lower$bound, c(-2.446, -0.220, 1.969), tolerance = 2e-3)
  expect_equal(des_uneven[[1]]$upper$bound, c( 4.333,  2.963, 1.969), tolerance = 2e-3)
})
