
# gsd.coprimary

<!-- badges: start -->
<!-- badges: end -->

The `gs.coprimary` package is an extension to the
[`gsDesign`](https://keaven.github.io/gsDesign/) package for use with correlated
co-primary endpoints. It largely follows the techniques of Asakura et al (2017)
<doi:10.1002/bimj.201600026>, and Asakura et al (2014) <doi:10.1002/sim.6154>.

## Installation

You can install the development version of gsd.coprimary like so:

``` r
remotes::install_github("inpowell/gsd.coprimary")
```

## Example

The main function for generating a group of designs with correlated outcomes is
`gsDesignCorrelated()`. Unlike the `gsDesign` package, the alternative
hypothesis is specified by the asymptotic mean and covariance matrix of the test
statistics under the alternative hypothesis. (Under the null hypothesis, the
asymptotic mean is assumed to be a zero vector, and the asymptotic covariance
matrix has ones along the diagonal.) In all cases, the test statistics are
assumed to be normally distributed.

To find the asymptotic distribution of the test statistics, the package includes
the helper functions `nNormalCorrelated()` for normally-distributed outcomes,
and `nBinomialCorrelated()` for joint binomially-distributed outcomes.

To plan a design to identify superiority in one binary outcome from 20% on
control to 25% on treatment, and non-inferiority of another outcome with 15%
prevalence and a 7 percentage point non-inferiority margin, we would use:

``` r
library(gsd.coprimary)

# Returns a tibble including the alternative hypothesis mean and covariances
n_info <- nBinomialCorrelated(
  p1 = c(PO1 = 0.25, PO2 = 0.15),
  p2 = c(PO1 = 0.20, PO2 = 0.15),
  delta0 = c(PO1 = 0, PO2 = -0.07),
  correlation = rbind(c(1, -0.3), c(-0.3, 1))
)

designs <- gsDesignCorrelated(
  k = 3,                        # Number of analyses, including final
  alpha = 0.025,                # Type I error rate
  beta_overall = 0.1,           # Overall Type II error rate
  framework = 'simultaneous',   # Only stop if all outcomes efficacious at once
  alt_mean = n_info$alt_mean,
  alt_vcov = n_info$alt_vcov,
  # delta arguments for bookkeeping only, and do not affect design
  delta1 = n_info$p2 - n_info$p1,
  delta0 = n_info$delta0
  # Futility and efficacy bounds as per gsDesign() defaults
)

designs
```

## Acknowledgements

The author would like to acknowledge the [University of
Liverpool](https://www.liverpool.ac.uk/) and the [Liverpool Clinical Trials
Centre](https://lctc.org.uk/), where the author was employed while this work was
carried out.
