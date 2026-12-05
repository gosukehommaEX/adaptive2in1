# adaptive2in1 <img src="man/figures/logo.png" align="right" height="139" alt="" />

<!-- badges: start -->
[![R-CMD-check](https://github.com/gosukehommaEX/adaptive2in1/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/gosukehommaEX/adaptive2in1/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/gosukehommaEX/adaptive2in1/branch/main/graph/badge.svg)](https://app.codecov.io/gh/gosukehommaEX/adaptive2in1?branch=main)
<!-- badges: end -->

**Design and Analysis of 2-in-1 Adaptive Phase 2/3 Designs**

## Overview

`adaptive2in1` is an R package for the 2-in-1 adaptive design of Chen et al.
(2018), in which an ongoing Phase 2 trial is kept as a Phase 2 trial or
expanded into a Phase 3 trial according to an interim decision, and each
final analysis is tested at its full level. This package implements:

- **Design evaluation**: the type I error rate, the power through the Phase 2
  and the Phase 3 paths, the probability of expansion and the expected sample
  size from the joint normal distribution of the three test statistics, for
  continuous, binary and time-to-event endpoints, with the same or different
  endpoints at the interim and the final analyses. For binary endpoints,
  exact calculation without simulation for the Wald, Pearson chi-squared,
  Fisher exact, Fisher mid-P, Z-pooled and Boschloo tests (Homma and
  Yoshida, 2026).
- **Design search**: the cutpoint for a target probability of expansion and
  the sample sizes for a target power, including the exact maximum sample
  size for binary endpoints (Homma and Yoshida, 2026).
- **Checking by simulation**: patient-level simulation of the design.
- **Analysis**: the final test, and the naive, mean unbiased, median unbiased
  (Li et al., 2021) and conditional bias adjusted (Bai et al., 2024)
  estimates with confidence intervals.
- **Extensions**: different levels on the two paths (Deng et al., 2018),
  the weighted (CHW) final test (Bai and Deng, 2019) and sample size
  re-estimation of the Phase 3 path (Cui et al., 2019; Li et al., 2024).
  General designs specified by the paths of the trial and the
  correlations of their test statistics, evaluated from the multivariate
  normal distribution: group sequential analyses (Zhang et al., 2024),
  several endpoints after expansion (Fan et al., 2020), decisions over time
  (Chen et al., 2020), and the graphical approach to multiple testing
  (Bretz et al., 2009) for several endpoints or treatment arms (Jin and
  Zhang, 2021, 2022). Biomarker-driven subgroup enrichment
  (Wu and Lin, 2024) with sample size re-estimation of the Phase 3 paths (Tian et al.,
  2025), the interim decision with an intermediate endpoint (full data
  strategy; Bai and Deng, 2023) and the cutpoint that maximizes a
  benefit-cost ratio (Sun et al., 2020). The type I error rate is reported with the sufficient
  conditions on the correlations under which it stays below the level for
  any cutpoints.
- **Reproduction and validation**: `inst/reproduce/` reproduces the
  published tables and numbers of the articles above with the package, and
  `inst/validation/` compares the package with independent calculations,
  simulation and other packages (adaptive2in1binary, gsDesign,
  graphicalMCP). Each script writes the verdict of each comparison to a CSV
  file.

## Installation

```r
# install.packages("devtools")
devtools::install_github("gosukehommaEX/adaptive2in1", build_vignettes = TRUE)
```

## Main Functions

| Function | Description |
|---|---|
| `endpoint_continuous()`, `endpoint_binary()`, `endpoint_tte()` | Specify an endpoint |
| `design_2in1()` | Specify a 2-in-1 design, with the weighted final test or sample size re-estimation |
| `ssr_2in1()` | Sample size re-estimation rule of the Phase 3 path |
| `cmin_2in1()` | Smallest cutpoint for which the type I error rate (under re-estimation, or of a general design) does not exceed the level |
| `design_kin1()` | Specify a general design by its paths and the correlations of the test statistics |
| `path_kin1()` | Specify a path: the region of the decision statistics and the tests |
| `paths_select()` | Paths for the expansion of each treatment arm or endpoint |
| `paths_enrich()` | Paths of a design with biomarker-driven subgroup enrichment |
| `corr_2in1()` | Correlation matrix of the test statistics |
| `bound_2in1()` | Group sequential boundaries (gsDesign) |
| `graph_2in1()` | Graph of a sequentially rejective multiple test |
| `oc_2in1()` | Operating characteristics (normal approximation, exact calculation for binary endpoints, or simulation) |
| `type1_2in1()` | Type I error rate, including a nuisance effect on the interim endpoint or the common response probability (exact), and the conditions on the correlations for general designs |
| `cutpoint_2in1()` | Cutpoint for a target probability of expansion |
| `scan_2in1()` | Operating characteristics over a range of cutpoints (all attainable cutpoints for the exact calculation) |
| `size_2in1()` | Sample sizes for a target power (normal approximation, or exact calculation for binary endpoints) |
| `simulate_2in1()` | Patient-level simulation |
| `fulldata_2in1()` | Interim decision with the full data strategy (intermediate and final endpoints) |
| `bcr_2in1()` | Benefit-cost ratio and the cutpoint that maximizes it |
| `analyze_2in1()` | Interim decision and final test, or the tests of the path taken |
| `estimate_2in1()` | Point estimates and confidence intervals |
| `plot()` | Plot methods (ggplot2) for the results of the functions above |

## Examples

```r
library(adaptive2in1)
des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                   n = c(100, 200, 600), cutpoint = 1.5)
oc_2in1(des)
type1_2in1(des)
est <- estimate_2in1(des, theta_x = 0.35, theta_final = 0.28)
est
plot(est)                     # estimates and confidence intervals
des |> scan_2in1() |> plot()  # curves over the standardized cutpoint

# Binary endpoint: exact curves over all attainable cutpoints for two tests
# (Case A of Homma and Yoshida, 2026), chained with the native pipe
endpoint_binary(p_trt = 0.6, p_ctl = 0.2) |>
  design_2in1(n = c(18, 36, 60), cutpoint = 0.4, cutpoint_scale = "effect") |>
  scan_2in1(method = "exact", test = c("fisher", "boschloo")) |>
  plot()

# General design: group sequential Phase 3 path (Zhang et al., 2024)
b <- bound_2in1(info = c(300, 400), spending = c(0.01, 0.025))
R <- corr_2in1(stats = data.frame(name = c("X", "Y", "Z1", "Z2"),
                                  endpoint = c("A", "A", "B", "B"),
                                  info = c(100, 200, 300, 400)),
               given = c(X.Z1 = 0.6 * sqrt(100 / 300)), fill = "product")
d <- design_kin1(corr = R, paths = list(
  phase2 = path_kin1(region = list(X = c(-Inf, 0.5)),
                     tests = c(Y = qnorm(0.975))),
  phase3 = path_kin1(region = list(X = c(0.5, Inf)),
                     tests = c(Z1 = b[1], Z2 = b[2]))))
type1_2in1(d)
```

More examples are given in six vignettes: `vignette("adaptive2in1")`
(introduction), `vignette("type1")` (type I error rate),
`vignette("binary")` (exact calculation for binary endpoints),
`vignette("estimation")` (estimation after the trial),
`vignette("extensions")` and `vignette("enrichment")` (one example for each
article on the extensions). The pkgdown site also has two articles that
show the results of `inst/reproduce/` (with the curves of figures of the
articles) and of `inst/validation/`, and a
[cheat sheet](https://gosukehommaEX.github.io/adaptive2in1/cheatsheet/adaptive2in1_cheatsheet.html)
of the functions.

## References

Chen C, Anderson K, Mehrotra DV, Rubin EH, Tse A. A 2-in-1 adaptive phase 2/3 design for expedited oncology drug development. *Contemporary Clinical Trials*. 2018;64:238-242. [doi:10.1016/j.cct.2017.09.006](https://doi.org/10.1016/j.cct.2017.09.006)

Li W, Bai X, Deng Q, Liu F, Chen C. Estimation of treatment effect in 2-in-1 adaptive design and some of its extensions. *Statistics in Medicine*. 2021;40(11):2556-2577. [doi:10.1002/sim.8917](https://doi.org/10.1002/sim.8917)

Bai X, Deng Q, Li W. Conditional bias adjusted estimator of treatment effect in 2-in-1 adaptive design. *Journal of Biopharmaceutical Statistics*. 2024. [doi:10.1080/10543406.2024.2359147](https://doi.org/10.1080/10543406.2024.2359147)

Homma G, Yoshida T. Analytical evaluation of the 2-in-1 adaptive design for binary endpoints. *Statistics in Medicine*. 2026;45:e70349. [doi:10.1002/sim.70349](https://doi.org/10.1002/sim.70349)

Extensions:

Bretz F, Maurer W, Brannath W, Posch M. A graphical approach to sequentially rejective multiple test procedures. *Statistics in Medicine*. 2009;28(4):586-604. [doi:10.1002/sim.3495](https://doi.org/10.1002/sim.3495)

Deng Q, Bai X, Ting N. Dynamic development paths for expanding a proof-of-concept study to explore dose range. *Statistics in Medicine*. 2018;37(22):3244-3253. [doi:10.1002/sim.7840](https://doi.org/10.1002/sim.7840)

Bai X, Deng Q. Applying CHW method to 2-in-1 design: gain or lose? *Journal of Biopharmaceutical Statistics*. 2019;29(4):714-721. [doi:10.1080/10543406.2019.1633656](https://doi.org/10.1080/10543406.2019.1633656)

Cui L, Hung HMJ, Wang SJ. Commentary on "Applying CHW method to 2-in-1 design: gain or lose". *Journal of Biopharmaceutical Statistics*. 2019;29(4):722-727. [doi:10.1080/10543406.2019.1634088](https://doi.org/10.1080/10543406.2019.1634088)

Chen C, Li W, Deng Q. Extensions of the 2-in-1 adaptive design. *Contemporary Clinical Trials*. 2020;95:106053. [doi:10.1016/j.cct.2020.106053](https://doi.org/10.1016/j.cct.2020.106053)

Fan L, Zhao J, Li W. The extension of 2-in-1 adaptive phase 2/3 designs and its application in oncology clinical trials. *Contemporary Clinical Trials*. 2020;98:106148. [doi:10.1016/j.cct.2020.106148](https://doi.org/10.1016/j.cct.2020.106148)

Sun LZ, Li W, Chen C, Zhao J. Advanced utilization of intermediate endpoints for making optimized cost-effective decisions in seamless Phase II/III oncology trials. *Statistics in Biopharmaceutical Research*. 2020;12(2):224-233. [doi:10.1080/19466315.2019.1665578](https://doi.org/10.1080/19466315.2019.1665578)

Jin M, Zhang P. An adaptive seamless phase 2-3 design with multiple endpoints. *Statistical Methods in Medical Research*. 2021;30(4):1143-1151. [doi:10.1177/0962280220986935](https://doi.org/10.1177/0962280220986935)

Jin M, Zhang P. A seamless adaptive 2-in-1 design expanding a phase 2 trial for treatment or dose selection into a phase 3 trial. *Statistics in Biopharmaceutical Research*. 2022;14(3):334-341. [doi:10.1080/19466315.2021.1914717](https://doi.org/10.1080/19466315.2021.1914717)

Bai X, Deng Q. Incorporating intermediate endpoint in two-stage design decision making. *Statistics in Biopharmaceutical Research*. 2023;15(3):510-518. [doi:10.1080/19466315.2022.2108134](https://doi.org/10.1080/19466315.2022.2108134)

Zhang X, Jia H, Xing L, Chen C. Application of group sequential methods to the 2-in-1 design and its extensions for interim monitoring. *Statistics in Biopharmaceutical Research*. 2024;16(1):130-139. [doi:10.1080/19466315.2023.2197402](https://doi.org/10.1080/19466315.2023.2197402)

Li R, Wu L, Liu R, Lin J. Flexible seamless 2-in-1 design with sample size adaptation. *Journal of Biopharmaceutical Statistics*. 2024;34(6):1007-1025. [doi:10.1080/10543406.2024.2330211](https://doi.org/10.1080/10543406.2024.2330211)

Wu L, Lin J. An adaptive seamless 2-in-1 design with biomarker-driven subgroup enrichment. *Journal of Biopharmaceutical Statistics*. 2024. [doi:10.1080/10543406.2024.2341683](https://doi.org/10.1080/10543406.2024.2341683)

Tian Z, Wu L, Liu R, Lin J. A flexible seamless phase 2/3 design with biomarker-driven subgroup enrichment and sample size re-estimation. *Pharmaceutical Statistics*. 2025;24:e70026. [doi:10.1002/pst.70026](https://doi.org/10.1002/pst.70026)

## License

GPL (>= 2)
