# adaptive2in1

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

## Installation

```r
# install.packages("devtools")
devtools::install_github("gosukehommaEX/adaptive2in1", build_vignettes = TRUE)
```

## Main Functions

| Function | Description |
|---|---|
| `endpoint_continuous()`, `endpoint_binary()`, `endpoint_tte()` | Specify an endpoint |
| `design_2in1()` | Specify a 2-in-1 design |
| `oc_2in1()` | Operating characteristics (normal approximation, exact calculation for binary endpoints, or simulation) |
| `type1_2in1()` | Type I error rate, including a nuisance effect on the interim endpoint or the common response probability (exact) |
| `cutpoint_2in1()` | Cutpoint for a target probability of expansion |
| `size_2in1()` | Sample sizes for a target power (normal approximation, or exact calculation for binary endpoints) |
| `simulate_2in1()` | Patient-level simulation |
| `analyze_2in1()` | Interim decision and final test |
| `estimate_2in1()` | Point estimates and confidence intervals |

## Examples

```r
library(adaptive2in1)
des <- design_2in1(y = endpoint_continuous(delta = 0.3),
                   n = c(100, 200, 600), cutpoint = 1.5)
oc_2in1(des)
type1_2in1(des)
estimate_2in1(des, theta_x = 0.35, theta_final = 0.28)
```

## References

Chen C, Anderson K, Mehrotra DV, Rubin EH, Tse A. A 2-in-1 adaptive phase 2/3 design for expedited oncology drug development. *Contemporary Clinical Trials*. 2018;64:238-242. doi:10.1016/j.cct.2017.09.006

Li W, Bai X, Deng Q, Liu F, Chen C. Estimation of treatment effect in 2-in-1 adaptive design and some of its extensions. *Statistics in Medicine*. 2021;40(11):2556-2577. doi:10.1002/sim.8917

Bai X, Deng Q, Li W. Conditional bias adjusted estimator of treatment effect in 2-in-1 adaptive design. *Journal of Biopharmaceutical Statistics*. 2024. doi:10.1080/10543406.2024.2359147

Homma G, Yoshida T. Analytical evaluation of the 2-in-1 adaptive design for binary endpoints. *Statistics in Medicine*. 2026;45:e70349. doi:10.1002/sim.70349

## License

GPL (>= 2)
