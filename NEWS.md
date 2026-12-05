# adaptive2in1 0.4.0

* `scan_2in1()` evaluates the probability of expansion, the power, the
  expected sample size and the type I error rate of a 2-in-1 design over a
  range of cutpoints. With `method = "exact"` (binary endpoints), the
  default cutpoints are all values of the observed difference in
  proportions at the interim analysis, as in Homma and Yoshida (2026), and
  the conditional rejection probabilities are computed once for all
  cutpoints; several tests can be compared.
* `plot()` methods, built with ggplot2 (now in Imports), for the objects
  created by `type1_2in1()` (several objects can be drawn together),
  `scan_2in1()`, `oc_2in1()`, `estimate_2in1()`, `design_2in1()`,
  `bcr_2in1()`, `fulldata_2in1()` (a ROC curve when the null design is
  given) and `graph_2in1()`, and for the operating characteristics and
  type I error rates of designs created by `design_kin1()`. They return
  ggplot objects and use the colors of the package logo.
* New `print()` methods for `scan_2in1()` and `path_kin1()`.
* The vignettes draw their figures with the new methods;
  `vignette("enrichment")` adds the ROC curve of the full data strategy
  (Bai and Deng, 2023).
* `inst/reproduce/reproduce_figures.R` computes the curves of figures of
  Chen et al. (2018), Deng et al. (2018), Bai and Deng (2019), Fan et al.
  (2020), Homma and Yoshida (2026), Bai and Deng (2023) and Bai et al.
  (2024). The pkgdown site has two new articles, "Reproduction of
  published results" and "Validation by independent routes", which show
  the results of the reproduction and validation scripts; they are not
  installed as vignettes.
* `validate_binary_exact.R` also compares `scan_2in1()` with
  adaptive2in1binary at all cutpoints.
* Each function takes the result of the previous step as its first
  argument, so the steps can be chained with the native pipe `|>`. The
  examples of the README use it, and `vignette("adaptive2in1")` has a new
  section "Working with the pipe".
* The pkgdown site has a cheat sheet in the colors of the package logo.
  Its code is run, and its figures are drawn, by
  `pkgdown/cheatsheet/make_cheatsheet.R`.
* In the diagram drawn by `plot()` for a design, the labels of the
  decision to stay and to expand take the colors of the Phase 2 and the
  Phase 3 paths.
* `citation("adaptive2in1")` gives the references to cite for the package.

# adaptive2in1 0.3.0

* `paths_enrich()` creates the four paths of a 2-in-1 design with
  biomarker-driven subgroup enrichment (Wu and Lin, 2024), used with
  `design_kin1()`. `cmin_2in1()` accepts designs created by
  `design_kin1()`: all cutpoints move together (Tian et al., 2025), or,
  with `free`, the type I error rate is maximized over the cutpoint of the
  subgroup (Wu and Lin, 2024).
* `path_kin1()` gains the arguments `ssr` and `interim`: sample size
  re-estimation of a path by rule `"li2024"` of `ssr_2in1()` from an interim
  statistic (Tian et al., 2025). `oc_2in1()` and `type1_2in1()` integrate
  over the interim statistic, and `method = "simulation"` draws the final
  statistic from the re-estimated sample size.
* `fulldata_2in1()` simulates the interim decision with the full data
  strategy of Bai and Deng (2023): the final endpoint where it is observed
  and its prediction from an intermediate endpoint for the other patients.
* `bcr_2in1()` computes the benefit-cost ratio of the cutpoint of the
  interim decision under a discrete prior distribution of the effect and
  finds the cutpoint that maximizes it (Sun et al., 2020).
* New reproduction scripts (Wu and Lin, 2024; Tian et al., 2025; Bai and
  Deng, 2023; Sun et al., 2020) and validation scripts (subgroup
  enrichment and Chen, Sun and Zhang, 2023; re-estimation in general
  designs; full data strategy; benefit-cost ratio).
* The volume and pages of Li et al. (2024, Journal of Biopharmaceutical
  Statistics) are added to the references.
* New vignettes `vignette("type1")` (the type I error rate over the
  cutpoint; Chen et al., 2018, Figure 1, and Deng et al., 2018),
  `vignette("binary")` (the tests of the exact calculation; Homma and
  Yoshida, 2026) and `vignette("estimation")` (bias and intervals of the
  estimates; Li et al., 2021; Bai et al., 2024). The pkgdown site groups
  the articles and shows the package logo.

# adaptive2in1 0.2.0

* `design_2in1()` gains the weighted (CHW) final test with
  `final_test = "chw"` and `chw_weight` (Bai and Deng, 2019), and sample
  size re-estimation of the Phase 3 path with `ssr`, a rule created by
  `ssr_2in1()`: the flexible 2-in-1 design of Li et al. (2024) and the CHW
  2-in-1 design of Cui et al. (2019). `cmin_2in1()` gives the smallest
  cutpoint for which the type I error rate under re-estimation does not
  exceed the level (Li et al., 2024). `oc_2in1()`, `type1_2in1()`,
  `analyze_2in1()` and `simulate_2in1()` (re-estimation for continuous and
  binary endpoints) handle these designs; `estimate_2in1()`, `size_2in1()`
  and the exact calculation for binary endpoints do not.
* `design_kin1()` specifies a general design at the level of the test
  statistics: a correlation matrix and a list of paths created by
  `path_kin1()`, each with a region of the decision statistics and its
  tests. It covers group sequential analyses (Zhang et al., 2024), several
  endpoints after expansion (Fan et al., 2020) and decisions over time
  (Chen et al., 2020). `corr_2in1()` builds the correlation matrix from the
  information of each statistic, and `bound_2in1()` gives group sequential
  boundaries from the spending functions of gsDesign (now imported).
* `graph_2in1()` specifies a graph of a sequentially rejective multiple
  test (Bretz et al., 2009), used with the argument `graph` of
  `design_kin1()` (Jin and Zhang, 2021). `paths_select()` creates the paths
  of the expansion of each treatment arm or endpoint (Jin and Zhang, 2022).
* For general designs, `oc_2in1()` computes the operating characteristics
  from the multivariate normal distribution or, with
  `method = "simulation"`, by simulation of the test statistics (needed for
  the rejection probabilities of single hypotheses with a graph).
  `type1_2in1()` computes the type I error rate, its maximum over the means
  of the decision statistics, and the sufficient conditions on the
  correlations under which it stays below a bound for any cutpoints.
  `analyze_2in1()` applies the decision and the tests, or the graph.
* New reproduction scripts in `inst/reproduce/` (Deng et al., 2018; Bai and
  Deng, 2019; Cui et al., 2019; Li et al., 2024; Fan et al., 2020) and
  validation scripts in `inst/validation/` (sample size re-estimation and
  the weighted test, the calculation engine of general designs, group
  sequential boundaries, type I error rates of the designs of Chen et al.,
  2020, Zhang et al., 2024, and Jin and Zhang, 2021, 2022, and the
  graphical approach against graphicalMCP).
* New vignette `vignette("extensions")` with an example from each article.

# adaptive2in1 0.1.0

* Initial version.
* `endpoint_continuous()`, `endpoint_binary()` and `endpoint_tte()` specify
  the endpoints, and `design_2in1()` specifies a 2-in-1 design with the same
  or different endpoints at the interim and the final analyses.
* `oc_2in1()` computes the probability of expansion, the power through each
  path and the expected sample size from the normal approximation or by
  simulation; `type1_2in1()` computes the type I error rate, including the
  maximum over a nuisance effect on the interim endpoint.
* `oc_2in1(method = "exact")` and `type1_2in1(method = "exact")` compute the
  operating characteristics and the test size for binary endpoints exactly
  (Homma and Yoshida, 2026), ported from the adaptive2in1binary package
  without its dependencies. For the Z-pooled and Boschloo tests, tables with
  the same value of the statistic count as equally extreme, as in the formula
  of the article (Appendix A); adaptive2in1binary accumulates them in their
  order, which changes some test sizes in the fourth decimal place.
* `cutpoint_2in1()` finds the cutpoint for a target probability of expansion
  and `size_2in1()` the sample sizes for a target power. With
  `method = "exact"`, `size_2in1()` finds the maximum sample size for binary
  endpoints by the exact calculation (Homma and Yoshida, 2026, formula (7)),
  ported from the adaptive2in1binary package.
* `simulate_2in1()` simulates the design from patient-level data.
* `analyze_2in1()` applies the interim decision and the final test, and
  `estimate_2in1()` gives the naive, mean unbiased, median unbiased and
  conditional bias adjusted estimates with confidence intervals. The standard
  errors of the conditional bias adjusted estimates use the exact covariance
  given the path by default, or the covariance of Bai et al. (2024,
  Appendices I and II) with `cba_se = "bai"`, which gave slightly too narrow
  intervals for `cba_s2` given the Phase 2 path in the validation.
