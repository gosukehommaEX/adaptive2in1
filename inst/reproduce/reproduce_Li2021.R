# Reproduction of Li et al. (2021), Statistics in Medicine 40:2556-2577,
# Section 5.2: "Given 2n1 = 50, for the c value within the range from 0.5 to
# 2, the probability of going to Phase II varies from 15.9% to 69.1% for
# theta = 0.3, from 6.7% to 50.0% for theta = 0.4 and from 2.3% to 30.9% for
# theta = 0.5."
#
# In the package, 2n1 = 50 patients per arm with unit variance is a total of
# 100 patients at the interim analysis (Phase 2: 200, Phase 3: 600).
#
# Run from the package root after devtools::load_all():
#   source("inst/reproduce/reproduce_Li2021.R")

TAMPER <- FALSE  # TRUE adds 0.01 to the package values (the check must FAIL)
out_dir <- file.path("inst", "reproduce", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

published <- data.frame(
  theta = c(0.3, 0.3, 0.4, 0.4, 0.5, 0.5),
  cutpoint = c(0.5, 2, 0.5, 2, 0.5, 2),
  published = c(0.159, 0.691, 0.067, 0.500, 0.023, 0.309)
)
published$package <- mapply(function(th, cp) {
  des <- design_2in1(y = endpoint_continuous(delta = th),
                     n = c(100, 200, 600), cutpoint = cp)
  1 - oc_2in1(des)$prob_expand
}, published$theta, published$cutpoint)
if (TAMPER) published$package <- published$package + 0.01
published$difference <- published$package - published$published
# The article gives 3 decimals (percentages with one decimal)
published$verdict <- ifelse(abs(published$difference) <= 0.0005, "PASS",
                            "FAIL")
published$item <- sprintf("P(stay in Phase 2), theta = %.1f, c = %.1f",
                          published$theta, published$cutpoint)
res <- published[c("item", "published", "package", "difference", "verdict")]
utils::write.csv(res, file.path(out_dir, "reproduce_Li2021.csv"),
                 row.names = FALSE)
print(res)
