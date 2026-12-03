# Reproduction of Sun, Li, Chen and Zhao (2020), Statistics in
# Biopharmaceutical Research 12:224-233 (Advanced utilization of
# intermediate endpoints for making optimized cost-effective decisions in
# seamless Phase II/III oncology trials, doi:10.1080/19466315.2019.1665578):
# Section 4 (2-in-1 design) and Table 2.
#
# Setting: X and Y are the ORR (interim analysis and Phase 2 final analysis
# of 240 patients), Z is OS in Phase 3 (460 events), all tested at
# one-sided 0.025. The prior has two scenarios: ORR improved by 20% with OS
# hazard ratio 0.74 (probability pi), and no effect. The benefit-cost ratio
# (bcr_2in1()) uses relative values 1:3 of a positive Phase 2 and a
# positive Phase 3 result, M_II = 240 and M_A = 360; the cutpoint is on the
# scale of the observed ORR difference.
#
# The article does not give the ORR of the control group, the number of
# patients of the interim analysis or the correlations. The values used
# here are back-solved from the probabilities of expansion of the text
# (80%, 44% and 14%): ORR 0.3 in the control group, 40 patients per group
# at the interim analysis (corr(X, Y) = sqrt(80 / 240)) and corr(X, Z) = 0
# (with corr(X, Z) = 0.3 the optimal cutpoint is about 0.12). All values
# are therefore given for information (INFO).
#
# Run from the package root after devtools::load_all():
#   source("inst/reproduce/reproduce_Sun2020.R")   # a few seconds

out_dir <- file.path("inst", "reproduce", "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
rows <- list()
add_info <- function(item, published, package) {
  rows[[length(rows) + 1L]] <<- data.frame(
    item = item, published = published, package = package,
    difference = package - published, verdict = "INFO")
}

sun <- function(p_trt, hr) {
  design_2in1(y = endpoint_binary(p_trt = p_trt, p_ctl = 0.3),
              z = endpoint_tte(hr = hr), n = c(80, 240, 460),
              cutpoint = 0.1, cutpoint_scale = "effect",
              stat_corr = c(xy = sqrt(80 / 240), xz = 0))
}
scen <- list(alternative = sun(0.5, 0.74), null = sun(0.3, 1))
grid <- seq(-0.1, 0.3, by = 0.005)

# Section 4.3: optimal cutpoint, probabilities of expansion and of a
# negative Phase 3 result (pi = 0.5, relative values 1:3)
b <- bcr_2in1(scen, prior = c(0.5, 0.5), cutpoint = grid)
opt <- b$optimum
add_info("Section 4.3, optimal cutpoint (ORR improvement)", 0.11,
         opt$cutpoint)
add_info("Section 4.3, probability of expansion, ORR improvement 20%", 0.80,
         opt$prob_expand_alternative)
mid <- oc_2in1(do.call(design_2in1, utils::modifyList(
  sun(0.4, 0.74)$args, list(cutpoint = opt$cutpoint))))
add_info("Section 4.3, probability of expansion, ORR improvement 10%", 0.44,
         mid$prob_expand)
add_info("Section 4.3, probability of expansion, ORR improvement 0%", 0.14,
         opt$prob_expand_null)
add_info("Section 4.3, probability of a negative Phase 3, 2-in-1 design",
         0.22, opt$prob_negative_phase3)
# Direct Phase 3: 1 - pi (1 - beta) - (1 - pi) alpha with the power of the
# Phase 3 test of 460 events
pow3 <- stats::pnorm(scen$alternative$mean[["z"]] - stats::qnorm(0.975))
add_info("Section 4.3, probability of a negative Phase 3, direct Phase 3",
         0.54, 1 - 0.5 * pow3 - 0.5 * 0.025)

# Table 2: optimal cutpoints for three priors and two relative values
tab2 <- data.frame(pi = rep(c(1 / 3, 1 / 2, 2 / 3), each = 2),
                   v3 = rep(c(3, 5), 3),
                   published = c(0.12, 0.10, 0.11, 0.09, 0.10, 0.08))
for (i in seq_len(nrow(tab2))) {
  bi <- bcr_2in1(scen, prior = c(tab2$pi[i], 1 - tab2$pi[i]),
                 cutpoint = grid, value = c(phase2 = 1, phase3 = tab2$v3[i]))
  add_info(sprintf("Table 2, P(HR = 0.74) = %.3f, relative value 1:%d",
                   tab2$pi[i], tab2$v3[i]),
           tab2$published[i], bi$optimum$cutpoint)
}

res <- do.call(rbind, rows)
utils::write.csv(res, file.path(out_dir, "reproduce_Sun2020.csv"),
                 row.names = FALSE)
print(table(res$verdict))
print(res, row.names = FALSE)
