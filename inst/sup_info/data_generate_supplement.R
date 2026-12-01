# =============================================================================
# data_generate_supplement.R
#
# Computation stage for the Supporting Information of the adaptive2in1 article.
# It writes the results to inst/sup_info/data/, which
# table_and_figure_supplement.R reads. The structure and the helpers are
# those of inst/scripts/data_generate_main.R.
#
# Usage
#   Open adaptive2in1.Rproj, load the package, and source this file:
#     devtools::load_all()
#     source("inst/sup_info/data_generate_supplement.R")
#
# Outputs (relative to the package root)
#   inst/sup_info/data/figS1_data.rds   Figure S1 ([[content]])
#   inst/sup_info/data/sessionInfo_data_generate_supplement.txt
# =============================================================================

if (!file.exists("DESCRIPTION") ||
    !identical(unname(read.dcf("DESCRIPTION", fields = "Package")[1L, 1L]),
               "adaptive2in1")) {
  stop("Run this script from the root of the adaptive2in1 package ",
       "(open adaptive2in1.Rproj first).", call. = FALSE)
}

data_dir <- file.path("inst", "sup_info", "data")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

# =============================================================================
# Figure S1: [[content]]
# =============================================================================
figS1 <- list(curve = data.frame(x = numeric(0), y = numeric(0)))
saveRDS(figS1, file.path(data_dir, "figS1_data.rds"))

writeLines(
  capture.output(sessionInfo()),
  file.path(data_dir, "sessionInfo_data_generate_supplement.txt")
)
