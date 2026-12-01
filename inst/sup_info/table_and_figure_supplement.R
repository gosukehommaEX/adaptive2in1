# =============================================================================
# table_and_figure_supplement.R
#
# Rendering stage for the Supporting Information of the adaptive2in1 article. It
# reads inst/sup_info/data/*.rds and produces the figures (800 dpi EPS), the
# LaTeX tables and the ledger of the numbers cited in the Supporting
# Information, without any computation. The helpers are those of
# inst/scripts/table_and_figure_manuscript.R.
#
# Usage
#   Open adaptive2in1.Rproj and source this file:
#     source("inst/sup_info/table_and_figure_supplement.R")
#
# Outputs (relative to the package root)
#   inst/sup_info/results/FigureS1.eps
#   inst/sup_info/results/supplement_numbers.csv   Ledger of cited numbers
# =============================================================================

if (!file.exists("DESCRIPTION") ||
    !identical(unname(read.dcf("DESCRIPTION", fields = "Package")[1L, 1L]),
               "adaptive2in1")) {
  stop("Run this script from the root of the adaptive2in1 package ",
       "(open adaptive2in1.Rproj first).", call. = FALSE)
}

library(ggplot2)

data_dir    <- file.path("inst", "sup_info", "data")
results_dir <- file.path("inst", "sup_info", "results")
if (!dir.exists(results_dir)) dir.create(results_dir, recursive = TRUE)

BASE_SIZE <- 24
LW        <- 1.2
DPI       <- 800

# Save a figure as an 800 dpi EPS file (see table_and_figure_manuscript.R)
use_cairo <- isTRUE(capabilities("cairo"))
save_figure <- function(plot, name, width, height) {
  f_eps <- file.path(results_dir, paste0(name, ".eps"))
  if (use_cairo) {
    ggsave(f_eps, plot, device = grDevices::cairo_ps, width = width,
           height = height, units = "in", dpi = DPI,
           fallback_resolution = DPI, onefile = FALSE)
  } else {
    ggsave(f_eps, plot, device = "eps", width = width, height = height,
           units = "in", dpi = DPI)
  }
  message("Figure saved: ", f_eps)
}

figS1_data <- readRDS(file.path(data_dir, "figS1_data.rds"))
pS1 <- ggplot(figS1_data$curve, aes(x = .data$x, y = .data$y)) +
  geom_line(linewidth = LW) +
  theme_bw(base_size = BASE_SIZE)
save_figure(pS1, "FigureS1", width = 12, height = 9)

# Ledger of the numbers cited in the Supporting Information (same columns as
# manuscript_numbers.csv; keys must differ from those of the manuscript)
ledger_df <- data.frame(key = character(0), value = numeric(0),
                        digits = integer(0), text = character(0),
                        description = character(0), source = character(0))
utils::write.csv(ledger_df, file.path(results_dir, "supplement_numbers.csv"),
                 row.names = FALSE)
