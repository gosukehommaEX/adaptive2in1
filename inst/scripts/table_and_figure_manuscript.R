# =============================================================================
# table_and_figure_manuscript.R
#
# Rendering stage for the manuscript figures and tables of the adaptive2in1
# article. This script reads the data written by data_generate_main.R
# (inst/scripts/data/*.rds) and produces the figures, the LaTeX tables and
# the ledger of the numbers cited in the text. It performs no numerical
# computation, so figures and tables can be adjusted without re-running
# data_generate_main.R.
#
# Usage
#   Open adaptive2in1.Rproj (the working directory must be the package root) and
#   source this file:
#     source("inst/scripts/table_and_figure_manuscript.R")
#
# Prerequisite
#   inst/scripts/data/fig1_data.rds produced by data_generate_main.R.
#
# Required packages: ggplot2
#
# Outputs (relative to the package root)
#   inst/scripts/results/Figure1.eps               Figure 1 (800 dpi EPS)
#   inst/scripts/results/table1_<content>.tex      Table 1
#   inst/scripts/results/manuscript_numbers.csv    Ledger of cited numbers
#   inst/scripts/results/slides/                   Figures for the slides
#
# In the manuscript, each table is included with \input{table1_<content>}
# and each figure with \includegraphics[width=\textwidth]{Figure1.eps}; the
# captions of the figures are written in the manuscript, those of the tables
# here. The tables use the rules of the booktabs package.
# =============================================================================

if (!file.exists("DESCRIPTION") ||
    !identical(unname(read.dcf("DESCRIPTION", fields = "Package")[1L, 1L]),
               "adaptive2in1")) {
  stop("Run this script from the root of the adaptive2in1 package ",
       "(open adaptive2in1.Rproj first).", call. = FALSE)
}

library(ggplot2)

# --------------------------------------------------------------------------- #
# Read the data produced by data_generate_main.R
# --------------------------------------------------------------------------- #
data_dir    <- file.path("inst", "scripts", "data")
results_dir <- file.path("inst", "scripts", "results")
slides_dir  <- file.path(results_dir, "slides")
for (d in c(results_dir, slides_dir)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

read_data <- function(name) {
  path <- file.path(data_dir, paste0(name, ".rds"))
  if (!file.exists(path)) {
    stop(sprintf("'%s' not found; run data_generate_main.R first.", path),
         call. = FALSE)
  }
  readRDS(path)
}

fig1_data <- read_data("fig1_data")
SET <- fig1_data$settings

# --------------------------------------------------------------------------- #
# Plotting constants
# --------------------------------------------------------------------------- #
BASE_SIZE <- 24                  # base font size of the article figures
LW        <- 1.2                 # line width
PS        <- 3                   # point size
LKW       <- unit(2.5, "cm")     # legend key width
DPI       <- 800                 # resolution of the EPS output

# Figures for the slides of a conference talk (4:3 beamer frame, 128 mm by
# 96 mm, text width 116 mm): saved at the size at which they are shown, so
# that BASE_SIZE_SLIDE is the size of the letters on the slide
SLIDE_WIDTH     <- 4.6           # inches (116 mm, \textwidth of the frame)
SLIDE_HEIGHT    <- 2.9           # inches (below the frame title and subtitle)
BASE_SIZE_SLIDE <- 10            # points

# Okabe-Ito colour palette (colour-blind friendly)
OKABE <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
           "#0072B2", "#D55E00", "#CC79A7", "#000000")

# --------------------------------------------------------------------------- #
# Rendering helpers
# --------------------------------------------------------------------------- #
theme_paper <- function(base_size = BASE_SIZE) {
  theme_bw(base_size = base_size) +
    theme(strip.background = element_rect(fill = "white", colour = "black"),
          strip.text       = element_text(face = "plain"),
          panel.grid.minor = element_blank(),
          legend.position  = "bottom",
          legend.box       = "vertical",
          legend.key.width = LKW,
          legend.spacing.y = unit(0.1, "cm"),
          plot.margin      = margin(8, 14, 8, 8))
}

# Save a figure as an 800 dpi EPS file, the only format used in the
# manuscript. The cairo device embeds the fonts; fallback_resolution is the
# resolution of the parts rasterised for transparency (72 dpi by default).
# A PDF for viewing is written next to it only when preview = TRUE, and is
# never copied to the manuscript.
use_cairo <- isTRUE(capabilities("cairo"))
save_figure <- function(plot, name, width, height, dir = results_dir,
                        preview = FALSE) {
  f_eps <- file.path(dir, paste0(name, ".eps"))
  if (use_cairo) {
    ggsave(f_eps, plot, device = grDevices::cairo_ps, width = width,
           height = height, units = "in", dpi = DPI,
           fallback_resolution = DPI, onefile = FALSE)
  } else {
    ggsave(f_eps, plot, device = "eps", width = width, height = height,
           units = "in", dpi = DPI)
  }
  if (preview) {
    ggsave(file.path(dir, paste0(name, ".pdf")), plot, width = width,
           height = height, units = "in")
  }
  message("Figure saved: ", f_eps)
}

# Save a figure for the slides at the size of the frame
save_slide_figure <- function(plot, name) {
  save_figure(plot + theme_paper(BASE_SIZE_SLIDE), name, width = SLIDE_WIDTH,
              height = SLIDE_HEIGHT, dir = slides_dir)
}

write_tex <- function(lines, filename) {
  writeLines(lines, con = filename)
  message("LaTeX table saved: ", filename)
}

# Fixed-point formatting; NA becomes "---"
fmt <- function(x, digits = 3, na = "---") {
  ifelse(is.na(x), na, sprintf(paste0("%.", digits, "f"), x))
}

# =============================================================================
# Figure 1: [[content]]
# =============================================================================
p1 <- ggplot(fig1_data$curve, aes(x = .data$x, y = .data$y)) +
  geom_line(linewidth = LW) +
  labs(x = "[[x label]]", y = "[[y label]]") +
  theme_paper()
save_figure(p1, "Figure1", width = 12, height = 9)
save_slide_figure(p1, "Figure1_slide")

# =============================================================================
# Table 1: [[content]] (the table environment with caption, label and notes)
# =============================================================================
tab1_lines <- c(
  "\\begin{table}[p]",
  "\\centering",
  "\\caption{[[Caption, with the numbers taken from the data]]}",
  "\\label{tab:[[label]]}",
  "\\begin{tabular}{lr}",
  "\\toprule",
  "[[Column 1]] & [[Column 2]] \\\\",
  "\\midrule",
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table}"
)
write_tex(tab1_lines, file.path(results_dir, "table1_[[content]].tex"))

# =============================================================================
# Ledger of the numbers cited in the text: results/manuscript_numbers.csv
#   key          identifier used in number_locations.csv
#   value        unrounded value
#   digits       number of decimals in the text
#   text         value formatted with 'digits' (to be transcribed)
#   description  what the number is
#   source       data file and element
# =============================================================================
ledger <- list()
add_num <- function(key, value, digits, description, source) {
  if (key %in% names(ledger)) {
    stop(sprintf("Duplicated ledger key '%s'.", key), call. = FALSE)
  }
  if (length(value) != 1L || !is.finite(value)) {
    stop(sprintf("Ledger value '%s' must be a single finite number.", key),
         call. = FALSE)
  }
  ledger[[key]] <<- data.frame(key = key, value = value, digits = digits,
                               text = sprintf(paste0("%.", digits, "f"),
                                              value),
                               description = description, source = source,
                               stringsAsFactors = FALSE)
}

# A difference that the text states between two values shown in a table is
# computed from the values as the table displays them (formatted with the
# decimals of the table by sprintf(), as fmt() does), so that the reader
# obtains it from the table and the text needs no remark on rounding.
#   a, b          unrounded values shown in the table
#   digits_table  number of decimals in the table
add_diff <- function(key, a, b, digits_table, digits, description, source) {
  shown <- function(x) as.numeric(sprintf(paste0("%.", digits_table, "f"), x))
  add_num(key, shown(a) - shown(b), digits, description, source)
}

# add_num("[[key]]", [[value]], [[digits]], "[[description]]", "[[source]]")
# add_diff("[[key]]", [[a]], [[b]], [[digits_table]], [[digits]],
#          "[[description]]", "[[source]]")

ledger_df <- if (length(ledger) > 0L) do.call(rbind, ledger) else
  data.frame(key = character(0), value = numeric(0), digits = integer(0),
             text = character(0), description = character(0),
             source = character(0))
rownames(ledger_df) <- NULL
utils::write.csv(ledger_df, file.path(results_dir, "manuscript_numbers.csv"),
                 row.names = FALSE)
message("Ledger saved: ", file.path(results_dir, "manuscript_numbers.csv"),
        " (", nrow(ledger_df), " numbers)")
