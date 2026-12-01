# =============================================================================
# data_generate_main.R
#
# Computation stage for the manuscript figures and tables of the adaptive2in1
# article ([[short description of the article]]).
#
# This script performs all numerical computation and writes the results to
# inst/scripts/data/. The companion script table_and_figure_manuscript.R
# reads these files and produces the figures and the LaTeX tables without
# any computation.
#
# Usage
#   Open adaptive2in1.Rproj (the working directory must be the package root), load
#   the package, and source this file:
#     devtools::load_all()
#     source("inst/scripts/data_generate_main.R")
#   Parts of the computation can be skipped with the logical vector RUN below;
#   the data files of the skipped parts are left unchanged.
#
# Required packages: adaptive2in1
#
# Running time (rough guide; the time of each step is written to the log)
#   [[part]] : [[time]]
#
# Outputs (relative to the package root)
#   inst/scripts/data/fig1_data.rds    Figure 1 ([[content]])
#   inst/scripts/data/csv/*.csv        Data frames of the .rds files as CSV
#   inst/scripts/data/data_generate_main.log
#   inst/scripts/data/sessionInfo_data_generate_main.txt
# =============================================================================

# --------------------------------------------------------------------------- #
# Working directory and packages
# --------------------------------------------------------------------------- #
if (!file.exists("DESCRIPTION") ||
    !identical(unname(read.dcf("DESCRIPTION", fields = "Package")[1L, 1L]),
               "adaptive2in1")) {
  stop("Run this script from the root of the adaptive2in1 package ",
       "(open adaptive2in1.Rproj first).", call. = FALSE)
}
# A version loaded by devtools::load_all() is used if present; otherwise the
# installed package is loaded.
if (!requireNamespace("adaptive2in1", quietly = TRUE)) {
  stop("The adaptive2in1 package is neither loaded nor installed.", call. = FALSE)
}

# Parts of the computation to run. RUN can also be assigned before this
# file is sourced to rerun only some parts, e.g.
#   RUN <- c(fig1 = TRUE)
if (!exists("RUN", inherits = FALSE)) {
  RUN <- c(fig1 = TRUE)   # Figure 1
}
if (!is.logical(RUN) || !setequal(names(RUN), c("fig1"))) {
  stop("RUN must be a logical vector with the element fig1.", call. = FALSE)
}

# --------------------------------------------------------------------------- #
# Output location and logging
# --------------------------------------------------------------------------- #
data_dir <- file.path("inst", "scripts", "data")
csv_dir  <- file.path(data_dir, "csv")
if (!dir.exists(csv_dir)) dir.create(csv_dir, recursive = TRUE)

log_file <- file.path(data_dir, "data_generate_main.log")
cat(sprintf("data_generate_main.R log -- %s\n", format(Sys.time())),
    file = log_file, append = FALSE)

log_msg <- function(...) {
  msg <- sprintf(...)
  cat(msg, "\n", sep = "", file = log_file, append = TRUE)
  message(msg)
}

# Evaluate an expression, log its running time, and write its warnings to
# the log instead of the console
run_step <- function(label, expr) {
  t0  <- proc.time()[["elapsed"]]
  val <- withCallingHandlers(expr, warning = function(w) {
    log_msg("  [warning] %s: %s", label, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  log_msg("%-44s %8.1f sec", label, proc.time()[["elapsed"]] - t0)
  val
}

# Save a list as .rds and each of its data frame elements as .csv
save_data <- function(obj, name) {
  obj$settings <- SETTINGS
  obj$meta     <- META
  saveRDS(obj, file.path(data_dir, paste0(name, ".rds")))
  for (el in names(obj)) {
    if (is.data.frame(obj[[el]])) {
      utils::write.csv(obj[[el]],
                       file.path(csv_dir, paste0(name, "_", el, ".csv")),
                       row.names = FALSE)
    }
  }
  log_msg("Saved %s", file.path(data_dir, paste0(name, ".rds")))
}

# Short commit hash and modified tracked files of the package repository
git_info <- function() {
  run_git <- function(args) {
    out <- tryCatch(suppressWarnings(system2("git", args, stdout = TRUE,
                                             stderr = FALSE)),
                    error = function(e) NULL)
    if (is.null(out) || !is.null(attr(out, "status"))) NULL else out
  }
  hash  <- run_git(c("rev-parse", "--short", "HEAD"))
  dirty <- run_git(c("status", "--porcelain", "--untracked-files=no"))
  list(commit   = if (length(hash) == 1L) hash else NA_character_,
       modified = if (is.null(dirty)) character(0) else trimws(dirty))
}

GIT  <- git_info()
META <- list(date            = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
             adaptive2in1_version = as.character(getNamespaceVersion("adaptive2in1")),
             adaptive2in1_path    = getNamespaceInfo("adaptive2in1", "path"),
             git_commit      = GIT$commit,
             git_modified    = GIT$modified,
             R_version       = R.version.string)

log_msg("adaptive2in1 %s loaded from %s", META$adaptive2in1_version, META$adaptive2in1_path)
log_msg("git commit %s; modified tracked files: %s", META$git_commit,
        if (length(META$git_modified) == 0L) "none" else
          paste(META$git_modified, collapse = "; "))

# =============================================================================
# Common settings
# =============================================================================
SETTINGS <- list(
  SEED = 20260101          # [[settings of the numerical studies]]
)

# =============================================================================
# Figure 1: [[content]]
# =============================================================================
if (RUN[["fig1"]]) {
  fig1 <- run_step("Figure 1", {
    set.seed(SETTINGS$SEED)
    # [[computation with the functions of adaptive2in1]]
    list(curve = data.frame(x = numeric(0), y = numeric(0)))
  })
  save_data(fig1, "fig1_data")
}

# =============================================================================
# Record the execution environment for reproducibility
# =============================================================================
writeLines(
  capture.output(sessionInfo()),
  file.path(data_dir, "sessionInfo_data_generate_main.txt")
)

log_msg("All requested data written to '%s/'.", data_dir)

# A RUN assigned for this run must not carry over to the next one
rm(RUN)
