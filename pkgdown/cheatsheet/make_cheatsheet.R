# Runs the R code of the cheat sheet and draws its figures.
#
# The cheat sheet pkgdown/assets/cheatsheet/adaptive2in1_cheatsheet.html is
# copied to docs/cheatsheet/ by pkgdown::build_site(). Run this script from
# the root of the package, after installing the package, before each build
# of the site:
#   devtools::install()
#   source("pkgdown/cheatsheet/make_cheatsheet.R")
#
# The script
#   1. runs the R code blocks of the sheet (<pre><code class="language-r">)
#      in their order in one environment, except those with
#      data-run="false"; an error or a warning is a failure;
#   2. saves the plot of each block with data-figure="name" to
#      figures/name.png (data-width and data-height in inches, by default
#      6.4 and 3.6);
#   3. copies the logo of the package to figures/logo.png;
#   4. checks that the versions on the sheet are the version of the package,
#      that the functions named on the sheet are exported, that each figure
#      of the sheet is drawn by a code block, that the links to the
#      reference and the articles point to existing pages, and that the
#      statements of the sheet listed in `claims` below hold;
#   5. writes one row per check to pkgdown/cheatsheet/make_cheatsheet_log.csv
#      and stops if a check fails.
# When the code or the text of the sheet changes, update `claims` with it.

sheet_dir <- file.path("pkgdown", "assets", "cheatsheet")
sheet <- file.path(sheet_dir, "adaptive2in1_cheatsheet.html")
fig_dir <- file.path(sheet_dir, "figures")
log_file <- file.path("pkgdown", "cheatsheet", "make_cheatsheet_log.csv")

if (!file.exists("DESCRIPTION") ||
    read.dcf("DESCRIPTION", fields = "Package")[1, 1] != "adaptive2in1" ||
    !file.exists(sheet)) {
  stop("Run this script from the root of the adaptive2in1 package.")
}
dir.create(fig_dir, showWarnings = FALSE)

html <- paste(readLines(sheet, encoding = "UTF-8", warn = FALSE),
              collapse = "\n")
log <- data.frame(check = character(0), status = character(0),
                  detail = character(0))
add_log <- function(check, ok, detail = "") {
  log[nrow(log) + 1L, ] <<- list(check, if (ok) "PASS" else "FAIL", detail)
}
first_match <- function(x, pattern) {
  r <- regmatches(x, regexec(pattern, x, perl = TRUE))[[1]]
  if (length(r) > 1L) r[-1L] else character(0)
}
all_matches <- function(x, pattern) {
  m <- regmatches(x, gregexpr(pattern, x, perl = TRUE))[[1]]
  vapply(m, function(s) first_match(s, pattern)[1L], character(1),
         USE.NAMES = FALSE)
}
unescape <- function(s) {
  s <- gsub("&lt;", "<", s, fixed = TRUE)
  s <- gsub("&gt;", ">", s, fixed = TRUE)
  s <- gsub("&quot;", "\"", s, fixed = TRUE)
  s <- gsub("&#39;", "'", s, fixed = TRUE)
  gsub("&amp;", "&", s, fixed = TRUE)
}

# 1-2. Run the code blocks and draw the figures
block_pattern <- '(?s)<pre><code class="language-r"([^>]*)>(.*?)</code></pre>'
blocks <- regmatches(html, gregexpr(block_pattern, html, perl = TRUE))[[1]]
device <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else "png"
env <- new.env(parent = globalenv())
figures <- character(0)
for (i in seq_along(blocks)) {
  parts <- first_match(blocks[i], block_pattern)
  attrs <- parts[1L]
  code <- unescape(parts[2L])
  run <- first_match(attrs, 'data-run="([^"]*)"')
  figure <- first_match(attrs, 'data-figure="([^"]*)"')
  label <- sprintf("block %d (%s)", i, sub("\n.*", "", code))
  if (length(run) == 1L && run == "false") {
    add_log(label, TRUE, "not run (data-run = false)")
    next
  }
  last_plot <- NULL
  problem <- NULL
  tryCatch(withCallingHandlers({
    for (e in parse(text = code, keep.source = FALSE)) {
      res <- withVisible(eval(e, env))
      if (res$visible) {
        if (inherits(res$value, "ggplot")) {
          last_plot <- res$value
        } else {
          utils::capture.output(print(res$value))
        }
      }
    }
  }, warning = function(w) {
    problem <<- paste("warning:", conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) {
    problem <<- paste("error:", conditionMessage(e))
  })
  if (length(figure) == 1L) {
    figures <- c(figures, figure)
    if (is.null(last_plot)) {
      problem <- c(problem, "no ggplot object for the figure")
    } else {
      width <- as.numeric(first_match(attrs, 'data-width="([^"]*)"'))
      height <- as.numeric(first_match(attrs, 'data-height="([^"]*)"'))
      ggplot2::ggsave(file.path(fig_dir, paste0(figure, ".png")), last_plot,
                      width = if (length(width) == 1L) width else 6.4,
                      height = if (length(height) == 1L) height else 3.6,
                      units = "in", dpi = 200, bg = "white", device = device)
    }
  }
  add_log(label, is.null(problem),
          if (is.null(problem)) {
            if (length(figure) == 1L) paste0("figures/", figure, ".png") else ""
          } else {
            paste(problem, collapse = "; ")
          })
}

# 3. Logo of the package
logo <- file.path("man", "figures", "logo.png")
file.copy(logo, file.path(fig_dir, "logo.png"), overwrite = TRUE)
add_log("logo copied from man/figures/logo.png",
        unname(tools::md5sum(logo)) ==
          unname(tools::md5sum(file.path(fig_dir, "logo.png"))))

# 4. Versions, functions, figures and links
version <- read.dcf("DESCRIPTION", fields = "Version")[1, 1]
on_sheet <- unique(c(
  all_matches(html, "adaptive2in1 ([0-9]+\\.[0-9]+\\.[0-9]+)"),
  all_matches(html, "version ([0-9]+\\.[0-9]+\\.[0-9]+)")))
add_log("versions on the sheet equal DESCRIPTION",
        length(on_sheet) > 0L && all(on_sheet == version),
        paste("sheet:", paste(on_sheet, collapse = ", "),
              "; DESCRIPTION:", version))
installed <- as.character(utils::packageVersion("adaptive2in1"))
add_log("installed version equals DESCRIPTION", installed == version,
        if (installed == version) "" else
          paste("installed:", installed, "; run devtools::install() first"))

exported <- getNamespaceExports("adaptive2in1")
named <- unique(all_matches(
  html, "\\b([a-z][a-z0-9_]*_(?:2in1|kin1)|endpoint_[a-z]+|paths_[a-z]+)\\("))
missing_fn <- setdiff(named, exported)
add_log(sprintf("%d functions named on the sheet are exported", length(named)),
        length(missing_fn) == 0L, paste(missing_fn, collapse = ", "))

used <- all_matches(html, 'src="figures/([^"/]+)\\.png"')
add_log("each figure of the sheet is drawn by a code block",
        setequal(setdiff(used, "logo"), figures) && !anyDuplicated(figures),
        paste("img:", paste(used, collapse = ", ")))
stale <- setdiff(sub("\\.png$", "", list.files(fig_dir, "\\.png$")), used)
add_log("no unused files in figures/", length(stale) == 0L,
        if (length(stale)) {
          paste("move to _to_delete/:", paste0(stale, ".png", collapse = ", "))
        } else "")

refs <- unique(all_matches(html, 'href="\\.\\./reference/([^"/]+)\\.html"'))
bad_refs <- refs[refs != "index" &
                   !file.exists(file.path("man", paste0(refs, ".Rd")))]
add_log(sprintf("%d links to reference pages", length(refs)),
        length(bad_refs) == 0L, paste(bad_refs, collapse = ", "))
arts <- unique(all_matches(html, 'href="\\.\\./articles/([^"/]+)\\.html"'))
bad_arts <- arts[!file.exists(file.path("vignettes", paste0(arts, ".Rmd"))) &
                   !file.exists(file.path("vignettes", "articles",
                                          paste0(arts, ".Rmd")))]
add_log(sprintf("%d links to articles", length(arts)),
        length(bad_arts) == 0L, paste(bad_arts, collapse = ", "))

# Statements of the sheet, evaluated with the objects of the code blocks
claims <- list(
  "defaults: alpha 0.025, allocation 0.5, sd 1, median_ctl 12" = quote(
    formals(design_2in1)$alpha == 0.025 &&
      formals(design_2in1)$allocation == 0.5 &&
      formals(endpoint_continuous)$sd == 1 &&
      formals(endpoint_tte)$median_ctl == 12),
  "type I error rate: corr(X, Z) = 0.4 holds, 0.7 exceeds the level" = quote(
    isTRUE(type1_2in1(chen(0.4))$condition) &&
      type1_2in1(chen(0.4))$max_type1 <= 0.025 + 1e-8 &&
      isFALSE(type1_2in1(chen(0.7))$condition) &&
      type1_2in1(chen(0.7))$max_type1 > 0.025),
  "size_2in1(): power of the new design at least 0.9" = quote(
    oc_2in1(s$design)$power >= 0.9),
  "analyze_2in1(): z_x = 1.8 expands to Phase 3" = quote(
    analyze_2in1(des, z_x = 1.8)$path == "phase3"),
  "estimate_2in1(): five estimates, the mean unbiased one without interval" =
    quote(length(est$estimate) == 5L &&
            identical(which(is.na(est$lower)), 2L) &&
            est$method[2] == "mean_unbiased"),
  "CHW test: type I error rate equals the level" = quote(
    abs(type1_2in1(des_w)$type1 - 0.025) < 1e-8),
  "re-estimation: type I error rate above 0.025 at cutpoint 0" = quote(
    type1_2in1(des_s)$type1 > 0.025 && cmin_2in1(des_s) > 0)
)
for (k in names(claims)) {
  ok <- tryCatch(isTRUE(eval(claims[[k]], env)), error = function(e) FALSE)
  add_log(paste("claim:", k), ok)
}

# 5. Log
utils::write.csv(log, log_file, row.names = FALSE)
n_fail <- sum(log$status == "FAIL")
message(sprintf("make_cheatsheet.R: %d PASS, %d FAIL (log: %s)",
                sum(log$status == "PASS"), n_fail, log_file))
if (n_fail > 0L) {
  stop("Some checks of the cheat sheet failed; see ", log_file, ".")
}
