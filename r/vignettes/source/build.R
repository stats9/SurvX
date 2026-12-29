## Vignettes that are stored with their output, because computing them takes long: every file source/<name>.Rmd is run and
## written as <name>.Rmd (text, code, results) with its figures in figures/. Edit only the files in source/.
## Run from the directory r/vignettes with the present SurvX installed:
##   Rscript source/build.R            writes the vignettes
##   Rscript source/build.R --check    runs them again and compares with the stored ones (session information left out)
## Needed after every change of the package that can change a result, a printed output or a figure.
args <- commandArgs(TRUE)
check <- "--check" %in% args
files <- list.files("source", "[.]Rmd$")
stopifnot(length(files) > 0L)
work <- tempfile("vignettes"); dir.create(work)
file.copy("precomputed", work, recursive = TRUE)
file.copy(file.path("source", files), work)
read <- function(p) readLines(p, encoding = "UTF-8", warn = FALSE)
no_session <- function(x) { i <- grep("^sessionInfo\\(\\)$", x); if (length(i)) x[seq_len(i[1L])] else x }
bytes <- function(p) readBin(p, "raw", file.size(p))
bad <- 0L
if (!check) dir.create("figures", showWarnings = FALSE)
for (f in files) {
  name <- sub("[.]Rmd$", "", f)
  # the same steps as for an ordinary vignette, up to the conversion by pandoc
  run <- sprintf("rmarkdown::render('%s', run_pandoc = FALSE, clean = FALSE, quiet = TRUE, envir = new.env())", f)
  old <- setwd(work)
  code <- system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(run)), stdout = FALSE)
  setwd(old)
  if (code != 0L) stop("the vignette ", f, " does not run")
  x <- read(file.path(work, paste0(name, ".knit.md")))
  figs <- list.files(file.path(work, paste0(name, "_files"), "figure-html"), full.names = TRUE)
  x <- gsub(paste0(name, "_files/figure-html/"), paste0("figures/", name, "-"), x, fixed = TRUE)
  end <- which(x == "---")[2L]
  x <- c(x[seq_len(end)], "", sprintf("<!-- Written by source/build.R from source/%s: edit that file, not this one. -->", f), x[-seq_len(end)])
  to <- file.path("figures", paste0(name, "-", basename(figs)))
  if (check) {
    same <- file.exists(f) && identical(no_session(x), no_session(read(f)))
    fig <- vapply(seq_along(figs), function(i) file.exists(to[i]) && identical(bytes(figs[i]), bytes(to[i])), NA)
    cat(sprintf("%-24s text %s, figures the same: %d of %d\n", f, if (same) "the same" else "DIFFERENT", sum(fig), length(fig)))
    if (!same) { a <- no_session(x); b <- if (file.exists(f)) no_session(read(f)) else character(); print(utils::head(setdiff(a, b), 10L)) }
    bad <- bad + !same + sum(!fig)
  } else {
    unlink(list.files("figures", paste0("^", name, "-"), full.names = TRUE))
    file.copy(figs, to)
    con <- file(f, "wb"); writeLines(enc2utf8(x), con, sep = "\n", useBytes = TRUE); close(con)
    cat(sprintf("%-24s %d figures\n", f, length(figs)))
  }
}
if (bad > 0L) quit(status = 1L)
