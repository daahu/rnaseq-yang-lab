# Set up (first time) or restore the R environment for analysis/ with renv.
#   cd analysis && Rscript setup_renv.R      (or: make setup-r)
#
# First run (no renv.lock yet): initialises renv, installs the packages below, writes renv.lock.
#   -> commit analysis/renv.lock, analysis/.Rprofile, analysis/renv/activate.R, analysis/renv/settings.json
# Later runs / other machines: restores exactly the versions in renv.lock.

options(repos = c(CRAN = "https://cloud.r-project.org"))
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")

cran <- c("yaml", "jsonlite", "ggplot2", "ggrepel", "patchwork", "scales", "matrixStats", "pheatmap",
          "DT", "plotly", "knitr", "rmarkdown", "ashr", "BiocManager")
bioc <- c("DESeq2", "apeglm", "clusterProfiler")

if (file.exists("renv.lock")) {
  renv::restore(prompt = FALSE)
} else {
  renv::init(bare = TRUE, restart = FALSE)
  renv::install(c(cran, paste0("bioc::", bioc)), prompt = FALSE)
  renv::snapshot(type = "all", prompt = FALSE)
}
message("R environment ready: ", R.version.string)
