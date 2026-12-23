# Optional setup; run once in a fresh R session and then restart R.
# Do not update already-working packages automatically.
options(repos = c(CRAN = "https://cloud.r-project.org"))
cran <- c("Seurat", "SeuratObject", "Matrix", "dplyr", "ggplot2", "patchwork",
  "pheatmap", "ggrepel", "igraph", "ggraph", "tidygraph", "scales")
bioc <- c("clusterProfiler", "org.Hs.eg.db")
missing <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
missing <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) BiocManager::install(missing, ask = FALSE, update = FALSE)
remaining <- c(cran, bioc)[!vapply(c(cran, bioc), requireNamespace, logical(1), quietly = TRUE)]
if (length(remaining)) stop("Missing/unloadable packages: ", paste(remaining, collapse = ", "),
                            ". Resolve dependency errors and restart R.")
message("Dependencies available. Restart R before running the main analysis.")
