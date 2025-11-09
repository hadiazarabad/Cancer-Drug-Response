cran_packages <- c(
  "tidyverse",
  "ggplot2",
  "pheatmap",
  "randomForest",
  "caret",
  "pROC",
  "reshape2",
  "survival",
  "survminer",
  "ComplexHeatmap",
  "msigdbr"
)

bioc_packages <- c(
  "GEOquery",
  "limma",
  "edgeR",
  "SummarizedExperiment",
  "ExperimentHub",
  "matrixStats",
  "Biobase",
  "org.Hs.eg.db",
  "AnnotationDbi",
  "fgsea"
)

for (pkg in cran_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    cat(sprintf("Installing %s from CRAN...\n", pkg))
    install.packages(pkg, repos = "https://cloud.r-project.org/")
  } else {
    cat(sprintf("%s already installed.\n", pkg))
  }
}

if (!require("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org/")
}

for (pkg in bioc_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    cat(sprintf("Installing %s from Bioconductor...\n", pkg))
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  } else {
    cat(sprintf("%s already installed.\n", pkg))
  }
}

