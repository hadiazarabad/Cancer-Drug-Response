suppressPackageStartupMessages({
  library(GEOquery)
  library(limma)
  library(dplyr)
})

set.seed(42)

data_dir <- "data"
if (!dir.exists(data_dir)) {
  dir.create(data_dir, recursive = TRUE)
}

output_file <- file.path(data_dir, "gse25066_processed.rds")

gset <- GEOquery::getGEO("GSE25066", GSEMatrix = TRUE)
if (length(gset) > 1) {
  gset <- gset[[1]]
} else {
  gset <- gset[[1]]
}

expr <- Biobase::exprs(gset)
feature <- Biobase::fData(gset)
pheno <- Biobase::pData(gset)

if (!"Gene Symbol" %in% colnames(feature)) {
  stop("Gene Symbol column not found in feature data")
}

gene_symbols <- feature$`Gene Symbol`
gene_symbols <- ifelse(is.na(gene_symbols) | gene_symbols == "", feature$ID, gene_symbols)
gene_symbols <- sapply(strsplit(gene_symbols, " /// "), `[`, 1)

expr <- limma::avereps(expr, ID = gene_symbols)
expr <- expr[rownames(expr) != "", ]
response_col <- "pathologic_response_pcr_rd:ch1"
if (!response_col %in% colnames(pheno)) {
  stop("Response column not found in phenotype data")
}

response <- pheno[[response_col]]
response <- trimws(as.character(response))
keep_samples <- !is.na(response) & response %in% c("pCR", "RD")

expr <- expr[, keep_samples]
response <- response[keep_samples]
pheno <- pheno[keep_samples, , drop = FALSE]

variances <- apply(expr, 1, var)
variances <- variances[!is.na(variances)]

n_top_genes <- min(3000, length(variances))
top_genes <- names(sort(variances, decreasing = TRUE))[seq_len(n_top_genes)]
expr_top <- expr[top_genes, ]

expr_z <- t(scale(t(expr_top)))
expr_z[is.na(expr_z)] <- 0

processed <- list(
  expression_raw = expr_top,
  expression_z = expr_z,
  response = response,
  phenotype = pheno,
  genes = top_genes
)

saveRDS(processed, output_file)
