suppressPackageStartupMessages({
  library(tidyverse)
  library(pheatmap)
  library(randomForest)
  library(caret)
  library(pROC)
  library(reshape2)
  library(limma)
  library(msigdbr)
  library(fgsea)
})

set.seed(123)

if (!dir.exists("results")) {
  dir.create("results", recursive = TRUE)
}
processed_path <- "data/gse25066_processed.rds"
if (!file.exists(processed_path)) {
  system("Rscript prepare_gse25066.R")
}

processed <- readRDS(processed_path)
expr_raw <- processed$expression_raw
expr_z <- processed$expression_z
response <- factor(processed$response, levels = c("RD", "pCR"))

design <- model.matrix(~ response)
colnames(design) <- c("Intercept", "pCR_vs_RD")
fit <- lmFit(expr_raw, design)
fit <- eBayes(fit)
de_results <- topTable(fit, coef = "pCR_vs_RD", number = Inf, adjust.method = "BH")
heatmap_genes <- head(de_results$gene, 30)
heatmap_data <- expr_z[heatmap_genes, ]

annotation_col <- data.frame(Response = response)
rownames(annotation_col) <- colnames(expr_z)

pheatmap(
  heatmap_data,
  annotation_col = annotation_col,
  show_colnames = FALSE,
  fontsize_row = 8,
  color = colorRampPalette(c("navy", "white", "firebrick3"))(50),
  main = "Top genes associated with pCR vs RD",
  filename = "results/expression_heatmap.png",
  width = 8,
  height = 10)
msig <- msigdbr(species = "Homo sapiens", collection = "H")
pathways <- split(msig$gene_symbol, msig$gs_name)
fgsea_res <- fgsea(
  pathways = pathways,
  stats = de_results$t,
  eps = 0.0,
  minSize = 15,
  maxSize = 500)
fgsea_tbl <- fgsea_res %>%
  as_tibble() %>%
  arrange(padj) %>%
  mutate(leadingEdge = vapply(leadingEdge, function(x) paste(x, collapse = ";"), character(1)))

write.csv(fgsea_tbl, "results/pathway_enrichment.csv", row.names = FALSE)

if (nrow(fgsea_tbl) > 0) {
  top_pathways <- fgsea_tbl %>% slice_head(n = 10)
  pathway_plot <- ggplot(top_pathways, aes(x = reorder(pathway, NES), y = NES, fill = NES > 0)) +
    geom_col() +
    coord_flip() +
    scale_fill_manual(values = c("TRUE" = "#d73027", "FALSE" = "#4575b4"), guide = "none") +
    labs(title = "Top Hallmark pathways (FGSEA)",
         x = "Pathway",
         y = "Normalized Enrichment Score (NES)") +
    theme_minimal(base_size = 12)
  ggsave("results/pathway_enrichment.png", pathway_plot, width = 8, height = 6, dpi = 300)
}

expr_df <- as.data.frame(t(expr_z))
df <- expr_df

train_idx <- createDataPartition(response, p = 0.7, list = FALSE)
train_data <- df[train_idx, ]
train_labels <- response[train_idx]
test_data <- df[-train_idx, ]
test_labels <- response[-train_idx]

rf_model <- randomForest(x = train_data,
                         y = train_labels,
                         ntree = 500,
                         importance = TRUE)

train_prob <- predict(rf_model, train_data, type = "prob")[, "pCR"]
test_prob <- predict(rf_model, test_data, type = "prob")[, "pCR"]

train_roc <- roc(response = train_labels,
                 predictor = train_prob,
                 levels = c("RD", "pCR"),
                 direction = "<",
                 quiet = TRUE)
test_roc <- roc(response = test_labels,
                predictor = test_prob,
                levels = c("RD", "pCR"),
                direction = "<",
                quiet = TRUE)

prediction_results <- data.frame(
  sample = rownames(test_data),
  true_response = test_labels,
  predicted_probability = test_prob,
  predicted_response = ifelse(test_prob > 0.5, "pCR", "RD")
)

write.csv(prediction_results, "results/prediction_results.csv", row.names = FALSE)

png("results/model_performance.png", width = 1200, height = 800, res = 150)
plot(train_roc, col = "steelblue", lwd = 2, main = "Random Forest ROC (GSE25066)")
plot(test_roc, col = "darkorange", lwd = 2, add = TRUE)
legend("bottomright",
       legend = c(sprintf("Training AUC = %.3f", auc(train_roc)),
                  sprintf("Test AUC = %.3f", auc(test_roc))),
       col = c("steelblue", "darkorange"),
       lwd = 2, bty = "n")
dev.off()
importance_df <- importance(rf_model)
importance_df <- as.data.frame(importance_df)
importance_df$gene <- rownames(importance_df)
importance_df <- importance_df %>% arrange(desc(MeanDecreaseGini))

write.csv(importance_df, "results/feature_importance.csv", row.names = FALSE)

plot_top <- importance_df %>% slice_head(n = 20)

fp <- ggplot(plot_top, aes(x = reorder(gene, MeanDecreaseGini), y = MeanDecreaseGini)) +
  geom_col(fill = "#2b8cbe") +
  coord_flip() +
  labs(title = "Top predictive genes (Random Forest)",
       x = "Gene",
       y = "Mean Decrease in Gini") +
  theme_minimal(base_size = 12)

ggsave("results/top_biomarkers.png", fp, width = 8, height = 6, dpi = 300)
predicted_class <- factor(ifelse(test_prob > 0.5, "pCR", "RD"), levels = c("RD", "pCR"))
cm <- caret::confusionMatrix(predicted_class, test_labels)
write.table(as.matrix(cm$table), file = "results/confusion_matrix.csv", sep = ",", col.names = NA)
