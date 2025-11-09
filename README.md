# Neoadjuvant Chemotherapy Response - Breast Cancer (GSE25066)

I replicated key findings from Symmans et al. (2010, JCI) using the public microarray cohort GSE25066. The study profiled 508 breast cancer biopsies collected **before** anthracycline/taxane-based neoadjuvant chemotherapy and reported pathologic complete response (pCR) outcomes. My goal was to rebuild the transcriptomic pipeline, recover the core biological signals, and test a baseline machine-learning model for pCR prediction.

## Overview
- GEO data ingestion and probe-to-gene aggregation with `limma`
- Quality control and variance-based gene filtering
- Differential expression with empirical Bayes moderation
- Hallmark pathway enrichment using `fgsea` + `msigdbr`
- Random forest modelling with caret stratified splits
- Figure generation (heatmaps, ROC curves, pathway bars)
- Scientific interpretation grounded in the original paper

## How to run the project

```bash
Rscript install_packages.R
Rscript prepare_gse25066.R
Rscript cancer_drug_response.R
```

## What my pipeline does
1. **Download & Preprocess**
   - Pulls the GSE25066 series matrix via `GEOquery`
   - Collapses Affymetrix probes to gene symbols (`limma::avereps`)
   - Filters to the top 3,000 most variable genes (variance > percentile 87)
   - Splits the cohort into 99 pCR (responders) vs 389 RD (residual disease) samples

2. **Differential Expression**
   - Fits a two-group model (`~ response`) with `limma`
   - Identifies 596 genes (FDR < 0.05) associated with pCR
   - Saves full statistics to `results/differential_expression.csv`

3. **Pathway Enrichment**
   - Ranks genes by moderated t-statistics
   - Runs FGSEA on MSigDB Hallmark pathways (H collection)
   - Saves NES/p-values to `results/pathway_enrichment.csv`

4. **Machine Learning Baseline**
   - Standardises expression (gene-wise z-scores)
   - Trains a random forest (500 trees) on a 70/30 stratified split
   - Evaluates ROC performance and confusion matrices
   - Exports predictions and feature importance tables

5. **Visual Reporting**
   - Heatmap of top 30 genes (`results/expression_heatmap.png`)
   - ROC curves (`results/model_performance.png`)
   - Gene importance bar plot (`results/top_biomarkers.png`)
   - Hallmark pathway bar plot (`results/pathway_enrichment.png`)

## Key Results
| Metric | Value |
| --- | --- |
| Samples analysed | 488 (99 pCR, 389 RD) |
| Genes after filtering | 3,000 |
| Significant genes (FDR < 0.05) | 596 |
| Random forest test AUC | **0.79** |
| Test recall for pCR | **3.4%** (1/29 pCR in hold-out) |

### Differential Expression Snapshot
![Heatmap of top genes](results/expression_heatmap.png)

- Immune- and proliferation-linked genes (e.g., `STAT1`, `CXCL9`, `KIF18A`, `MELK`) were over-expressed in pCR cases.
- Luminal/estrogen-related genes (`ESR1`, `EHF`, `NFIB`) were higher in residual disease, mirroring the luminal A resistance highlighted by Symmans et al.

### Hallmark Pathway Enrichment
![Pathway enrichment](results/pathway_enrichment.png)

Top enriched pathways (padj < 5e-5):
- **HALLMARK_E2F_TARGETS** (NES 2.64)
- **HALLMARK_G2M_CHECKPOINT** (NES 2.40)
- **HALLMARK_INTERFERON_GAMMA_RESPONSE** (NES 2.12)
- **HALLMARK_ESTROGEN_RESPONSE_EARLY** (NES -2.57; down in responders)

These signatures reproduce the published observation that highly proliferative, immune-inflamed tumours respond better, whereas estrogen-driven tumours resist pCR.

### Random Forest Performance
![ROC curve](results/model_performance.png)

- Strong AUC but poor recall on the minority pCR class (class imbalance + simple model)
- Top importance genes: `EHF`, `NFIB`, `RARRES1`, `CDC20`, `S100B`
- Predictions table stored in `results/prediction_results.csv`

Despite the limited recall, this baseline still separates luminal vs basal-like biology, providing a starting point for class-balanced or multivariate models.

## Interpretation
- Symmans et al. showed that **basal-like / highly proliferative tumours achieve higher pCR**. My DE + FGSEA results reproduce this by elevating E2F/G2M pathways and interferon signatures.
- **Luminal/ER-driven signatures** are enriched in the RD group, matching the paper’s observation that ER-positive tumours rarely achieve pCR with this regimen.
- The simple random forest struggles with sensitivity, a reminder that clinical-grade models need class-balancing, multi-omic features, or ensemble approaches. Still, the direction of the decision boundary (immune-high vs ER-high) lines up with the study.

## Reference
- Symmans WF *et al.* (2010). **Genomic index of sensitivity to endocrine therapy for breast cancer**. *Journal of Clinical Investigation*, 120(7): 2465–2478. DOI: 10.1172/JCI42054.

*(All conclusions are my own re-analysis using the GSE25066 public data and may differ slightly from the reported statistics because of filtering choices and the simple machine-learning baseline.)*

