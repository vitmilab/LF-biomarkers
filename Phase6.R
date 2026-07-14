############################################################
# Phase 6: External Validation Dataset
############################################################

library(GEOquery)
library(dplyr)
library(pROC)

# download dataset
gse_val <- getGEO("GSE33258", GSEMatrix = TRUE)

expr_val <- exprs(gse_val[[1]])
pheno_val <- pData(gse_val[[1]])
fdata_val <- fData(gse_val[[1]])

############################################################
# Extract fibrosis stage
############################################################

stage <- pheno_val$`liver fibrosis stage:ch1`

table(stage)

############################################################
# Convert fibrosis stage to Mild vs Advanced
############################################################

group_val <- ifelse(stage %in% c("F1","F2"), "Mild",
                    ifelse(stage %in% c("F3","F4"), "Advanced", NA))

table(group_val)

############################################################
# Convert to numeric for ROC
############################################################

y_val <- ifelse(group_val == "Advanced", 1, 0)

############################################################
# Map probes to gene symbols
############################################################

genes_val <- fdata_val$`gene symbol`

expr_val_df <- as.data.frame(expr_val)

expr_val_df$Gene <- genes_val

############################################################
# Remove empty and NA gene symbols
############################################################

expr_val_df <- expr_val_df[
  expr_val_df$Gene != "" & !is.na(expr_val_df$Gene),
]

############################################################
# Collapse probes to gene level
############################################################

expr_val_gene <- expr_val_df %>%
  group_by(Gene) %>%
  summarise(across(where(is.numeric), mean))

expr_val_gene <- as.data.frame(expr_val_gene)

rownames(expr_val_gene) <- expr_val_gene$Gene

expr_val_gene$Gene <- NULL

############################################################
# LASSO genes from Phase 5
############################################################

lasso_genes_full <- c(
  "CXCL6",
  "THBS2",
  "CD24",
  "CCL20",
  "GEM",
  "EFEMP1",
  "COL1A2",
  "ITGBL1"
)

############################################################
# Keep genes present in validation dataset
############################################################

common_genes <- intersect(lasso_genes, rownames(expr_val_gene))

common_genes

############################################################
# Extract expression for validation genes
############################################################

expr_lasso_val <- expr_val_gene[intersect(lasso_genes_full, rownames(expr_val_gene)), ]

############################################################
# Transpose to sample × gene format
############################################################

X_val <- t(expr_lasso_val)

X_val <- as.matrix(X_val)

dim(X_val)

############################################################
# Predict using trained LASSO model
############################################################

pred_val <- predict(
  cvfit,
  newx = X_val,
  s = "lambda.min",
  type = "response"
)


############################################################
# ROC curve for validation dataset
############################################################

roc_val <- roc(y_val, as.numeric(pred_val))

pdf("Validation_ROC_GSE33258.pdf")

plot(
  roc_val,
  col = "blue",
  lwd = 3,
  main = "External Validation ROC (GSE33258)"
)

dev.off()

############################################################
# Extract AUC
############################################################

auc(roc_val)

############################################################
# Save validation results
############################################################

save(
  roc_val,
  pred_val,
  X_val,
  y_val,
  file = "Phase6_validation_results.RData"
)

cat("External validation completed successfully\n")

save(
  roc_val,
  pred_val,
  X_val,
  y_val,
  group_val,
  stage,
  file = "Phase6_validation_results.RData"
)

cat("Phase 6 saved successfully\n")