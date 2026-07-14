############################################################
# Phase 5: LASSO Biomarker Selection
############################################################

library(glmnet)

load("Phase1_DEG_results.RData")
load("Phase3_WGCNA_results.RData")
load("Phase4_HubGene_results.RData")

############################################################
# Prepare expression matrix
############################################################

lasso_expr <- combined_expr[final_candidates, ]

X <- t(lasso_expr)

y <- group_numeric

dim(X)

# convert the matrix format for glmnet
X <- as.matrix(X)

############################################################
# LASSO cross validation
############################################################

set.seed(123)

cvfit <- cv.glmnet(
  X,
  y,
  family = "binomial",
  alpha = 1,
  nfolds = 10
)

# plot cross validation curve
pdf("LASSO_cross_validation.pdf")

plot(cvfit)

dev.off()

# plot coefficient shrinkage path 
lasso_model <- glmnet(
  X,
  y,
  family = "binomial",
  alpha = 1
)

pdf("LASSO_coefficient_path.pdf")

plot(lasso_model, xvar = "lambda")

dev.off()

############################################################
# Extract selected genes
############################################################

coef_lasso <- coef(cvfit, s = "lambda.min")

selected_genes <- rownames(coef_lasso)[coef_lasso[,1] != 0]

selected_genes

# remove intercept
selected_genes <- selected_genes[selected_genes != "(Intercept)"]

selected_genes

# save the selected genes
write.csv(
  selected_genes,
  "LASSO_selected_genes.csv",
  row.names = FALSE
)

############################################################
# Risk score calculation
############################################################

lasso_coef <- coef(cvfit, s = "lambda.min")

lasso_coef

selected_genes

## ROC curve
library(pROC)

# compute predicted probabilities
pred_prob <- predict(
  cvfit,
  newx = X,
  s = "lambda.min",
  type = "response"
)

# generate ROC curve
roc_obj <- roc(y, as.numeric(pred_prob))

# plot and save ROC curve
pdf("Fibrosis_ROC_curve.pdf")

plot(roc_obj,
     col = "red",
     lwd = 3,
     main = "ROC Curve for Fibrosis Prediction")

dev.off()

# extract AUC
auc(roc_obj)

save(
  cvfit,
  lasso_model,
  selected_genes,
  lasso_coef,
  pred_prob,
  roc_obj,
  file="Phase5_LASSO_ROC_results.RData"
)
