rm(list = ls())
gc()
setwd("D:/Varshni/Transcriptomics/Gene_network/project/Fibrosis/9Apr")

library(GEOquery)
library(dplyr)
library(limma)
library(ggplot2)
library(pheatmap)
library(WGCNA)

############################
# 1 Download datasets
############################

gse1 <- getGEO("GSE49541", GSEMatrix=TRUE)
gse2 <- getGEO("GSE89632", GSEMatrix=TRUE)

expr1 <- exprs(gse1[[1]])
expr2 <- exprs(gse2[[1]])

pheno1 <- pData(gse1[[1]])
pheno2 <- pData(gse2[[1]])

############################
# 2 Extract fibrosis groups
############################

stage1 <- tolower(pheno1$`Stage:ch1`)
group1 <- ifelse(grepl("advanced",stage1),"Advanced","Mild")

stage2 <- pheno2$`fibrosis (stage):ch1`
group2 <- ifelse(stage2 %in% c("0","1","2"),"Mild",
                 ifelse(stage2 %in% c("3","4"),"Advanced",NA))

valid1 <- !is.na(group1)
valid2 <- !is.na(group2)

expr1 <- expr1[,valid1]
expr2 <- expr2[,valid2]

group1 <- group1[valid1]
group2 <- group2[valid2]

############################
# 3 Map probes to genes
############################

fdata1 <- fData(gse1[[1]])
fdata2 <- fData(gse2[[1]])

genes1 <- fdata1$`Gene Symbol`
genes2 <- fdata2$Symbol

expr1_df <- as.data.frame(expr1)
expr2_df <- as.data.frame(expr2)

expr1_df$Gene <- genes1
expr2_df$Gene <- genes2

expr1_df <- expr1_df[expr1_df$Gene!="",]
expr2_df <- expr2_df[expr2_df$Gene!="",]

############################
# 4 Collapse probes
############################

expr1_gene <- expr1_df %>%
  group_by(Gene) %>%
  summarise(across(where(is.numeric), mean))

expr2_gene <- expr2_df %>%
  group_by(Gene) %>%
  summarise(across(where(is.numeric), mean))

expr1_gene <- as.data.frame(expr1_gene)
expr2_gene <- as.data.frame(expr2_gene)

rownames(expr1_gene) <- expr1_gene$Gene
rownames(expr2_gene) <- expr2_gene$Gene

expr1_gene$Gene <- NULL
expr2_gene$Gene <- NULL

############################
# 5 Intersect genes
############################

common_genes <- intersect(rownames(expr1_gene),rownames(expr2_gene))

expr1_gene <- expr1_gene[common_genes,]
expr2_gene <- expr2_gene[common_genes,]

############################
# 6 Merge datasets
############################

combined_expr <- cbind(expr1_gene,expr2_gene)

combined_expr <- data.frame(
  lapply(combined_expr,function(x) as.numeric(as.character(x))),
  row.names = rownames(combined_expr)
)

combined_expr <- as.matrix(combined_expr)

############################
# 7 Create group and batch
############################

group <- factor(c(group1, group2), levels = c("Mild","Advanced"))

batch <- factor(c(
  rep("GSE49541",length(group1)),
  rep("GSE89632",length(group2))
))

############################
# 8 Differential expression
#    with batch correction
############################

design <- model.matrix(~ group + batch)

fit <- lmFit(combined_expr,design)
fit <- eBayes(fit)

deg <- topTable(
  fit,
  coef="groupAdvanced",
  number=Inf,
  adjust.method="fdr"
)

write.csv(deg,"Fibrosis_DEG_results.csv")

############################
# 9 Volcano plot
############################

deg$threshold <- "NotSig"
deg$threshold[deg$adj.P.Val<0.05 & deg$logFC>1] <- "Up"
deg$threshold[deg$adj.P.Val<0.05 & deg$logFC< -1] <- "Down"

pdf("Volcano_plot_fibrosis.pdf", width=7, height=6)

ggplot(deg, aes(logFC, -log10(adj.P.Val), color=threshold)) +
  geom_point(alpha=0.6) +
  theme_bw() +
  scale_color_manual(values=c("blue","grey","red")) +
  ggtitle("Volcano Plot - Liver Fibrosis")

dev.off()

############################
# 10 PCA plot
############################

pca <- prcomp(t(combined_expr))

pca_df <- data.frame(
  PC1=pca$x[,1],
  PC2=pca$x[,2],
  Group=group,
  Batch=batch
)
pdf("PCA_plot_fibrosis.pdf", width=7, height=6)

ggplot(pca_df, aes(PC1, PC2, color=Group, shape=Batch)) +
  geom_point(size=3) +
  theme_bw() +
  ggtitle("PCA of Integrated Fibrosis Dataset")

dev.off()

# Heatmap
annotation <- data.frame(
  Fibrosis = group
)

rownames(annotation) <- colnames(combined_expr)

top_genes <- rownames(deg)[1:50]

pdf("Top50_DEG_heatmap.pdf", height=10)

pheatmap(
  combined_expr[top_genes, ],
  scale="row",
  show_colnames=FALSE,
  annotation_col=annotation,
  cluster_cols=TRUE
)

dev.off()


head(deg)
sig_genes <- deg[deg$adj.P.Val < 0.05 & abs(deg$logFC) > 1, ]
nrow(sig_genes)
rownames(sig_genes)
head(sig_genes[,c("logFC","adj.P.Val")])
sum(deg$adj.P.Val < 0.05)
sum(deg$adj.P.Val < 0.05 & abs(deg$logFC) > 1)

save(combined_expr, deg, group, batch,
     file = "Phase1_DEG_results.RData")
write.csv(deg, "Fibrosis_DEG_results.csv")
