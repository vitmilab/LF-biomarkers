############################################################
# Phase 3: WGCNA Network Analysis
############################################################

load("Phase1_DEG_results.RData")

library(WGCNA)

options(stringsAsFactors = FALSE)
allowWGCNAThreads()

library(GEOquery)
library(dplyr)

gse1 <- getGEO("GSE49541", GSEMatrix=TRUE)

expr1 <- exprs(gse1[[1]])
pheno1 <- pData(gse1[[1]])
fdata1 <- fData(gse1[[1]])

stage1 <- tolower(pheno1$`Stage:ch1`)
group1 <- ifelse(grepl("advanced",stage1),"Advanced","Mild")

genes1 <- fdata1$`Gene Symbol`

expr1_df <- as.data.frame(expr1)
expr1_df$Gene <- genes1

expr1_df <- expr1_df[expr1_df$Gene!="",]

expr1_gene <- expr1_df %>%
  group_by(Gene) %>%
  summarise(across(where(is.numeric), mean))

expr1_gene <- as.data.frame(expr1_gene)
rownames(expr1_gene) <- expr1_gene$Gene
expr1_gene$Gene <- NULL

############################################################
# STEP 1: Prepare WGCNA expression matrix
# Use discovery dataset GSE49541
############################################################

expr_wgcna <- expr1_gene

# variance filtering
gene_variance <- apply(expr_wgcna,1,var)

top_genes <- names(sort(gene_variance,decreasing=TRUE))[1:5000]

wgcna_expr <- expr_wgcna[top_genes,]

# transpose
datExpr <- t(wgcna_expr)

dim(datExpr)

############################################################
# STEP 2: Check good samples and genes
############################################################

gsg <- goodSamplesGenes(datExpr, verbose=3)

if (!gsg$allOK)
{
  datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
}

############################################################
# STEP 3: Sample clustering
############################################################

sampleTree <- hclust(dist(datExpr), method="average")

pdf("WGCNA_sample_clustering.pdf", width=8, height=6)

plot(sampleTree,
     main="Sample clustering",
     xlab="",
     sub="")

dev.off()

############################################################
# STEP 4: Create trait data
############################################################

traitData <- data.frame(
  Fibrosis = ifelse(group1=="Advanced",1,0)
)

rownames(traitData) <- colnames(expr1_gene)

traitData <- traitData[rownames(datExpr), , drop=FALSE]

############################################################
# Plot sample tree with trait
############################################################

traitColors <- numbers2colors(
  traitData$Fibrosis,
  colors=c("blue","red")
)

pdf("SampleTree_with_traits.pdf")

plotDendroAndColors(
  sampleTree,
  traitColors,
  groupLabels="Fibrosis",
  dendroLabels=FALSE,
  hang=0.03
)

dev.off()

############################################################
# STEP 5: Soft threshold selection
############################################################

powers <- 1:20

sft <- pickSoftThreshold(
  datExpr,
  powerVector=powers,
  networkType="unsigned",
  verbose=5
)

pdf("WGCNA_soft_threshold.pdf", width=10, height=5)

par(mfrow=c(1,2))

plot(sft$fitIndices[,1],
     -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold",
     ylab="Scale Free Topology Fit",
     type="n")

text(sft$fitIndices[,1],
     -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers)

abline(h=0.8,col="red")

plot(sft$fitIndices[,1],
     sft$fitIndices[,5],
     xlab="Soft Threshold",
     ylab="Mean Connectivity",
     type="n")

text(sft$fitIndices[,1],
     sft$fitIndices[,5],
     labels=powers)

dev.off()

############################################################
# Choose power
############################################################

softPower <- sft$powerEstimate

if(is.na(softPower))
{
  softPower <- 6
}

softPower

############################################################
# STEP 6: Network construction
############################################################

net <- blockwiseModules(
  datExpr,
  power = softPower,
  networkType="unsigned",
  TOMType="unsigned",
  minModuleSize=30,
  deepSplit=2,
  mergeCutHeight=0.25,
  numericLabels=FALSE,
  pamRespectsDendro=FALSE,
  saveTOMs=FALSE,
  verbose=3
)

moduleColors <- net$colors

table(moduleColors)

############################################################
# Plot module dendrogram
############################################################

pdf("WGCNA_modules.pdf", width=10, height=6)

plotDendroAndColors(
  net$dendrograms[[1]],
  moduleColors[net$blockGenes[[1]]],
  "Module colors",
  dendroLabels=FALSE,
  hang=0.03,
  addGuide=TRUE,
  guideHang=0.05
)

dev.off()

############################################################
# STEP 7: Module trait relationship
############################################################

MEs <- moduleEigengenes(datExpr, moduleColors)$eigengenes

moduleTraitCor <- cor(MEs, traitData, use="p")

moduleTraitPvalue <- corPvalueStudent(
  moduleTraitCor,
  nSamples=nrow(datExpr)
)

############################################################
# Heatmap
############################################################

# Clean module names (remove "ME")
module_names <- gsub("ME", "", names(MEs))

# OPTIONAL: cleaner text (ONLY correlation, no p-values)
textMatrix <- round(moduleTraitCor, 2)

# If you still want p-values (smaller text):
# textMatrix <- paste(round(moduleTraitCor,2), "\n(", signif(moduleTraitPvalue,1), ")", sep="")

pdf("WGCNA_module_trait_heatmap_clean.pdf", width=10, height=8)

labeledHeatmap(
  Matrix = moduleTraitCor,
  xLabels = colnames(moduleTraitCor),
  yLabels = module_names,
  ySymbols = module_names,
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = textMatrix,
  
  # CRITICAL FIXES
  setStdMargins = TRUE,   # prevents cutting
  cex.text = 0.6,         # prevents overlap
  cex.lab = 1.0,
  cex.axis = 0.9,
  
  zlim = c(-1,1),
  
  main = "Module–trait relationships"
)

dev.off()
















textMatrix <- paste(
  signif(moduleTraitCor,2),
  "\n(",
  signif(moduleTraitPvalue,1),
  ")",
  sep=""
)

pdf("WGCNA_module_trait_heatmap.pdf", width=8, height=6)

labeledHeatmap(
  Matrix=moduleTraitCor,
  xLabels=names(traitData),
  yLabels=names(MEs),
  ySymbols=names(MEs),
  colorLabels=FALSE,
  colors=blueWhiteRed(50),
  textMatrix=textMatrix,
  setStdMargins=FALSE,
  cex.text=0.8
)

dev.off()

############################################################
# Save objects
############################################################

save(net,
     moduleColors,
     MEs,
     moduleTraitCor,
     moduleTraitPvalue,
     file="Phase3_WGCNA_results.RData")

cat("WGCNA completed successfully\n")

# Extract red module genes
module_genes <- names(moduleColors[moduleColors == "red"])

length(module_genes)

write.csv(module_genes,
          "Red_module_genes.csv",
          row.names = FALSE)

# Intersect with DEGs
deg_genes <- rownames(deg[deg$adj.P.Val < 0.05 & abs(deg$logFC) > 1, ])

candidate_genes <- intersect(module_genes, deg_genes)

length(candidate_genes)

write.csv(candidate_genes,
          "Candidate_genes_WGCNA_DEG_overlap.csv")

save(net,
     moduleColors,
     MEs,
     moduleTraitCor,
     moduleTraitPvalue,
     module_genes,
     candidate_genes,
     file = "Phase3_WGCNA_results.RData")
