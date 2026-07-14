############################################################
# Phase 4: Hub Gene Identification
############################################################

load("Phase3_WGCNA_results.RData")
load("Phase1_DEG_results.RData")

library(WGCNA)

############################################################
# Recalculate Gene Significance properly
############################################################

GS <- cor(datExpr, traitData$Fibrosis, use = "p")

GS <- as.data.frame(GS)

colnames(GS) <- "GS.Fibrosis"

head(GS)

############################################################
# Module Membership
############################################################

MEs <- moduleEigengenes(datExpr, moduleColors)$eigengenes

MM <- as.data.frame(
  cor(datExpr, MEs, use = "p")
)

MM_pvalue <- as.data.frame(
  corPvalueStudent(
    as.matrix(MM),
    nSamples = nrow(datExpr)
  )
)

############################################################
# Extract red module genes
############################################################

red_genes <- moduleColors == "red"

GS_red <- GS[red_genes, , drop = FALSE]

MM_red <- MM[red_genes, "MEred", drop = FALSE]

# build gene table
hub_data <- data.frame(
  Gene = rownames(GS_red),
  GS = GS_red[,1],
  MM = MM_red[,1]
)

head(hub_data)

# hub filtering
hub_genes <- hub_data[
  abs(hub_data$GS) > 0.3 &
    abs(hub_data$MM) > 0.8,
]

nrow(hub_genes)

write.csv(
  hub_genes,
  "Hub_genes_WGCNA_red_module.csv",
  row.names = FALSE
)

# intersect with DEG overlap genes
final_candidates <- intersect(
  hub_genes$Gene,
  candidate_genes
)

length(final_candidates)

write.csv(
  final_candidates,
  "Final_candidate_genes_for_LASSO.csv",
  row.names = FALSE
)

nrow(hub_genes)
length(final_candidates)

library(pheatmap)
candidate_expr <- combined_expr[final_candidates, ]

annotation <- data.frame(Fibrosis = group)
rownames(annotation) <- colnames(candidate_expr)

pheatmap(
  candidate_expr,
  scale = "row",
  annotation_col = annotation,
  show_colnames = FALSE
)

pdf("Candidate_gene_heatmap.pdf", width=8, height=6)

pheatmap(
  candidate_expr,
  scale="row",
  annotation_col=annotation,
  show_colnames=FALSE
)

dev.off()

group_numeric <- ifelse(group == "Advanced", 1, 0)
dim(combined_expr)
intersect(final_candidates, rownames(combined_expr))

############################################################
# Save Phase 4 results
############################################################

save(
  hub_data,
  hub_genes,
  final_candidates,
  candidate_expr,
  group_numeric,
  file = "Phase4_HubGene_results.RData"
)

cat("Phase 4 results saved successfully\n")

dev.off()
verboseScatterplot(
  abs(hub_data$MM),
  abs(hub_data$GS),
  xlab = "Module Membership",
  ylab = "Gene Significance",
  main = "Module membership vs gene significance (red module)"
)

pdf("GS_MM_plot.pdf", width = 6, height = 5)

verboseScatterplot(
  abs(hub_data$MM),
  abs(hub_data$GS),
  xlab = "Module Membership",
  ylab = "Gene Significance",
  main = "Module membership vs gene significance (red module)"
)

dev.off()
