load("Phase6_validation_results.RData")

# Save full analysis workspace
save.image("Fibrosis_full_analysis_workspace.RData")
cat("Full project workspace saved\n")

load("Fibrosis_full_analysis_workspace.RData")

############################################################
# Phase 7: Gene Set Enrichment Analysis
############################################################

library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)

############################################################
# Create ranked gene list
############################################################

gene_list <- deg$logFC
names(gene_list) <- rownames(deg)

gene_list <- sort(gene_list, decreasing = TRUE)

head(gene_list)

############################################################
# Convert gene symbols to Entrez IDs
############################################################

gene_df <- bitr(
  names(gene_list),
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

gene_list <- gene_list[gene_df$SYMBOL]
names(gene_list) <- gene_df$ENTREZID

gene_list <- sort(gene_list, decreasing = TRUE)

############################################################
# KEGG GSEA
############################################################

gsea_kegg <- gseKEGG(
  geneList = gene_list,
  organism = "hsa",
  pvalueCutoff = 0.05,
  verbose = FALSE
)

head(gsea_kegg)

# plot the 10 enriched pathways 
pdf("GSEA_KEGG_dotplot.pdf", width=8, height=6)

dotplot(gsea_kegg, showCategory=10) +
  ggtitle("GSEA KEGG Pathway Enrichment")

dev.off()

# enrichment curve
pdf("GSEA_top_pathway_enrichment.pdf", width=7, height=6)

gseaplot2(
  gsea_kegg,
  geneSetID = gsea_kegg$ID[1],
  title = gsea_kegg$Description[1]
)

dev.off()

# GSEA table
write.csv(
  as.data.frame(gsea_kegg),
  "GSEA_KEGG_results.csv"
)

save(
  gsea_kegg,
  gene_list,
  file="Phase7_GSEA_results.RData"
)

cat("Phase 7 completed successfully\n")

which(gsea_kegg$Description == "ECM-receptor interaction")

gseaplot2(gsea_kegg, geneSetID = 3)

pdf("GSEA_ECM_receptor_interaction_plot.pdf", width=7, height=6)

gseaplot2(
  gsea_kegg,
  geneSetID = 3,
  title = "ECM-receptor interaction"
)

dev.off()

save.image("Fibrosis_complete_analysis_workspace.RData")
