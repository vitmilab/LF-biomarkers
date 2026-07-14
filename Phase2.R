## PHASE 2 - Functional enrichment
deg_genes <- deg[deg$adj.P.Val < 0.05, ]
gene_symbols <- rownames(deg_genes)
nrow(deg_genes)
head(gene_symbols)
head(deg_genes)
write.csv(deg_genes, "Significant_DEGs.csv")

############################################################
# Functional Enrichment (GO BP, CC, MF + KEGG)
############################################################

library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)

############################################################
# Convert gene symbols to Entrez IDs
############################################################

gene_df <- bitr(
  gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

gene_list <- gene_df$ENTREZID

############################################################
# GO enrichment
############################################################

go_bp <- enrichGO(
  gene = gene_list,
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  readable = TRUE
)

go_cc <- enrichGO(
  gene = gene_list,
  OrgDb = org.Hs.eg.db,
  ont = "CC",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  readable = TRUE
)

go_mf <- enrichGO(
  gene = gene_list,
  OrgDb = org.Hs.eg.db,
  ont = "MF",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  readable = TRUE
)

############################################################
# KEGG enrichment
############################################################

kegg_res <- enrichKEGG(
  gene = gene_list,
  organism = "hsa",
  pvalueCutoff = 0.05
)

############################################################
# Save GO plots (Top 10 terms)
############################################################

pdf("GO_BP_dotplot.pdf", width=8, height=6)
dotplot(go_bp, showCategory=10, label_format=40) +
  ggtitle("GO Biological Process Enrichment")
dev.off()

pdf("GO_CC_dotplot.pdf", width=8, height=6)
dotplot(go_cc, showCategory=10, label_format=40) +
  ggtitle("GO Cellular Component Enrichment")
dev.off()

pdf("GO_MF_dotplot.pdf", width=9, height=6)
dotplot(go_mf, showCategory=10, label_format=40) +
  ggtitle("GO Molecular Function Enrichment")
dev.off()

############################################################
# Save KEGG plot (Top 10 pathways)
############################################################

pdf("KEGG_pathway_dotplot.pdf", width=8, height=6)
dotplot(kegg_res, showCategory=10, label_format=40) +
  ggtitle("KEGG Pathway Enrichment")
dev.off()

############################################################
# Save tables
############################################################

write.csv(as.data.frame(go_bp), "GO_BP_results.csv")
write.csv(as.data.frame(go_cc), "GO_CC_results.csv")
write.csv(as.data.frame(go_mf), "GO_MF_results.csv")
write.csv(as.data.frame(kegg_res), "KEGG_results.csv")

cat("GO and KEGG enrichment completed successfully\n")

save(go_bp, go_cc, go_mf, kegg_res,
     file = "Phase2_Enrichment.RData")
