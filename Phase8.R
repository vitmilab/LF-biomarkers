############################################################
# Phase 8: miRNA – Gene Regulatory Network (miRTarBase only)
############################################################

library(multiMiR)
library(dplyr)
library(igraph)

load("Fibrosis_complete_analysis_workspace.RData")

############################################################
# Step 1: Biomarker genes
############################################################

genes <- c(
  "CXCL6",
  "THBS2",
  "CD24",
  "CCL20",
  "EFEMP1",
  "COL1A2",
  "ITGBL1"
)

############################################################
# Step 2: Get validated interactions
############################################################

mir_results <- get_multimir(
  target = genes,
  table = "validated"
)

mir_table <- mir_results@data

############################################################
# Step 3: Keep ONLY miRTarBase
############################################################

mir_network <- mir_table %>%
  filter(database == "mirtarbase") %>%
  select(mature_mirna_id, target_symbol) %>%
  distinct()

write.csv(
  mir_network,
  "miRNA_gene_interactions_miRTarBase.csv",
  row.names = FALSE
)

cat("Total miRTarBase interactions:", nrow(mir_network), "\n")

############################################################
# Step 4: Build miRNA edges
############################################################

edges_mir <- data.frame(
  from = mir_network$mature_mirna_id,
  to   = mir_network$target_symbol
)

############################################################
# Step 5: Gene–gene connections (visual layer)
############################################################

gene_pairs <- t(combn(genes, 2))

edges_gene <- data.frame(
  from = gene_pairs[,1],
  to   = gene_pairs[,2]
)

############################################################
# Step 6: Combine network
############################################################

edges_all <- rbind(edges_mir, edges_gene)

g <- graph_from_data_frame(edges_all)

############################################################
# Step 7: Node annotation
############################################################

V(g)$type <- ifelse(V(g)$name %in% genes, "gene", "miRNA")

############################################################
# Step 8: Styling
############################################################

V(g)$color <- ifelse(V(g)$type == "gene", "#ff7f7f", "#ffe08a")
V(g)$shape <- ifelse(V(g)$type == "gene", "square", "circle")

V(g)$size  <- ifelse(V(g)$type == "gene", 10, 3.5)

V(g)$label.cex  <- ifelse(V(g)$type == "gene", 1.3, 0.95)
V(g)$label.font <- 2

############################################################
# Step 9: Edge styling
############################################################

is_gene_edge <- ends(g, E(g))[,1] %in% genes &
  ends(g, E(g))[,2] %in% genes

E(g)$color <- ifelse(is_gene_edge, "#b22222", "grey75")
E(g)$width <- ifelse(is_gene_edge, 2.5, 0.6)

############################################################
# Step 10: Layout (fixed for new igraph)
############################################################

layout_net <- layout_with_fr(
  g,
  niter = 10000,
  grid = "nogrid"
)

layout_net <- layout_net * 2.5

############################################################
# Step 11: Plot
############################################################

plot(
  g,
  layout = layout_net,
  vertex.label.color = "black",
  vertex.label.dist = 0.9
)

############################################################
# Step 12: Save figure
############################################################

pdf("miRNA_gene_network_miRTarBase.pdf", width = 20, height = 18)

plot(
  g,
  layout = layout_net,
  vertex.label.color = "black",
  vertex.label.dist = 0.9
)

dev.off()

############################################################
# Step 13: Save results
############################################################

save(
  mir_network,
  g,
  file = "Phase8_miRNA_miRTarBase.RData"
)

cat("Phase 8 (miRTarBase only) completed successfully\n")
