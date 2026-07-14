## Phase 9: TF–Gene Regulatory Network

if(!requireNamespace("BiocManager")) install.packages("BiocManager")

BiocManager::install("trrust")

library(trrust)
library(dplyr)
library(igraph)

# get human TF-Target data - download from database
tf_data <- read.delim(
  "trrust_rawdata.human.tsv",
  header = FALSE,
  stringsAsFactors = FALSE
)

colnames(tf_data) <- c("TF", "Target", "Regulation", "PMID")

head(tf_data)

#filter hub genes
genes <- c(
  "CXCL6",
  "THBS2",
  "CD24",
  "CCL20",
  "EFEMP1",
  "COL1A2",
  "ITGBL1"
)

tf_network <- tf_data[tf_data$Target %in% genes, ]

head(tf_network)

# save interactions
write.csv(
  tf_network,
  "TF_gene_interactions.csv",
  row.names = FALSE
)

# build network
library(igraph)

edges_tf <- data.frame(
  from = tf_network$TF,
  to   = tf_network$Target
)

g_tf <- graph_from_data_frame(edges_tf)

V(g_tf)$type <- ifelse(V(g_tf)$name %in% genes, "gene", "TF")

# colors
V(g_tf)$color <- ifelse(V(g_tf)$type == "gene", "#ff7f7f", "#87cefa")

# shapes
V(g_tf)$shape <- ifelse(V(g_tf)$type == "gene", "square", "circle")

# sizes
V(g_tf)$size <- ifelse(V(g_tf)$type == "gene", 12, 6)

# labels
V(g_tf)$label.cex  <- 1.2
V(g_tf)$label.font <- 2

# layout
layout_tf <- layout_with_fr(g_tf, niter = 5000)
layout_tf <- layout_tf * 2

# plot
plot(
  g_tf,
  layout = layout_tf,
  vertex.label.color = "black",
  edge.color = "grey60"
)

# save
pdf("TF_gene_network.pdf", width = 14, height = 12)

plot(
  g_tf,
  layout = layout_tf,
  vertex.label.color = "black",
  edge.color = "grey60"
)

dev.off()

save(
  tf_network,
  g_tf,
  file = "Phase9_TF_network_results.RData"
)

cat("Phase 9 saved successfully\n")

nrow(tf_network)

save.image("Fibrosis_complete_analysis_workspace.RData")



genes <- c(
  "CXCL6",
  "THBS2",
  "CD24",
  "CCL20",
  "EFEMP1",
  "COL1A2",
  "ITGBL1"
)

gene_direction <- deg[genes, c("logFC","adj.P.Val")]

gene_direction$Regulation <- ifelse(
  gene_direction$logFC > 0,
  "Upregulated",
  "Downregulated"
)

gene_direction

write.csv(
  gene_direction,
  "Final_gene_regulation_status.csv"
)


library(reshape2)
library(ggplot2)

expr_subset <- combined_expr[genes, ]

# reshape data
expr_df <- melt(expr_subset)
colnames(expr_df) <- c("Gene", "Sample", "Expression")

# add group info
expr_df$Group <- group[match(expr_df$Sample, names(group))]

# plot
ggplot(expr_df, aes(x=Group, y=Expression, fill=Group)) +
  geom_boxplot() +
  facet_wrap(~Gene, scales="free") +
  theme_bw() +
  labs(title="Expression of Biomarker Genes")

group
colnames(combined_expr)[1:5]

names(group) <- colnames(combined_expr)
head(group)

library(reshape2)
library(ggplot2)

expr_subset <- combined_expr[genes, ]

expr_df <- melt(expr_subset)
colnames(expr_df) <- c("Gene", "Sample", "Expression")

# correct mapping
expr_df$Group <- group[expr_df$Sample]

table(expr_df$Group)

ggplot(expr_df, aes(x=Group, y=Expression, fill=Group)) +
  geom_boxplot() +
  facet_wrap(~Gene, scales="free") +
  theme_bw() +
  labs(title="Expression of Biomarker Genes")

deg[genes, "logFC"]

gene_direction <- deg[genes, c("logFC","adj.P.Val")]
gene_direction

group_numeric <- ifelse(group == "Advanced", 1, 0)
tapply(combined_expr["COL1A2", ], group, mean)
mean_check <- sapply(genes, function(g) {
  tapply(combined_expr[g, ], group, mean)
})

mean_check
