###Doing DEG analysis per cell type, followed by GO enrichment
###to identify affected biological pathway

###packages needed:
library(Seurat)
library(SeuratObject)
library(dplyr)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
###This dataset has only 1 donor per condition (no biological
###replicates). Results are exploratory / hypothesis-generating,
###not confirmatory population-level conclusions. See README for
###full discussion of the pseudoreplication issue.

###TO check whether cell type composition differs between conditions
mm<-table(pbmc$cell_type,pbmc$condition)
write.csv(mm,"~/DESeq2/results/tables/cell_type_composition_conditions.csv")
prop_table <- prop.table(table(pbmc$cell_type, pbmc$condition), margin = 2) * 100
nn<-round(prop_table, 1)
nn_df <- as.data.frame.matrix(nn)
nn_df <- cbind(Cell_Type = rownames(nn_df), nn_df)
write.csv(nn_df,"~/DESeq2/results/tables/cell_type_composition_conditions_proportion.csv",row.names=FALSE)
#Main loop: per-cell-type DEG analysis (Myeloma_24h vs Healthy_24h)
#followed by GO enrichment on up/down-regulated genes separately.
Idents(pbmc) <- "condition"
cell_types <- unique(pbmc$cell_type)
all_markers <- list()
go_results <- list()

for (ct in cell_types) {
  sub <- subset(pbmc, cell_type == ct)
  Idents(sub) <- "condition"
  
  n_cells <- table(sub$condition)
  if (!is.na(n_cells["Myeloma_24h"]) && !is.na(n_cells["Healthy_24h"]) &&
      n_cells["Myeloma_24h"] >= 20 && n_cells["Healthy_24h"] >= 20) {
    
 ##DEG analysis
    markers <- FindMarkers(sub,
                           ident.1 = "Myeloma_24h",
                           ident.2 = "Healthy_24h",
                           test.use = "wilcox",
                           min.pct = 0.1,
                           logfc.threshold = 0.25)
    markers$gene <- rownames(markers)
    markers$cell_type <- ct
    all_markers[[ct]] <- markers
    
    # filter for significant genes
    sig_up <- markers$gene[markers$p_val_adj < 0.05 & markers$avg_log2FC > 1]
    sig_down <- markers$gene[markers$p_val_adj < 0.05 & markers$avg_log2FC < -1]
    
    cat(ct, ": up", length(sig_up), ", down", length(sig_down), "\n")
    
    # GO enrichment, done separately for up- and down-regulated genes
    if (length(sig_up) >= 5) {
      ego_up <- enrichGO(gene = sig_up,
                         OrgDb = org.Hs.eg.db,
                         keyType = "SYMBOL",
                         ont = "BP",
                         pAdjustMethod = "BH",
                         pvalueCutoff = 0.05,
                         qvalueCutoff = 0.2)
      go_results[[paste0(ct, "_up")]] <- ego_up
    }
    
    if (length(sig_down) >= 5) {
      ego_down <- enrichGO(gene = sig_down,
                           OrgDb = org.Hs.eg.db,
                           keyType = "SYMBOL",
                           ont = "BP",
                           pAdjustMethod = "BH",
                           pvalueCutoff = 0.05,
                           qvalueCutoff = 0.2)
      go_results[[paste0(ct, "_down")]] <- ego_down
    }
    
  } else {
    cat(ct, ": insufficient cells, skipped\n")
  }
}
all_markers_combined <- bind_rows(all_markers)
write.csv(all_markers_combined, "results/tables/all_celltypes_DEG.csv", row.names = FALSE)

###Purpose: Compare GO enrichment across ALL cell types side-by-side

gene_list_up <- lapply(all_markers, function(m) {
  m$gene[m$p_val_adj < 0.05 & m$avg_log2FC > 1]
})
gene_list_up <- gene_list_up[sapply(gene_list_up, length) >= 5]

gene_list_down <- lapply(all_markers, function(m) {
  m$gene[m$p_val_adj < 0.05 & m$avg_log2FC < -1]
})
gene_list_down <- gene_list_down[sapply(gene_list_down, length) >= 5]

# GO enrichment comparison — UP-regulated genes across cell types

ck_up <- compareCluster(geneCluster = gene_list_up,
                        fun = "enrichGO",
                        OrgDb = org.Hs.eg.db,
                        keyType = "SYMBOL",
                        ont = "BP",
                        pvalueCutoff = 0.05)

pdf("results/figures/go_up_compare.pdf", width = 11, height = 14)
print(
  dotplot(ck_up, showCategory = 3) +
    ggtitle("Top GO BP terms by cell type - UP regulated (Myeloma vs Healthy)") +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      axis.text.y = element_text(size = 10),
      plot.title = element_text(size = 13)
    ) +
    scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 35))
)
dev.off()

# EN: GO enrichment comparison — DOWN-regulated genes across cell types

ck_down <- compareCluster(geneCluster = gene_list_down,
                          fun = "enrichGO",
                          OrgDb = org.Hs.eg.db,
                          keyType = "SYMBOL",
                          ont = "BP",
                          pvalueCutoff = 0.05)

pdf("results/figures/go_down_compare.pdf", width = 11, height = 14)
print(
  dotplot(ck_down, showCategory = 3) +
    ggtitle("Top GO BP terms by cell type - DOWN regulated (Myeloma vs Healthy)") +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      axis.text.y = element_text(size = 10),
      plot.title = element_text(size = 13)
    ) +
    scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 35))
)
dev.off()