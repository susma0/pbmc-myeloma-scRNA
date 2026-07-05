###Cell type Annotation

###Package needed:
#BiocManager::install("SingleR")
#BiocManager::install("celldex")
library(SingleR)
library(celldex)
library(patchwork)

#Find marker genes that define each cluster
set.seed(42)
pbmc.markers <- FindAllMarkers(pbmc, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, max.cells.per.ident = 500)
write.csv(pbmc.markers, file = "~/DESeq2/results/tables/pbmc_markers.csv", row.names = FALSE)

#Using SingleR as a cross-check for manual cell type annotation
ref <- HumanPrimaryCellAtlasData()
pred <- SingleR(test = GetAssayData(pbmc, layer = "data"), 
                ref = ref, labels = ref$label.main)
pbmc$SingleR_label <- pred$labels
cluster_singleR_df <- as.data.frame(table(pbmc$seurat_clusters, pbmc$SingleR_label))
write.csv(cluster_singleR_df, "~/DESeq2/results/tables/cluster_singleR_annotation.csv", row.names = FALSE)

#Choose the most frequent label as that cluster's identity
cluster_main_celltype<-cluster_singleR_df%>%group_by(Var1)%>%slice_max(order_by=Freq,n=1)
write.csv(cluster_main_celltype, "~/DESeq2/results/tables/cluster_main_celltype_singleR_reference.csv", row.names = FALSE)

#Find top marker genes for each cluster, to be used as evidence for manual annotation.
top10_markers_all <- pbmc.markers %>%
  filter(!grepl("^MT-", gene)) %>%
  filter(!grepl("^RP[SL]", gene)) %>%
  filter(p_val_adj < 0.05) %>%       
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10) %>%
  arrange(cluster, desc(avg_log2FC))
print(top10_markers_all,n=180)

##enrichr website:Format as comma/space separated gene lists per cluster, 
#for pasting directly into Enrichr website for quick cross-check.
top10_markers_all %>%
  group_by(cluster) %>%
  summarise(genes = paste(gene, collapse = " ")) %>%
  print(n = Inf)

#Check known canonical marker genes across all clusters via heatmap
features_to_check <- c(
  "CD3D", "CD8A", "CCR7", "MS4A1", "CD79A", "CD14", "IL7R", "LEF1",
  "LYZ", "GNLY", "PPBP", "SELL", "S100A4", "FCGR3A",
  "MS4A7", "FCER1A", "CST3", "PF4",
  "MMP9", "CHI3L1", "CXCR1", "CXCR2",
  "STAB1", "SIGLEC1",
  "PAX5", "CD19", "CD22",
  "IL2RA", "CTLA4")

#Some genes may not exist in this dataset — check and 
#remove missing ones before plotting to avoid errors.
missing_genes <- features_to_check[!features_to_check %in% rownames(pbmc)]
features_to_check <- features_to_check[features_to_check %in% rownames(pbmc)]
###Method 1 : Heatmap
pbmc1<-subset(pbmc,idents=0:7)
pbmc2<-subset(pbmc,idents=8:16)
plot1<-DoHeatmap(pbmc1, features = features_to_check, group.by = "seurat_clusters",size=3,draw.line=FALSE) +
  scale_fill_gradientn(colors = c("white", "red"))+
  theme(axis.text.y = element_text(size = 8), 
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank()) +
  NoLegend()
plot2<-DoHeatmap(pbmc2, features = features_to_check, group.by = "seurat_clusters",size=3,draw.line=FALSE) +
  scale_fill_gradientn(colors = c("white", "red"))+
  theme(axis.text.y = element_text(size = 8), 
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank()) +
  NoLegend()
plot1+plot2
pdf("~/DESeq2/results/figures/Heatmap_markers.pdf",width=8,height = 6)
print(plot1+plot2)
dev.off()
###Method 2 :Dotplot
DotPlot(pbmc, features = features_to_check, group.by = "seurat_clusters") + 
  RotatedAxis
  scale_color_gradientn(colors = c("blue", "white", "red")) + 
  labs(size = "Proportion Expressed", color = "Average Expression")
pdf("~/DESeq2/results/figures/Dotplot_markers.pdf",width=8,height = 6)
print(DotPlot(pbmc, features = features_to_check, group.by = "seurat_clusters") + 
        RotatedAxis() + 
        scale_color_gradientn(colors = c("blue", "white", "red")) + 
        labs(size = "Proportion Expressed", color = "Average Expression"))
dev.off()
# Investigate ambiguous clusters in more depth BEFORE finalizing annotation.
#problem_clusters <- c("14", "15") 
#pbmc_problem <- subset(pbmc, idents = problem_clusters)
#DoHeatmap(pbmc_problem, features = features_to_check, group.by = "seurat_clusters") +
#  scale_fill_gradientn(colors = c("white", "red"))

### manual cell type annotation
new.cluster.ids <- c(
  "0" = "Naive CD4+ T",
  "1" = "NK",
  "2" = "Monocyte",
  "3" = "Treg",
  "4" = "Neutrophil",
  "5" = "Naive CD8+ T",
  "6" = "Memory CD8+ T",
  "7" = "B cell",
  "8" = "cDC2",
  "9" = "MAIT",
  "10" = "NK",
  "11" = "Naive CD8+ T",
  "12" = "Mast Cell",
  "13" = "cDC2",
  "14" = "Neutrophil",
  "15" = "Erythroblast",
  "16" = "pDC"
)
#RenameIdents only updates Idents(pbmc), not meta.data. Store it
#explicitly as a meta.data column so it can be referenced later
#via pbmc$cell_type (e.g., in DEG analysis, subsetting by type).
pbmc <- RenameIdents(pbmc, new.cluster.ids)
pbmc$cell_type<-Idents(pbmc) # add cell type into meta.data

# comfirm annotation visually
DimPlot(pbmc, reduction = "umap", 
        label = TRUE,     #display cell type labels on the plot
        label.size = 3,    
        repel = TRUE) +   #avoid label overlap
  theme(legend.position = "right")
pdf("/home/rocky/DESeq2/results/figures/annotation.pdf",width=8,height=6)
print(DimPlot(pbmc, reduction = "umap", 
              label = TRUE,      
              label.size = 3,   
              repel = TRUE) +   
        theme(legend.position = "right"))
dev.off()
