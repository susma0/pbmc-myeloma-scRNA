set.seed(42)
pbmc.markers <- FindAllMarkers(pbmc, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, max.cells.per.ident = 500)
write.csv(pbmc.markers, file = "pbmc_markers.csv", row.names = FALSE)
##Annotation
#BiocManager::install("SingleR")
#BiocManager::install("celldex")
library(SingleR)
library(celldex)
ref <- HumanPrimaryCellAtlasData()
pred <- SingleR(test = GetAssayData(pbmc, layer = "data"), 
                ref = ref, labels = ref$label.main)

pbmc$SingleR_label <- pred$labels
m<-table(pbmc$seurat_clusters, pbmc$SingleR_label)
# 转换成data.frame再保存，更稳妥
cluster_singleR_df <- as.data.frame(m)
write.csv(cluster_singleR_df, "cluster_singleR_annotation.csv", row.names = FALSE)
n<-read.csv("~/DESeq2/cluster_singleR_annotation.csv",header=T,sep= ",")
cluster_main_celltype<-n%>%group_by(Var1)%>%slice_max(order_by=Freq,n=1)
print(cluster_main_celltype)

#top 10 gene in each clusters
top10_markers_all <- pbmc.markers %>%
  filter(!grepl("^MT-", gene)) %>%
  filter(!grepl("^RP[SL]", gene)) %>%
  filter(p_val_adj < 0.05) %>%        # 新增：只保留统计显著的基因
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10) %>%
  arrange(cluster, desc(avg_log2FC))
print(top10_markers_all,n=180)
##enrichr
# 按cluster分组，每个cluster的基因用逗号连接，方便直接粘贴进Enrichr
top10_markers_all %>%
  group_by(cluster) %>%
  summarise(genes = paste(gene, collapse = " ")) %>%
  print(n = Inf)
#  6. 人工marker验证（修正语法错误后）
features_to_check <- c(
  "CD3D", "CD8A", "CCR7", "MS4A1", "CD79A", "CD14", "IL7R", "LEF1",
  "LYZ", "GNLY", "PPBP", "SELL", "S100A4", "FCGR3A",
  "MS4A7", "FCER1A", "CST3", "PF4",
  "MMP9", "CHI3L1", "CXCR1", "CXCR2",
  "STAB1", "SIGLEC1",
  "PAX5", "CD19", "CD22",
  "IL2RA", "CTLA4"
)
missing_genes <- features_to_check[!features_to_check %in% rownames(pbmc)]
print(missing_genes)
features_to_check <- features_to_check[features_to_check %in% rownames(pbmc)]

cluster_main_celltype<-n%>%group_by(Var1)%>%slice_max(order_by=Freq,n=1)
print(cluster_main_celltype)

DoHeatmap(pbmc, features = features_to_check, group.by = "seurat_clusters") +
  scale_fill_gradientn(colors = c("white", "red"))

# 7. 只针对可疑cluster做细化热图确认
pbmc_problem <- subset(pbmc, idents = problem_clusters)
DoHeatmap(pbmc_problem, features = features_to_check, group.by = "seurat_clusters") +
  scale_fill_gradientn(colors = c("white", "red"))

# 只保留存在的基因，避免后续画图报错
features_to_check <- features_to_check[features_to_check %in% rownames(pbmc)]


##Annotation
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
# 把注释加到Seurat对象

pbmc <- RenameIdents(pbmc, new.cluster.ids)

# 画图确认
DimPlot(pbmc, reduction = "umap", 
        label = TRUE,      # 在图上直接显示cell type名字
        label.size = 3,    # 字体大小
        repel = TRUE) +    # 避免label重叠
  theme(legend.position = "right")
pdf("/home/rocky/DESeq2/results/annotation.pdf",width=8,height=6)
print(DimPlot(pbmc, reduction = "umap", 
              label = TRUE,      # 在图上直接显示cell type名字
              label.size = 3,    # 字体大小
              repel = TRUE) +    # 避免label重叠
        theme(legend.position = "right"))
dev.off()
#check more gene in cluster 15
# 取cluster 15的前50个marker
top50_cluster15 <- pbmc.markers %>%
  filter(cluster == 15) %>%
  arrange(desc(avg_log2FC)) %>%
  select(gene, avg_log2FC, pct.1, pct.2, p_val_adj) %>%
  head(50)

print(top50_cluster15)

# 把基因名单独提取出来，方便复制进Enrichr
top50_cluster15 %>%
  pull(gene) %>%
  paste(collapse = "\n") %>%
  cat()
# 1. 看细胞数
table(Idents(pbmc))["15"]

# 2. 看这个cluster的QC指标
VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
        idents = "15")
# 马上跑这一行
summary(pbmc$percent.mt)

VlnPlot(pbmc, features = c("HBB", "HBA1", "GYPA"), idents = c("15"))
WhichCells<- c("HBB", "HBA1", "GYPA", "TFRC", "CD71")
DotPlot(pbmc, features = WhichCells) + 
  RotatedAxis() + ggtitle("Erythroblast")
prop.table(table(pbmc$condition[Idents(pbmc) == "15"]))
