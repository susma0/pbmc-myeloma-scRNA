library(Seurat)
library(SeuratObject)
library(dplyr)
#look information in SeuratObj
colnames(pbmc@meta.data)
table(pbmc$condition)
# 关键：看看每个condition下面，是否有"样本"这个更细的层级
# 比如同一个healthy_7d条件下，是不是有多个不同的10X run（不同的病人/批次）
table(pbmc$sample_id, pbmc$condition)  # 如果有sample_id这一列的话
head(pbmc@meta.data)


#"探索性地看这1个病人 vs 这1个健康人之间
#基因表达和通路层面存在哪些差异——作为假设生成（hypothesis generating）
#而不是确证性的群体结论。

levels(Idents(pbmc))
pbmc$cell_type<-Idents(pbmc)
table(pbmc$cell_type,pbmc$condition)
cell_difference<-FindMarkers(pbmc,slot="counts",cells.1=pbmc)
prop_table <- prop.table(table(pbmc$cell_type, pbmc$condition), margin = 2) * 100
round(prop_table, 1)

# 查中性粒细胞marker (S100A8, S100A9, FCGR3B, CSF3R)
FeaturePlot(pbmc, features = c("S100A8", "S100A9", "FCGR3B", "CSF3R"))

# 查HSC marker (CD34, KIT, AVP)
FeaturePlot(pbmc, features = c("CD34", "KIT", "AVP"))

# 查这个cluster在4个condition里的分布
table(pbmc$seurat_clusters = c("4","14"), pbmc$condition)  # cluster号换成你实际的
library(Seurat)
library(dplyr)
library(clusterProfiler)
library(org.Hs.eg.db)
# 如果还没装过BiocManager,先装这个
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

# 用BiocManager安装这两个包
BiocManager::install("clusterProfiler")
BiocManager::install("org.Hs.eg.db")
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
    
    # 第一步：DEG分析
    markers <- FindMarkers(sub,
                           ident.1 = "Myeloma_24h",
                           ident.2 = "Healthy_24h",
                           test.use = "wilcox",
                           min.pct = 0.1,
                           logfc.threshold = 0.25)
    markers$gene <- rownames(markers)
    markers$cell_type <- ct
    all_markers[[ct]] <- markers
    
    # 第二步：筛选显著的
    sig_up <- markers$gene[markers$p_val_adj < 0.05 & markers$avg_log2FC > 1]
    sig_down <- markers$gene[markers$p_val_adj < 0.05 & markers$avg_log2FC < -1]
    
    cat(ct, ": 上调", length(sig_up), "个, 下调", length(sig_down), "个\n")
    
    # 第三步：GO富集(上调和下调分开做,更容易解读)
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
    cat(ct, ": 细胞数不足,跳过\n")
  }
}
all_markers_combined <- bind_rows(all_markers)
write.csv(all_markers_combined, "all_celltypes_DEG.csv", row.names = FALSE)


DEG<-read.csv("all_celltypes_DEG.csv")
head(DEG)
# 转成data.frame方便看
go_table <- as.data.frame(go_results[["Monocyte_up"]])
View(go_table)

# 画图直观看(推荐,比纯看表格直观很多)
dotplot(go_results[["Monocyte_up"]], showCategory = 15)
names(go_results)
pbmc@meta.data
names(pbmc@meta.data)
