library(hdf5r)
library(Seurat)
library(harmony)
# 确保文件名和Seurat# 确保文件名和路径完全匹配
# 假设你的 h5 文件放在当前工作目录下的 data/raw/ 文件夹里
h5_path <- "~/DESeq2/data/raw/PBMC_Isolation.h5" 
# 使用 Read10X_h5 读取
pbmc.data <- Read10X_h5(filename = h5_path)

# 然后创建 Seurat 对象
pbmc<- CreateSeuratObject(counts = pbmc.data,min.cell=3,min.features = 200)                     
# 获取细胞名称 (包含 -1, -2, -3, -4 后缀)
cell_names <- colnames(pbmc)

# 使用 case_when 给细胞添加 condition 列
library(dplyr)
pbmc$condition <- case_when(
  grepl("-1$", cell_names) ~ "Healthy_24h",
  grepl("-2$", cell_names) ~ "Myeloma_24h",
  grepl("-3$", cell_names) ~ "Healthy_7d",
  grepl("-4$", cell_names) ~ "Myeloma_7d"
)


#check the content of mitochondria
pbmc[["percent.mt"]]<-PercentageFeatureSet(pbmc,pattern = "^MT-")
#head(rownames(pbmc),n=50)
#grep(pattern = "MT", x= rownames(pbmc),ignore.case=TRUE,value=TRUE)
VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
pbmc <- subset(pbmc, subset = nFeature_RNA > 500 & nFeature_RNA < 6000 & percent.mt < 5)

# 过滤后，对比一下细胞数量的变化
#print(paste("过滤前细胞数:", ncol(pbmc)))
#print(paste("过滤后细胞数:", ncol(pbmc_filtered)))
# 第一步：数据归一化（NormalizeData）
# 把测序深度差异抹平，让不同细胞的数据可以公平比较
pbmc <- NormalizeData(pbmc)#default using log transform  
#scale data and run PCA
pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000)
pbmc <- ScaleData(pbmc)
pbmc<-RunPCA(pbmc,features= VariableFeatures(object=pbmc))
VizDimLoadings(pbmc,dim=1:2)
pbmc <- RunUMAP(pbmc, reduction = "pca", dims = 1:15,reduction.name="umap_uncorrected")
DimPlot(pbmc, reduction = "umap", group.by = "condition")
pbmc <- RunHarmony(pbmc, group.by.vars = "condition", verbose = TRUE)
pbmc <- FindNeighbors(pbmc, reduction = "harmony", dims = 1:15)
pbmc <- FindClusters(pbmc, resolution = 0.5)
pbmc <- RunUMAP(pbmc, reduction = "harmony", dims = 1:15)
DimPlot(pbmc, reduction = "umap", group.by = "condition")#conditions
DimPlot(pbmc, reduction = "umap", group.by = "seurat_clusters")#clusters
pdf("/home/rocky/DESeq2/results/UMAP-condition-harmony.pdf",width=8,height=6)
print(DimPlot(pbmc, reduction = "umap",group.by = "condition"))
dev.off()
pdf("/home/rocky/DESeq2/results/UMAP-clusters-after-harmony.pdf",width=8,height=6)
print(DimPlot(pbmc, reduction = "umap",group.by = "seurat_clusters"))
dev.off()
