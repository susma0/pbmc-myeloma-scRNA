### Purpose:  Quality control and unsupervised clustering of all cells 
### to identify distinct cell populations, prior to cell type annotation.
rm(list=ls())

### Packages needed: Seurat
library(hdf5r)
library(Seurat)
library(harmony)
library(dplyr)

#Load data
h5_path <- "~/DESeq2/data/raw/PBMC_Isolation.h5" 
pbmc.data <- Read10X_h5(filename = h5_path)
pbmc<- CreateSeuratObject(counts = pbmc.data,min.cell=3,min.features = 200)                     

# Label each cell with its sample of origin (condition)
cell_names <- colnames(pbmc)
pbmc$condition <- case_when(
  grepl("-1$", cell_names) ~ "Healthy_24h",
  grepl("-2$", cell_names) ~ "Myeloma_24h",
  grepl("-3$", cell_names) ~ "Healthy_7d",
  grepl("-4$", cell_names) ~ "Myeloma_7d"
)

#QC metrics
pbmc[["percent.mt"]]<-PercentageFeatureSet(pbmc,pattern = "^MT-")
VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
pbmc <- subset(pbmc, subset = nFeature_RNA > 500 & nFeature_RNA < 6000 & percent.mt < 5)

# Normalize and find variable features
pbmc <- NormalizeData(pbmc)  #default using log transform  
pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000)

#Dimensionality reduction & clustering
#Generate UMAP on uncorrected PCA space, to visually check whether cells separate
#by condition(batch effect) than by true cell type, before batch correction
pbmc <- ScaleData(pbmc)
pbmc<-RunPCA(pbmc,features= VariableFeatures(object=pbmc))
pbmc <- RunUMAP(pbmc, reduction = "pca", dims = 1:15,reduction.name="umap_uncorrected")
DimPlot(pbmc, reduction = "umap_uncorrected", group.by = "condition")

#Using Harmony to correct batch effect, treating "condition" as the batch variable, 
#so that clustering reflects cell type rather than technical differences.
pbmc <- RunHarmony(pbmc, group.by.vars = "condition", verbose = TRUE)
pbmc <- FindNeighbors(pbmc, reduction = "harmony", dims = 1:15)
pbmc <- FindClusters(pbmc, resolution = 0.5)
pbmc <- RunUMAP(pbmc, reduction = "harmony", dims = 1:15)
DimPlot(pbmc, reduction = "umap", group.by = "condition")#conditions
DimPlot(pbmc, reduction = "umap", group.by = "seurat_clusters")#clusters


# save results
pdf("/home/rocky/DESeq2/results/figures/UMAP-condition-harmony.pdf",width=8,height=6)
print(DimPlot(pbmc, reduction = "umap",group.by = "condition"))
dev.off()
pdf("/home/rocky/DESeq2/results/figures/UMAP-condition-uncorrected.pdf",width=8,height=6)
print(DimPlot(pbmc, reduction = "umap_uncorrected",group.by = "condition"))
dev.off()
pdf("/home/rocky/DESeq2/results/figures/UMAP-clusters-after-harmony.pdf",width=8,height=6)
print(DimPlot(pbmc, reduction = "umap",group.by = "seurat_clusters"))
dev.off()
