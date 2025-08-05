library(Seurat)
library(scDblFinder)
library(SingleCellExperiment)

args <- commandArgs(trailingOnly=TRUE)
input_file <- args[1]
output_file <- args[2]
species <- args[3]

mat <- Read10X_h5(input_file)
seurat <- CreateSeuratObject(counts = mat)

seurat <- NormalizeData(seurat)
seurat <- FindVariableFeatures(seurat)
seurat <- ScaleData(seurat)
seurat <- RunPCA(seurat)

sce <- as.SingleCellExperiment(seurat)
sce <- scDblFinder(sce, samples="auto")

seurat$scDblFinder <- sce$scDblFinder.class
saveRDS(seurat, file = output_file)
