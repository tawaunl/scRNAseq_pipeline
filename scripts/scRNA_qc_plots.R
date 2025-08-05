library(Seurat)
library(ggplot2)
library(patchwork)
library(SingleCellExperiment)
library(SeuratDisk)

args <- commandArgs(trailingOnly = TRUE)

pdf("results/r_analysis/qc_report.pdf")

seurat_list <- list()

for (file in args) {
  obj <- readRDS(file)

  # Infer species
  if (any(grepl("^MT-", rownames(obj)))) {
    species <- "human"
    mt_pattern <- "^MT-"
  } else if (any(grepl("^mt-", rownames(obj)))) {
    species <- "mouse"
    mt_pattern <- "^mt-"
  } else {
    species <- "unknown"
    mt_pattern <- "^MT-"
    warning("Species could not be inferred. Defaulting to human.")
  }

  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = mt_pattern)

  # QC plots
  VlnPlot(obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), pt.size = 0.1)
  FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "percent.mt")

  obj <- NormalizeData(obj)
  obj <- FindVariableFeatures(obj)
  obj <- ScaleData(obj)
  obj <- RunPCA(obj)
  ElbowPlot(obj)
  obj <- RunUMAP(obj, dims = 1:10)
  DimPlot(obj, reduction = "umap", group.by = "scDblFinder")

  seurat_list[[basename(file)]] <- obj
}

dev.off()

# Merge all into one
combined <- merge(seurat_list[[1]], y = seurat_list[-1], add.cell.ids = names(seurat_list), project = "combined")

# Output format based on user config
output_type <- Sys.getenv("COMBINED_OUTPUT_TYPE", "sce")  # either 'sce' or 'anndata'

if (tolower(output_type) == "anndata") {
  SaveH5Seurat(combined, filename = "results/r_analysis/combined.h5Seurat", overwrite = TRUE)
  Convert("results/r_analysis/combined.h5Seurat", dest = "h5ad", overwrite = TRUE)
} else {
  sce <- as.SingleCellExperiment(combined)
  saveRDS(sce, file = "results/r_analysis/combined.rds")
}

# Downstream clustering
combined <- FindNeighbors(combined, dims = 1:10)
combined <- FindClusters(combined, resolution = 0.5)
combined <- RunUMAP(combined, dims = 1:10)

# Marker gene identification
markers <- FindAllMarkers(combined, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(markers, file = "results/r_analysis/markers.csv", row.names = FALSE)

# Save final Seurat object as RDS
saveRDS(combined, file = "results/r_analysis/combined_seurat.rds")
