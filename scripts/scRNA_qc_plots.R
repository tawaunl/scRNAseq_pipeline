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
    species <- "human"
    mt_pattern <- "^MT-"
    warning("Species could not be inferred. Defaulting to human.")
  }
  if (species=="human"){
    obj <- Add_Cell_QC_Metrics(object = obj, species = "human")
  } else if (species=="mouse"){
    obj <- Add_Cell_QC_Metrics(object = obj, species = "mouse",add_cell_cycle=F)
  }
  obj$species = species
  

  # QC plots
  QC_Plots_Combined_Vln(seurat_object = obj)
  FeatureScatter(obj, feature1 = "nCount_RNA", feature2 = "percent.mt")

  obj <- NormalizeData(obj)
  obj <- FindVariableFeatures(obj)
  obj <- ScaleData(obj)
  obj <- RunPCA(obj)
  ElbowPlot(obj)
  obj <- RunUMAP(obj, dims = 1:10)
  DimPlot(obj, reduction = "umap", group.by = "scDblFinder")

  seurat_list[[basename(file)]] <- obj
  obj$orig.ident <- basename(file)
}

dev.off()

# Merge all into one
combined <- merge(seurat_list[[1]], y = seurat_list[-1],
                  add.cell.ids = names(seurat_list), project = "combined")

pdf("results/r_analysis/combined_qc_report.pdf")
QC_Plots_Combined_Vln(seurat_object = combined)

QC_Plot_UMIvsGene(seurat_object = combined,
                  low_cutoff_gene = 600, high_cutoff_gene = 5500,
                  low_cutoff_UMI = 500, high_cutoff_UMI = 50000)

QC_Plot_GenevsFeature(seurat_object = combined,
                      feature1 = "percent_mito", low_cutoff_gene = 600,
                      high_cutoff_gene = 5500, high_cutoff_feature = 20)
dev.off()

# Downstream clustering
combined <- FindNeighbors(combined, dims = 1:10)
combined <- FindClusters(combined, resolution = 0.5)
combined <- RunUMAP(combined, dims = 1:10)

# Marker gene identification
markers <- FindAllMarkers(combined, only.pos = TRUE,
                          min.pct = 0.25, logfc.threshold = 0.25)
write.csv(markers, file = "results/r_analysis/markers.csv", row.names = FALSE)

# Output format based on user config
output_type <- Sys.getenv("COMBINED_OUTPUT_TYPE", "sce")  # either 'sce' or 'anndata'

if (tolower(output_type) == "anndata") {
  SaveH5Seurat(combined, filename = "results/r_analysis/combined.h5Seurat", overwrite = TRUE)
  Convert("results/r_analysis/combined.h5Seurat", dest = "h5ad", overwrite = TRUE)
} else {
  sce <- as.SingleCellExperiment(combined)
  saveRDS(sce, file = "results/r_analysis/combined.rds")
}
# Save final Seurat object as RDS
saveRDS(combined, file = "results/r_analysis/combined_seurat.rds")
