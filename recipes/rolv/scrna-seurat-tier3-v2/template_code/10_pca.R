# Step 10: PCA
# Source: template_code/10_pca.R of the single-sample Seurat pipeline
library(Seurat)
inp <- jsonlite::fromJSON("input.json")
param <- function(key, default) {
  v <- inp[[key]]
  if (is.null(v) || length(v) == 0 || !nzchar(trimws(as.character(v)[1]))) default else as.character(v)[1]
}
num_param  <- function(key, default) as.numeric(param(key, default))
flag_param <- function(key, default) as.logical(toupper(param(key, default)))

seed <- num_param("SEED", 42)
set.seed(seed)
cat("Seed in use:", seed, "\n")

seu_filtered <- readRDS("09_scale_data.rds")
pdf("10_pca_plots.pdf", width = 10, height = 7)

# PARAMETERS
n_pcs_compute    <- num_param("N_PCS_COMPUTE", 50)
n_pcs_print      <- num_param("N_PCS_PRINT", 5)
n_features_print <- num_param("N_FEATURES_PRINT", 5)

seu_filtered <- RunPCA(
  seu_filtered,
  features = VariableFeatures(object = seu_filtered),
  npcs     = n_pcs_compute,
  verbose  = FALSE
)

# Print top gene loadings
print(seu_filtered[["pca"]], dims = 1:n_pcs_print, nfeatures = n_features_print)

# Visualisations
print(VizDimLoadings(seu_filtered, dims = 1:2, reduction = "pca"))
print(DimPlot(seu_filtered, reduction = "pca") + NoLegend())
DimHeatmap(seu_filtered, dims = 1:15, cells = 500, balanced = TRUE)

# Elbow plot — use this to choose n_pcs for downstream steps
print(ElbowPlot(seu_filtered, ndims = n_pcs_compute))
cat("Inspect the elbow plot and set N_PCS and DOUBLET_N_PCS accordingly\n")

invisible(dev.off())

saveRDS(seu_filtered, "10_pca.rds")
writeLines(c(
  "# Step 10: PCA",
  "",
  paste("- PCs computed:", ncol(Embeddings(seu_filtered, "pca"))),
  "- Inspect the elbow plot in 10_pca_plots.pdf",
  paste("- Seed:", seed)
), "10_pca_report.md")
