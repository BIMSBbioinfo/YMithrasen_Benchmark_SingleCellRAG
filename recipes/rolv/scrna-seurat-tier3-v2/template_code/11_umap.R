# Step 11: UMAP embedding
# Source: template_code/11_umap.R of the single-sample Seurat pipeline
library(Seurat)
library(ggplot2)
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

seu_filtered <- readRDS("13_clustering.rds")
pdf("11_umap_plots.pdf", width = 10, height = 7)

# PARAMETERS
n_pcs     <- num_param("N_PCS", 20)
reduction <- param("REDUCTION", "pca")

seu_filtered <- RunUMAP(
  seu_filtered,
  dims      = 1:n_pcs,
  reduction = reduction,
  verbose   = FALSE
)

print(DimPlot(seu_filtered, reduction = "umap", label = TRUE) +
        ggtitle(paste0("UMAP (", n_pcs, " PCs from ", reduction, ")")))

invisible(dev.off())

saveRDS(seu_filtered, "11_umap.rds")
writeLines(c(
  "# Step 11: UMAP embedding",
  "",
  paste("- PCs used:", n_pcs, "from", reduction),
  "- Plot: 11_umap_plots.pdf",
  paste("- Seed:", seed)
), "11_umap_report.md")
