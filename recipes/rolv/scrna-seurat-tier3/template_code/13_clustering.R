# Step 13: Cluster cells
# Source: template_code/13_clustering.R of the single-sample Seurat pipeline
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

seu_filtered <- readRDS("12_neighbours.rds")

# PARAMETERS
resolution <- num_param("RESOLUTION", 0.5)
algorithm  <- num_param("ALGORITHM", 1)  # 1 = Louvain

seu_filtered <- FindClusters(
  seu_filtered,
  resolution = resolution,
  algorithm  = algorithm,
  verbose    = FALSE
)

cat("Cluster sizes:\n")
print(table(Idents(seu_filtered)))
cat("Total clusters:", length(levels(Idents(seu_filtered))), "\n")

# UMAP is computed in the next step; plot here only if an embedding already exists
if ("umap" %in% names(seu_filtered@reductions)) {
  print(DimPlot(seu_filtered, reduction = "umap", label = TRUE) +
          ggtitle(paste0("Clusters (res = ", resolution, ", algorithm = ", algorithm, ")")))
}

saveRDS(seu_filtered, "13_clustering.rds")
writeLines(c(
  "# Step 13: Cluster cells",
  "",
  paste("- Resolution:", resolution, " Algorithm:", algorithm),
  paste("- Clusters:", nlevels(Idents(seu_filtered))),
  paste("- Sizes:", paste(levels(Idents(seu_filtered)), as.vector(table(Idents(seu_filtered))), sep = "=", collapse = ", ")),
  paste("- Seed:", seed)
), "13_clustering_report.md")
