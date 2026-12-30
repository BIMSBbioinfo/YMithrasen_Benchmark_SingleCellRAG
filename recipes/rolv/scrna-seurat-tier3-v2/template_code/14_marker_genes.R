# Step 14: Find marker genes
# Source: template_code/14_marker_genes.R of the single-sample Seurat pipeline
library(Seurat)
library(dplyr)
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

seu_filtered <- readRDS("05_doublets.rds")
pdf("14_marker_genes_plots.pdf", width = 10, height = 7)

# PARAMETERS
test_method     <- param("TEST_METHOD", "wilcox")
logfc_threshold <- num_param("LOGFC_THRESHOLD", 0.25)
min_pct         <- num_param("MIN_PCT", 0.25)
only_positive   <- flag_param("ONLY_POSITIVE", "TRUE")
top_n_heatmap   <- num_param("TOP_N_HEATMAP", 10)
output_file     <- param("OUTPUT_FILE", "all_cluster_markers.csv")

# Specific cluster comparison (optional — empty to skip)
split_arg <- function(x) if (nzchar(x)) trimws(strsplit(x, ",")[[1]]) else NULL
cluster_ident_1 <- split_arg(param("CLUSTER_IDENT_1", ""))
cluster_ident_2 <- split_arg(param("CLUSTER_IDENT_2", ""))

# Genes to visualise
feature_genes <- split_arg(param("FEATURE_GENES", "MS4A1,GNLY,CD3E,CD14,FCER1A,FCGR3A,LYZ,PPBP,CD8A"))

if (!is.null(cluster_ident_1)) {
  cluster_markers <- FindMarkers(seu_filtered, ident.1 = cluster_ident_1,
                                 ident.2 = cluster_ident_2, test.use = test_method)
  cat("Top markers for cluster", cluster_ident_1, ":\n")
  print(head(cluster_markers, 5))
}

# Find markers for every cluster vs all others
sc_markers <- FindAllMarkers(
  seu_filtered,
  only.pos        = only_positive,
  min.pct         = min_pct,
  logfc.threshold = logfc_threshold,
  test.use        = test_method
)

# Top markers per cluster
top_markers <- sc_markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > logfc_threshold) %>%
  slice_head(n = 5) %>%
  ungroup()

cat("Top markers per cluster:\n")
print(top_markers)

# Save full table
write.csv(sc_markers, file = output_file, row.names = FALSE)
cat("Marker table saved to:", output_file, "\n")

# Visualisations
print(FeaturePlot(seu_filtered, features = feature_genes))
print(VlnPlot(seu_filtered,    features = feature_genes))

# Heatmap of top N markers per cluster
top_heatmap <- sc_markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > logfc_threshold) %>%
  slice_head(n = top_n_heatmap) %>%
  ungroup()

print(DoHeatmap(seu_filtered, features = top_heatmap$gene) + NoLegend())

invisible(dev.off())

saveRDS(seu_filtered, "14_marker_genes.rds")
writeLines(c(
  "# Step 14: Find marker genes",
  "",
  paste("- Markers found:", nrow(sc_markers)),
  paste("- Table:", output_file),
  "- Top markers per cluster:",
  paste0("  - cluster ", top_markers$cluster, ": ", top_markers$gene),
  paste("- Seed:", seed)
), "14_marker_genes_report.md")
