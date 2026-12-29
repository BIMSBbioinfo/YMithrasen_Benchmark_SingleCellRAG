# Step 03: Compute QC metrics
# Source: template_code/03_qc_metrics.R of the single-sample Seurat pipeline
library(Seurat)
library(patchwork)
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

seu <- readRDS("02_load_data.rds")
pdf("03_qc_metrics_plots.pdf", width = 10, height = 7)

# PARAMETERS
mt_pattern   <- param("MT_PATTERN", "^MT-")       # "^MT-" human, "^mt-" mouse
ribo_pattern <- param("RIBO_PATTERN", "^RP[SL]")  # ribosomal gene pattern (optional)
compute_ribo <- flag_param("COMPUTE_RIBO", "FALSE")

# Mitochondrial percentage
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = mt_pattern)

# Ribosomal percentage (optional)
if (compute_ribo) {
  seu[["percent.ribo"]] <- PercentageFeatureSet(seu, pattern = ribo_pattern)
}

cat("QC metrics computed. Summary:\n")
print(summary(seu@meta.data[, c("nFeature_RNA", "nCount_RNA", "percent.mt")]))

# Violin plot — inspect to choose filtering thresholds
features_to_plot <- c("nFeature_RNA", "nCount_RNA", "percent.mt")
if (compute_ribo) features_to_plot <- c(features_to_plot, "percent.ribo")
print(VlnPlot(seu, features = features_to_plot, ncol = length(features_to_plot)))

# Scatter plots — relationships between QC metrics
plot1 <- FeatureScatter(seu, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(seu, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
print(plot1 + plot2)

invisible(dev.off())

saveRDS(seu, "03_qc_metrics.rds")
writeLines(c(
  "# Step 03: Compute QC metrics",
  "",
  paste("- Cells:", ncol(seu)),
  paste("- Median genes per cell:", median(seu$nFeature_RNA)),
  paste("- Median UMIs per cell:", median(seu$nCount_RNA)),
  paste("- Median percent.mt:", round(median(seu$percent.mt), 2)),
  paste("- Seed:", seed)
), "03_qc_metrics_report.md")
