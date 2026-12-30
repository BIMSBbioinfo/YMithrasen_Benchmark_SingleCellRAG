# Step 07: Normalise counts
# Source: template_code/07_normalise.R of the single-sample Seurat pipeline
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

seu_filtered <- readRDS("04_filter_cells.rds")

# PARAMETERS
norm_method  <- param("NORM_METHOD", "lognorm")  # "lognorm" or "sctransform"
scale_factor <- num_param("SCALE_FACTOR", 10000)

if (norm_method == "lognorm") {
  seu_filtered <- NormalizeData(
    seu_filtered,
    normalization.method = "LogNormalize",
    scale.factor         = scale_factor
  )
  cat("Log-normalisation complete\n")

} else if (norm_method == "sctransform") {
  seu_filtered <- SCTransform(seu_filtered, verbose = FALSE)
  cat("SCTransform normalisation complete\n")
  cat("Note: ScaleData and FindVariableFeatures are incorporated in SCTransform\n")
  cat("      Steps 08 and 09 are skipped when using SCTransform\n")

} else {
  stop("norm_method must be 'lognorm' or 'sctransform'")
}

saveRDS(seu_filtered, "07_normalise.rds")
writeLines(c(
  "# Step 07: Normalise counts",
  "",
  paste("- Method:", norm_method),
  paste("- Scale factor:", scale_factor),
  paste("- Seed:", seed)
), "07_normalise_report.md")
