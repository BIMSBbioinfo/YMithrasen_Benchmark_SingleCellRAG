# Step 09: Scale data
# Source: template_code/09_scale_data.R of the single-sample Seurat pipeline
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

seu_filtered <- readRDS("08_variable_genes.rds")

# PARAMETERS
scale_all_genes <- flag_param("SCALE_ALL_GENES", "FALSE")
vars_arg        <- param("VARS_TO_REGRESS", "")  # comma separated; empty = NULL (no regression)
vars_to_regress <- if (nzchar(vars_arg)) trimws(strsplit(vars_arg, ",")[[1]]) else NULL
norm_method     <- param("NORM_METHOD", "lognorm")

features_to_scale <- if (scale_all_genes) rownames(seu_filtered) else VariableFeatures(seu_filtered)

if (norm_method == "sctransform") {
  cat("SCTransform was used: data already scaled, step skipped\n")
} else {
  seu_filtered <- ScaleData(
    seu_filtered,
    features        = features_to_scale,
    vars.to.regress = vars_to_regress
  )

  cat("Scaling complete\n")
  cat("Features scaled:", length(features_to_scale), "\n")
  if (!is.null(vars_to_regress)) {
    cat("Covariates regressed:", paste(vars_to_regress, collapse = ", "), "\n")
  }
}

saveRDS(seu_filtered, "09_scale_data.rds")
writeLines(c(
  "# Step 09: Scale data",
  "",
  paste("- Features scaled:", length(features_to_scale)),
  paste("- Covariates regressed:", if (is.null(vars_to_regress)) "none" else vars_arg),
  paste("- Seed:", seed)
), "09_scale_data_report.md")
