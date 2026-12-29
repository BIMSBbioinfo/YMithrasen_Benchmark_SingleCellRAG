# Step 08: Select highly variable genes
# Source: template_code/08_variable_genes.R of the single-sample Seurat pipeline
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

seu_filtered <- readRDS("06_cell_cycle.rds")
pdf("08_variable_genes_plots.pdf", width = 10, height = 7)

# PARAMETERS
n_variable       <- num_param("N_VARIABLE", 2000)
selection_method <- param("SELECTION_METHOD", "vst")
norm_method      <- param("NORM_METHOD", "lognorm")

if (norm_method == "sctransform") {
  cat("SCTransform was used: variable features already selected, step skipped\n")
} else {
  seu_filtered <- FindVariableFeatures(
    seu_filtered,
    selection.method = selection_method,
    nfeatures        = n_variable
  )

  top10 <- head(VariableFeatures(seu_filtered), 10)
  cat("Top 10 variable genes:", paste(top10, collapse = ", "), "\n")

  # Plot variable features
  plot1 <- VariableFeaturePlot(seu_filtered)
  plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE,
                       xnudge = 0, ynudge = 0)
  print(plot2)
}

invisible(dev.off())

saveRDS(seu_filtered, "08_variable_genes.rds")
writeLines(c(
  "# Step 08: Select highly variable genes",
  "",
  paste("- Variable features:", length(VariableFeatures(seu_filtered))),
  paste("- Top 10:", paste(head(VariableFeatures(seu_filtered), 10), collapse = ", ")),
  paste("- Seed:", seed)
), "08_variable_genes_report.md")
