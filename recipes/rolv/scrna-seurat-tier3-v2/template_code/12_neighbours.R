# Step 12: Build neighbour graph
# Source: template_code/12_neighbours.R of the single-sample Seurat pipeline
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

seu_filtered <- readRDS("10_pca.rds")

# PARAMETERS
n_pcs     <- num_param("N_PCS", 20)
reduction <- param("REDUCTION", "pca")

seu_filtered <- FindNeighbors(
  seu_filtered,
  dims      = 1:n_pcs,
  reduction = reduction,
  verbose   = FALSE
)

cat("kNN/SNN graph built using", n_pcs, "PCs from", reduction, "\n")

saveRDS(seu_filtered, "12_neighbours.rds")
writeLines(c(
  "# Step 12: Build neighbour graph",
  "",
  paste("- PCs used:", n_pcs, "from", reduction),
  paste("- Graphs:", paste(Graphs(seu_filtered), collapse = ", ")),
  paste("- Seed:", seed)
), "12_neighbours_report.md")
