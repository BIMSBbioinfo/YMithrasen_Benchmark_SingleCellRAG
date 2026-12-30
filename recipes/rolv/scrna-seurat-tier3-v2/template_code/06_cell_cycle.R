# Step 06: Cell cycle scoring
# Source: template_code/06_cell_cycle.R of the single-sample Seurat pipeline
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

seu_filtered <- readRDS("07_normalise.rds")
pdf("06_cell_cycle_plots.pdf", width = 10, height = 7)

# PARAMETERS
regress_cell_cycle <- flag_param("REGRESS_CELL_CYCLE", "FALSE")
cc_gene_source     <- param("CC_GENE_SOURCE", "seurat")  # "seurat" uses built-in cc.genes

# Load cell cycle gene sets
if (cc_gene_source == "seurat") {
  s_genes   <- cc.genes$s.genes
  g2m_genes <- cc.genes$g2m.genes
} else {
  s_genes   <- readLines(param("S_GENES_PATH", ""))
  g2m_genes <- readLines(param("G2M_GENES_PATH", ""))
}

# Score cells for cell cycle phase
seu_filtered <- CellCycleScoring(
  seu_filtered,
  s.features   = s_genes,
  g2m.features = g2m_genes,
  set.ident    = TRUE
)

cat("Cell cycle phase distribution:\n")
print(table(seu_filtered$Phase))

# Visualise cell cycle marker distributions
print(RidgePlot(seu_filtered,
                features = c("PCNA", "TOP2A", "MCM6", "MKI67"),
                ncol = 2))

# PCA on cell cycle genes to check separation by phase
# Nothing is scaled yet at this point of the pipeline, so scale the cell cycle genes
# for this diagnostic PCA only (step 09 scales again before the real PCA)
# RunPCA fails on genes absent from the data, so keep only those present
cc_present <- intersect(c(s_genes, g2m_genes), rownames(seu_filtered))
seu_filtered <- ScaleData(seu_filtered, features = cc_present, verbose = FALSE)
seu_filtered <- RunPCA(seu_filtered, features = cc_present,
                       verbose = FALSE)
print(DimPlot(seu_filtered) + ggtitle("PCA coloured by cell cycle phase"))

# Optional: regress out cell cycle effects during scaling
if (regress_cell_cycle) {
  cat("Regressing out cell cycle scores...\n")
  seu_filtered <- ScaleData(seu_filtered,
                            vars.to.regress = c("S.Score", "G2M.Score"),
                            features        = rownames(seu_filtered))
  # Re-run PCA to confirm cell cycle is removed
  if (length(VariableFeatures(seu_filtered)) > 0) {  # none yet in this step order
    seu_filtered <- RunPCA(seu_filtered,
                           features = VariableFeatures(seu_filtered),
                           verbose  = FALSE)
  }
  seu_filtered <- RunPCA(seu_filtered,
                         features = cc_present,
                         verbose  = FALSE)
  print(DimPlot(seu_filtered) + ggtitle("PCA after cell cycle regression"))
}

invisible(dev.off())

saveRDS(seu_filtered, "06_cell_cycle.rds")
writeLines(c(
  "# Step 06: Cell cycle scoring",
  "",
  paste("- Phase counts:", paste(names(table(seu_filtered$Phase)), as.vector(table(seu_filtered$Phase)), collapse = ", ")),
  paste("- Regress cell cycle:", regress_cell_cycle),
  paste("- Seed:", seed)
), "06_cell_cycle_report.md")
