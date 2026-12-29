# Step 04: Filter low-quality cells
# Source: template_code/04_filter_cells.R of the single-sample Seurat pipeline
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

seu <- readRDS("03_qc_metrics.rds")

# PARAMETERS
min_feat      <- num_param("MIN_FEAT", 200)
max_feat      <- num_param("MAX_FEAT", 2500)
min_counts    <- num_param("MIN_COUNTS", 800)   # set 0 to skip
max_counts    <- num_param("MAX_COUNTS", "Inf") # set Inf to skip
max_mt        <- num_param("MAX_MT", 5)
filter_method <- param("FILTER_METHOD", "multiplets")
multiplet_col <- param("MULTIPLET_COL", "multiplets")
singlet_label <- param("SINGLET_LABEL", "singlet")
# Pipeline branch after QC: if median percent.mt > 10, raise max_mt to 15-25
median_mt_trigger <- num_param("MEDIAN_MT_TRIGGER", 10)
max_mt_raised     <- num_param("MAX_MT_RAISED", 15)

median_mt <- median(seu$percent.mt)
branch_note <- "not triggered"
if (median_mt > median_mt_trigger && max_mt < max_mt_raised) {
  branch_note <- paste0("median percent.mt ", round(median_mt, 2), " > ", median_mt_trigger,
                        ": max_mt raised from ", max_mt, " to ", max_mt_raised)
  cat(branch_note, "\n")
  max_mt <- max_mt_raised
}

n_before <- ncol(seu)

# Build filter expression
keep <- seu$nFeature_RNA > min_feat &
        seu$nFeature_RNA < max_feat &
        seu$percent.mt   < max_mt

if (min_counts > 0)    keep <- keep & seu$nCount_RNA > min_counts
if (is.finite(max_counts)) keep <- keep & seu$nCount_RNA < max_counts

# Optional: filter pre-annotated multiplets (e.g. from 10X CellRanger or ExperimentHub)
if (filter_method == "multiplets" && multiplet_col %in% colnames(seu@meta.data)) {
  keep <- keep & seu@meta.data[[multiplet_col]] == singlet_label
}

seu_filtered <- subset(seu, cells = colnames(seu)[keep])

cat("Cells before filtering:", n_before, "\n")
cat("Cells after filtering: ", ncol(seu_filtered), "\n")
cat("Cells removed:         ", n_before - ncol(seu_filtered), "\n")

saveRDS(seu_filtered, "04_filter_cells.rds")
writeLines(c(
  "# Step 04: Filter low-quality cells",
  "",
  paste("- Cells before:", n_before),
  paste("- Cells kept:", ncol(seu_filtered)),
  paste("- max_mt used:", max_mt),
  paste("- High-mitochondrial branch:", branch_note),
  paste("- Seed:", seed)
), "04_filter_cells_report.md")
