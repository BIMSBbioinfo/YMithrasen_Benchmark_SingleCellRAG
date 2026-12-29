# Step 02: Load count data
# Source: template_code/02_load_data.R of the single-sample Seurat pipeline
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

# PARAMETERS
input_type   <- param("INPUT_TYPE", "mtx")     # one of: "mtx", "h5", "rds", "sce", "matrix"
data_path    <- param("DATA_DIR", "")          # for mtx: folder path; for others: file path
project_name <- param("PROJECT_NAME", "my_project")
min_cells    <- num_param("MIN_CELLS", 3)      # include genes detected in at least this many cells
min_features <- num_param("MIN_FEATURES", 200) # include cells with at least this many genes

if (!nzchar(data_path)) stop("DATA_DIR is required")
if (!file.exists(data_path)) stop("DATA_DIR does not exist: ", data_path)

if (input_type == "mtx") {
  # 10X Cell Ranger MTX output — handles both v2 (genes.tsv) and v3 (features.tsv)
  counts <- Read10X(data.dir = data_path)
  seu <- CreateSeuratObject(counts = counts, project = project_name,
                            min.cells = min_cells, min.features = min_features)

} else if (input_type == "h5") {
  # 10X Cell Ranger HDF5 output
  counts <- Read10X_h5(filename = data_path)
  seu <- CreateSeuratObject(counts = counts, project = project_name,
                            min.cells = min_cells, min.features = min_features)

} else if (input_type == "rds") {
  # Pre-existing Seurat object saved as RDS
  seu <- readRDS(data_path)
  cat("Loaded existing Seurat object from:", data_path, "\n")

} else if (input_type == "sce") {
  # SingleCellExperiment object — requires SeuratWrappers or as.Seurat
  library(SingleCellExperiment)
  sce <- readRDS(data_path)
  seu <- as.Seurat(sce, data = NULL)

} else if (input_type == "matrix") {
  # Tab-delimited expression matrix (rows = genes, columns = cells)
  exp_mat <- read.table(file = data_path, header = TRUE,
                        as.is = TRUE, row.names = 1)
  seu <- CreateSeuratObject(
    counts       = Matrix::Matrix(as.matrix(exp_mat), sparse = TRUE),
    project      = project_name,
    min.cells    = min_cells,
    min.features = min_features
  )
} else {
  stop("input_type must be one of: mtx, h5, rds, sce, matrix")
}

cat("Seurat object created\n")
cat("Genes: ", nrow(seu), "\n")
cat("Cells: ", ncol(seu), "\n")
print(seu)

saveRDS(seu, "02_load_data.rds")
writeLines(c(
  "# Step 02: Load count data",
  "",
  paste("- Input type:", input_type),
  paste("- Genes:", nrow(seu)),
  paste("- Cells:", ncol(seu)),
  paste("- Seed:", seed)
), "02_load_data_report.md")
