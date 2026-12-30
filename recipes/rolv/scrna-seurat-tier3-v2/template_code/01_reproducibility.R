# Step 01: Set seed and session info
# Source: template_code/01_reproducibility.R of the single-sample Seurat pipeline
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

# Record session information for reproducibility
info <- sessionInfo()
print(info)
saveRDS(list(seed = seed, session_info = info), "01_reproducibility.rds")
writeLines(c(
  "# Step 01: Set seed and session info",
  "",
  paste("- R:", R.version.string),
  paste("- Seurat:", as.character(packageVersion("Seurat"))),
  paste("- Seed:", seed)
), "01_reproducibility_report.md")
