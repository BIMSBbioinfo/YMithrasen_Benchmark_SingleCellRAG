# Step 05: Detect and remove doublets
# Source: template_code/05_doublets.R of the single-sample Seurat pipeline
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

seu_filtered <- readRDS("11_umap.rds")
pdf("05_doublets_plots.pdf", width = 10, height = 7)

# PARAMETERS
n_pcs        <- num_param("DOUBLET_N_PCS", 10)
doublet_rate <- num_param("DOUBLET_RATE", 0.07)
pK_fixed     <- num_param("PK_FIXED", 0.01)
run_pk_sweep <- flag_param("RUN_PK_SWEEP", "FALSE")
share_trigger <- num_param("DOUBLET_SHARE_TRIGGER", 0.10)  # pipeline branch after doublets

# DO NOT call doubletFinder() directly.
# ALWAYS use run_doubletfinder_safe() defined below.
run_doubletfinder_safe <- function(seu, n_pcs = 10, doublet_rate = 0.07,
                                   pK = 0.01, run_pk_sweep = FALSE) {
  if (!requireNamespace("DoubletFinder", quietly = TRUE)) {
    message("DoubletFinder not installed. Marking all cells as Singlet.")
    seu$doublet_status <- "Singlet"
    return(seu)
  }

  if (!"seurat_clusters" %in% colnames(seu@meta.data)) {
    message("No seurat_clusters found. Marking all cells as Singlet.")
    seu$doublet_status <- "Singlet"
    return(seu)
  }

  # Optional pK sweep — only when run_pk_sweep = TRUE
  if (isTRUE(run_pk_sweep)) {
    sweep.res   <- DoubletFinder::paramSweep(seu, PCs = 1:n_pcs, sct = FALSE)
    sweep.stats <- DoubletFinder::summarizeSweep(sweep.res, GT = FALSE)
    bcmvn       <- DoubletFinder::find.pK(sweep.stats)
    # CRITICAL: extract a single numeric scalar from the data frame
    # Never pass bcmvn or bcmvn$pK directly to doubletFinder — it will crash
    pK <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))
    message("Optimal pK: ", pK)
  }
  # If run_pk_sweep = FALSE, use the pK value passed as argument (default 0.01)

  annotations    <- as.character(seu@meta.data$seurat_clusters)
  homotypic_prop <- tryCatch(
    DoubletFinder::modelHomotypic(annotations),
    error = function(e) { message("modelHomotypic failed: ", e$message); 0 }
  )

  n_exp     <- round(doublet_rate * ncol(seu))
  n_exp_adj <- round(n_exp * (1 - homotypic_prop))
  message("Expected doublets (raw):      ", n_exp)
  message("Expected doublets (adjusted): ", n_exp_adj)

  seu_df <- tryCatch(
    DoubletFinder::doubletFinder(
      seu,
      PCs        = 1:n_pcs,
      pN         = 0.25,
      pK         = as.numeric(pK),   # must be a single numeric scalar
      nExp       = n_exp_adj,
      reuse.pANN = NULL,
      sct        = FALSE
    ),
    error = function(e) {
      message("doubletFinder() failed: ", e$message)
      message("Fallback: marking all cells as Singlet.")
      seu$doublet_status <- "Singlet"
      return(seu)
    }
  )

  # Dynamic column detection — never hardcode the column name
  df_col <- grep("DF.classifications", colnames(seu_df@meta.data), value = TRUE)
  df_col <- if (length(df_col) > 0) df_col[1] else NA

  if (is.na(df_col)) {
    message("No DF.classifications column found. Using fallback.")
    seu_df$doublet_status <- "Singlet"
  } else {
    seu_df$doublet_status <- as.character(seu_df@meta.data[[df_col]])
    print(table(seu_df$doublet_status))
  }

  return(seu_df)
}

seu_df <- run_doubletfinder_safe(
  seu          = seu_filtered,
  n_pcs        = n_pcs,
  doublet_rate = doublet_rate,
  pK           = pK_fixed,
  run_pk_sweep = run_pk_sweep
)

if ("umap" %in% names(seu_df@reductions)) {
  print(DimPlot(seu_df, reduction = "umap", group.by = "doublet_status") +
          ggtitle("Doublet status"))
}

seu_singlets <- subset(
  seu_df,
  cells = colnames(seu_df)[seu_df$doublet_status == "Singlet"]
)
cat("Singlets retained:", ncol(seu_singlets), "\n")
cat("Doublets removed: ", ncol(seu_df) - ncol(seu_singlets), "\n")

# DoubletFinder was run only if it added a classification column
df_ran <- any(grepl("DF.classifications", colnames(seu_df@meta.data)))
doublet_share <- 1 - ncol(seu_singlets) / ncol(seu_df)

# Pipeline branch: more than 10% doublets -> keep singlets, re-run normalise to clustering
rerun <- doublet_share > share_trigger
if (rerun) {
  cat("Doublet share above", share_trigger, "- re-running normalise to clustering on singlets\n")
  norm_method <- param("NORM_METHOD", "lognorm")
  if (norm_method == "sctransform") {
    seu_singlets <- SCTransform(seu_singlets, verbose = FALSE)
  } else {
    seu_singlets <- NormalizeData(seu_singlets, normalization.method = "LogNormalize",
                                  scale.factor = num_param("SCALE_FACTOR", 10000))
  }
  cc_source <- param("CC_GENE_SOURCE", "seurat")
  s_genes   <- if (cc_source == "seurat") cc.genes$s.genes else readLines(param("S_GENES_PATH", ""))
  g2m_genes <- if (cc_source == "seurat") cc.genes$g2m.genes else readLines(param("G2M_GENES_PATH", ""))
  seu_singlets <- CellCycleScoring(seu_singlets, s.features = s_genes,
                                   g2m.features = g2m_genes, set.ident = TRUE)
  if (norm_method != "sctransform") {
    seu_singlets <- FindVariableFeatures(seu_singlets,
                                         selection.method = param("SELECTION_METHOD", "vst"),
                                         nfeatures = num_param("N_VARIABLE", 2000))
    vars_arg <- param("VARS_TO_REGRESS", "")
    features_to_scale <- if (flag_param("SCALE_ALL_GENES", "FALSE")) rownames(seu_singlets) else VariableFeatures(seu_singlets)
    seu_singlets <- ScaleData(seu_singlets, features = features_to_scale,
                              vars.to.regress = if (nzchar(vars_arg)) trimws(strsplit(vars_arg, ",")[[1]]) else NULL)
  }
  seu_singlets <- RunPCA(seu_singlets, features = VariableFeatures(seu_singlets),
                         npcs = num_param("N_PCS_COMPUTE", 50), verbose = FALSE)
  seu_singlets <- FindNeighbors(seu_singlets, dims = 1:num_param("N_PCS", 20),
                                reduction = param("REDUCTION", "pca"), verbose = FALSE)
  seu_singlets <- FindClusters(seu_singlets, resolution = num_param("RESOLUTION", 0.5),
                               algorithm = num_param("ALGORITHM", 1), verbose = FALSE)
}

saveRDS(seu_df,       "seurat_doublet_annotated.rds")
saveRDS(seu_singlets, "seurat_singlets.rds")
saveRDS(seu_singlets, "05_doublets.rds")
write.csv(
  data.frame(cell = colnames(seu_df), doublet_status = seu_df$doublet_status),
  "doublet_calls.csv", row.names = FALSE
)

invisible(dev.off())
writeLines(c(
  "# Step 05: Detect and remove doublets",
  "",
  paste("- DoubletFinder ran:", if (df_ran) "yes" else "NO - fallback used, all cells marked Singlet"),
  paste("- Singlets retained:", ncol(seu_singlets)),
  paste("- Doublets removed:", ncol(seu_df) - ncol(seu_singlets)),
  paste("- Re-ran normalise to clustering:", rerun),
  paste("- Seed:", seed)
), "05_doublets_report.md")
