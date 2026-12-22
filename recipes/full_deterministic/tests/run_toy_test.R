#!/usr/bin/env Rscript
# 200 cells x 500 genes from PBMC 3k. Exits non-zero if any assert fails.
#   Rscript recipes/full_deterministic/tests/run_toy_test.R [data_dir]
suppressPackageStartupMessages(library(Seurat))
set.seed(42)
args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args)) args[1] else "data/pbmc3k/filtered_gene_bc_matrices/hg19"

t0 <- Sys.time()
counts    <- Read10X(data.dir = data_dir)
top_genes <- names(sort(Matrix::rowSums(counts), decreasing = TRUE))[1:500]
cells     <- sample(colnames(counts), 200)
toy <- CreateSeuratObject(counts = counts[top_genes, cells], project = "toy")

toy <- NormalizeData(toy, verbose = FALSE)
toy <- FindVariableFeatures(toy, nfeatures = 200, verbose = FALSE)
toy <- ScaleData(toy, verbose = FALSE)
toy <- RunPCA(toy, npcs = 10, verbose = FALSE)
toy <- FindNeighbors(toy, dims = 1:10, verbose = FALSE)
toy <- FindClusters(toy, resolution = 0.8, verbose = FALSE)
toy <- RunUMAP(toy, dims = 1:10, n.neighbors = 15, verbose = FALSE)

stopifnot(
  "RNA counts are empty"          = sum(LayerData(toy, assay = "RNA", layer = "counts")) > 0,
  "no log-normalised data layer"  = "data" %in% Layers(toy[["RNA"]]),
  "no PCA reduction"              = "pca"  %in% Reductions(toy),
  "no UMAP reduction"             = "umap" %in% Reductions(toy),
  "seurat_clusters is not factor" = is.factor(toy$seurat_clusters),
  "only one cluster"              = nlevels(toy$seurat_clusters) > 1
)
cat(sprintf("Toy test PASSED in %.1f s (%d clusters)\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs")),
            nlevels(toy$seurat_clusters)))