---
name: seurat-scrna-analysis
description: Single-cell RNA-seq analysis in R with Seurat v5 (QC, normalisation, variable genes, PCA, clustering, UMAP, doublets, marker genes, annotation). Use when writing R code that analyses scRNA-seq count data with Seurat.
---

# Single-cell RNA-seq analysis with Seurat

Practical guidance for writing correct, runnable Seurat v5 code. Follow it unless the task says otherwise.

## Loading data
- Read the data from the path the task gives. Do not invent files, sample folders, metadata tables or `.rds` objects that the task does not mention.
- For 10X output (`matrix.mtx`, `genes.tsv` or `features.tsv`, `barcodes.tsv`), use `Read10X()`. It handles both file names and makes gene names unique:
  ```r
  library(Seurat)
  counts <- Read10X(data.dir = data_dir)
  seu <- CreateSeuratObject(counts = counts, project = "pbmc", min.cells = 3, min.features = 200)
  ```
- If you load the matrix by hand with `Matrix::readMM()`, wrap gene symbols in `make.unique()` before using them as row names. Duplicated row names are the most common failure here.

## A typical analysis
QC metrics (`PercentageFeatureSet(seu, pattern = "^MT-")` for human, `"^mt-"` for mouse) → filter cells → `NormalizeData` → `FindVariableFeatures` → `ScaleData` → `RunPCA` → `FindNeighbors` → `FindClusters` → `RunUMAP` → doublet detection → `FindAllMarkers` → annotation.
Each step needs the previous one: PCA before `FindNeighbors`, a neighbour graph before `FindClusters`, clusters before marker genes. Cell-cycle scoring works on normalised data, so run it after `NormalizeData`.
Common defaults: 200 to 2500 genes per cell, under 5% mitochondrial reads (raise for stressed tissues), 2000 variable genes, 10 to 20 PCs, resolution 0.5 to 0.8, `set.seed(42)`.

## Seurat v5 pitfalls
- Read data with `GetAssayData(seu, layer = "data")`, not `slot =`, and never write into `seu[["RNA"]]@data` directly.
- Call `JoinLayers()` before steps that need one combined matrix when the assay has several layers.
- Add metadata with `seu$col <- value` or `AddMetaData()`.
- `VariableFeaturePlot()` has no label argument. Label top genes with `LabelPoints(plot = p, points = head(VariableFeatures(seu), 10), repel = TRUE)`.
- `CellCycleScoring()` needs `s.features = cc.genes$s.genes` and `g2m.features = cc.genes$g2m.genes`.

## Packages
- Call `library()` for every package you use directly. Seurat plots are ggplot objects, so `ggtitle()` or `theme()` need `library(ggplot2)`; `%>%` needs `library(dplyr)`.
- Do not install packages in the script. Check optional ones with `requireNamespace(..., quietly = TRUE)` and fall back gracefully.

## Doublets
DoubletFinder 2.x renamed its functions: use `doubletFinder()`, not the old `doubletFinder_v3()`, and run it only after clustering and UMAP. Wrap it in `tryCatch()` and, if it fails, mark all cells as `"Singlet"` so the rest of the script still runs. The output column name encodes the parameters, so find it with `grep("DF.classifications", colnames(seu@meta.data), value = TRUE)` rather than hard-coding it.

## Outputs
Save requested tables as CSV (for markers, keep gene, cluster and log fold-change columns), plots as PNG or PDF, and the final object with `saveRDS()`, all in the working directory.
