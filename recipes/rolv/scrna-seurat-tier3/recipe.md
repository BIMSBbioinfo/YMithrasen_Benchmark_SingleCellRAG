---
id: scrna-seurat-tier3
name: Single-sample scRNA-seq with Seurat (benchmark Tier 3)
version: 1
type: user
---

# Single-sample scRNA-seq with Seurat (benchmark Tier 3)

## What this recipe does
Runs the single-sample Seurat v5 pipeline on a 10x filtered matrix: QC, filtering, normalisation, cell cycle scoring,
feature selection, scaling, PCA, neighbour graph, clustering, UMAP, DoubletFinder doublet removal, marker genes and
cell type annotation. It reproduces the existing full_deterministic pipeline; multi-sample steps are not included.

## Steps
In the order of dag.json. File numbers are the original script numbers, so they are not sequential.

1. **Set seed and session info** (`template_code/01_reproducibility.R`), policy `do_not_touch`: Fixed seed 42 makes every attempt comparable; changing it breaks ARI and hash comparisons.
2. **Load count data** (`template_code/02_load_data.R`), policy `normal`: Input/path problems are the most common failure; free to fix.
3. **Compute QC metrics** (`template_code/03_qc_metrics.R`), policy `normal`: Only adds QC columns; safe to adapt (e.g. mt pattern).
4. **Filter low-quality cells** (`template_code/04_filter_cells.R`), policy `normal`: Thresholds are dataset dependent; adjust and report cells kept.
5. **Normalise counts** (`template_code/07_normalise.R`), policy `core`: Every downstream step depends on the data layer; change only after upstream contracts are confirmed.
6. **Cell cycle scoring** (`template_code/06_cell_cycle.R`), policy `normal`: Optional scoring; needs normalised data.
7. **Select highly variable genes** (`template_code/08_variable_genes.R`), policy `core`: HVG choice drives PCA and clustering.
8. **Scale data** (`template_code/09_scale_data.R`), policy `core`: Scaling feeds PCA directly.
9. **PCA** (`template_code/10_pca.R`), policy `core`: PCA dimensions drive neighbours, clusters and UMAP.
10. **Build neighbour graph** (`template_code/12_neighbours.R`), policy `core`: The SNN graph defines clustering.
11. **Cluster cells** (`template_code/13_clustering.R`), policy `core`: Louvain labels drive markers, annotation and ARI; change only after the neighbour graph is verified.
12. **UMAP embedding** (`template_code/11_umap.R`), policy `normal`: Visual embedding only; does not change clusters.
13. **Detect and remove doublets** (`template_code/05_doublets.R`), policy `normal`: Uses the run_doubletfinder_safe() fallback; never call doubletFinder() directly.
14. **Find marker genes** (`template_code/14_marker_genes.R`), policy `normal`: Reads clusters, does not change them.
15. **Annotate cell types** (`template_code/15_cell_annotation.R`), policy `normal`: Adds labels on top of clusters.

Each step reads `input.json`, loads the previous step's `.rds`, and writes `<step>.rds` and `<step>_report.md`.
Steps with plots also write `<step>_plots.pdf`.

## Branches
- After QC: if median `percent.mt` > 10, the filter step raises `MAX_MT` to 15 (the low end of the 15-25 range) and reports cells kept.
- After doublets: if the doublet share is > 0.10, the doublet step re-runs normalise to clustering on the singlets.
  UMAP is not recomputed, matching the stated branch.

## Parameters
`N_PCS` (20, neighbours and UMAP) and `DOUBLET_N_PCS` (10, DoubletFinder) differ, as they do in the source scripts.

| Parameter | Default | Description |
|---|---|---|
| `DATA_DIR` | `(empty)` | 10x filtered feature-barcode matrix folder (matrix.mtx, barcodes.tsv, genes.tsv or features.tsv; gzipped accepted) |
| `SEED` | `42` | Random seed set at the top of every step. Do not change for benchmark runs |
| `INPUT_TYPE` | `mtx` | mtx, h5, rds, sce or matrix; for non-mtx types DATA_DIR is the file path |
| `PROJECT_NAME` | `my_project` | Seurat project label |
| `MIN_CELLS` | `3` | Keep genes detected in at least this many cells |
| `MIN_FEATURES` | `200` | Keep cells with at least this many genes at object creation |
| `MT_PATTERN` | `^MT-` | Mitochondrial gene pattern (^MT- human, ^mt- mouse) |
| `RIBO_PATTERN` | `^RP[SL]` | Ribosomal gene pattern |
| `COMPUTE_RIBO` | `FALSE` | Also compute percent.ribo |
| `MIN_FEAT` | `200` | QC filter: minimum genes per cell (exclusive) |
| `MAX_FEAT` | `2500` | QC filter: maximum genes per cell (exclusive) |
| `MIN_COUNTS` | `800` | QC filter: minimum UMI counts per cell, 0 to skip |
| `MAX_COUNTS` | `Inf` | QC filter: maximum UMI counts per cell, Inf to skip |
| `MAX_MT` | `5` | QC filter: maximum mitochondrial percentage |
| `MEDIAN_MT_TRIGGER` | `10` | If median percent.mt exceeds this, MAX_MT is raised to MAX_MT_RAISED |
| `MAX_MT_RAISED` | `15` | Cutoff used by the high-mitochondrial branch (pipeline range 15-25) |
| `FILTER_METHOD` | `multiplets` | none, or multiplets to drop pre-annotated multiplets if the column exists |
| `MULTIPLET_COL` | `multiplets` | Metadata column with pre-annotated multiplet labels |
| `SINGLET_LABEL` | `singlet` | Value in MULTIPLET_COL marking a singlet |
| `NORM_METHOD` | `lognorm` | lognorm or sctransform |
| `SCALE_FACTOR` | `10000` | LogNormalize scale factor |
| `REGRESS_CELL_CYCLE` | `FALSE` | Regress out S and G2M scores in the cell cycle step |
| `CC_GENE_SOURCE` | `seurat` | seurat for built-in cc.genes, any other value to read the gene files |
| `S_GENES_PATH` | `(empty)` | S phase gene list file, only if CC_GENE_SOURCE is not seurat |
| `G2M_GENES_PATH` | `(empty)` | G2M phase gene list file, only if CC_GENE_SOURCE is not seurat |
| `N_VARIABLE` | `2000` | Number of highly variable features |
| `SELECTION_METHOD` | `vst` | FindVariableFeatures selection method |
| `SCALE_ALL_GENES` | `FALSE` | Scale all genes instead of variable features only |
| `VARS_TO_REGRESS` | `(empty)` | Comma separated covariates to regress in ScaleData; empty for none |
| `N_PCS_COMPUTE` | `50` | Number of principal components to compute |
| `N_PCS_PRINT` | `5` | Number of PCs whose loadings are printed |
| `N_FEATURES_PRINT` | `5` | Top features printed per PC |
| `N_PCS` | `20` | PCs (dims 1:N_PCS) for FindNeighbors and RunUMAP |
| `REDUCTION` | `pca` | Reduction used by FindNeighbors and RunUMAP |
| `RESOLUTION` | `0.5` | FindClusters resolution |
| `ALGORITHM` | `1` | FindClusters algorithm, 1 is Louvain |
| `DOUBLET_N_PCS` | `10` | PCs (dims 1:DOUBLET_N_PCS) for DoubletFinder |
| `DOUBLET_RATE` | `0.07` | Expected doublet proportion |
| `PK_FIXED` | `0.01` | DoubletFinder pK when no sweep is run |
| `RUN_PK_SWEEP` | `FALSE` | Run the full DoubletFinder pK sweep |
| `DOUBLET_SHARE_TRIGGER` | `0.10` | If the doublet share exceeds this, normalise to clustering is re-run on singlets |
| `TEST_METHOD` | `wilcox` | Differential expression test for markers |
| `LOGFC_THRESHOLD` | `0.25` | Minimum log2 fold change for markers |
| `MIN_PCT` | `0.25` | Minimum fraction of cells expressing a marker |
| `ONLY_POSITIVE` | `TRUE` | Report only upregulated markers |
| `TOP_N_HEATMAP` | `10` | Top markers per cluster shown in the heatmap |
| `OUTPUT_FILE` | `all_cluster_markers.csv` | Marker table file name |
| `CLUSTER_IDENT_1` | `(empty)` | Optional cluster for a specific comparison |
| `CLUSTER_IDENT_2` | `(empty)` | Optional comma separated clusters to compare against |
| `FEATURE_GENES` | `MS4A1,GNLY,CD3E,CD14,FCER1A,FCGR3A,LYZ,PPBP,CD8A` | Comma separated genes to visualise |
| `ANNOTATION_METHOD` | `manual` | manual or singler (singler needs SingleR and celldex installed) |
| `MANUAL_LABELS` | `Cell type A,Cell type B,Cell type C` | Comma separated cell type labels in cluster order |
| `SINGLER_SPECIES` | `human` | human or mouse |
| `SINGLER_REF` | `HPCA` | HPCA, BlueprintEncode, ImmGen or MouseRNAseqData |

## Outputs
- QC, PCA, UMAP, doublet, marker and annotation plots (PDF)
- One Seurat object (`.rds`) per step; `seurat_doublet_annotated.rds`, `seurat_singlets.rds`
- `doublet_calls.csv`, `all_cluster_markers.csv`, `cell_annotations.csv`
- One `*_report.md` per step

Check `05_doublets_report.md`: it says whether DoubletFinder ran or the all-Singlet fallback was used.

## Differences from the source scripts
- Parameters come from `input.json`; objects are passed between steps as `.rds` files.
- `set.seed` is called at the top of every step, because each step is a separate R process.
- `library(ggplot2)` is loaded in clustering, UMAP and annotation, which call ggplot2 functions.
- Plots are written to PDF files.
- Clustering draws its UMAP plot only if an embedding exists (UMAP is computed in the following step).
- Variable genes and scaling are skipped when `NORM_METHOD` is `sctransform`.
- Manual annotation accepts any number of clusters: missing labels become `Cluster <id>`. A `cell_type` column is added.
- Marker genes and annotation run on the doublet-removed object.
- Cell cycle: the cell cycle genes present in the data are scaled before the diagnostic PCA, which otherwise fails.
  With `REGRESS_CELL_CYCLE=TRUE`, step 09 rescales without the S/G2M covariates, so also set `VARS_TO_REGRESS=S.Score,G2M.Score`.
- The two branches above are implemented in code.

## Pinned environment
From `environment.lock.json`. `env/r-packages.txt` pins R only, so check installed package versions before benchmarking.

| Component | Version |
|---|---|
| R | 4.5.1 |
| Seurat | 5.5.0 |
| SeuratObject | 5.4.0 |
| DoubletFinder | 2.0.6 (commit `1b244d8f0d54b4b1cb4365639931bbb16f01e1cd`) |
| scDblFinder | 1.22.0 |
| SingleCellExperiment | 1.30.1 |
| Matrix | 1.7-4 |
| dplyr | 1.2.1 |
| ggplot2 | 4.0.3 |
| patchwork | 1.3.2 |

### Versions Rolv actually installed (test run, 2026-12-28)
The unpinned names resolve to newer builds than the lockfile for some packages: Seurat 5.5.1, scDblFinder 1.26.9,
SingleCellExperiment 1.34.0, Matrix 1.7-6, ggplot2 4.0.5. R 4.5.1, SeuratObject 5.4.0, DoubletFinder 2.0.6 (same commit),
dplyr 1.2.1 and patchwork 1.3.2 match. `checks/check_lockfile.R` from the source pipeline would therefore fail on this environment.

`jsonlite` is also listed, to read `input.json`. SingleR and celldex are needed only for `ANNOTATION_METHOD=singler` and are not in the lockfile.
