# Step 15: Annotate cell types
# Source: template_code/15_cell_annotation.R of the single-sample Seurat pipeline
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

seu_filtered <- readRDS("14_marker_genes.rds")
pdf("15_cell_annotation_plots.pdf", width = 10, height = 7)

# PARAMETERS
annotation_method <- param("ANNOTATION_METHOD", "manual")  # "manual" or "singler"

# Manual annotation: comma separated labels for clusters 0, 1, 2, ...
manual_labels <- trimws(strsplit(param("MANUAL_LABELS", "Cell type A,Cell type B,Cell type C"), ",")[[1]])

# SingleR automated annotation
singler_species <- param("SINGLER_SPECIES", "human")
singler_ref     <- param("SINGLER_REF", "HPCA")

label_note <- ""
if (annotation_method == "manual") {
  # One label per cluster; clusters without a supplied label are named "Cluster <id>"
  n_clusters <- length(levels(seu_filtered))
  if (length(manual_labels) != n_clusters) {
    label_note <- paste(length(manual_labels), "labels supplied for", n_clusters, "clusters")
    cat(label_note, "\n")
    extra <- seq_len(n_clusters) > length(manual_labels)
    manual_labels <- manual_labels[seq_len(n_clusters)]
    manual_labels[extra] <- paste("Cluster", levels(seu_filtered)[extra])
  }
  names(manual_labels) <- levels(seu_filtered)
  seu_filtered <- RenameIdents(seu_filtered, manual_labels)
  seu_filtered$cell_type <- as.character(Idents(seu_filtered))

  print(DimPlot(seu_filtered, reduction = "umap", label = TRUE, label.size = 4.5) +
    xlab("UMAP 1") + ylab("UMAP 2") +
    ggtitle("UMAP — manual cell type annotation") +
    theme(axis.title       = element_text(size = 18),
          legend.text      = element_text(size = 18)) +
    guides(colour = guide_legend(override.aes = list(size = 10))))

} else if (annotation_method == "singler") {
  library(SingleR)
  library(celldex)

  if (singler_ref == "HPCA") {
    ref <- HumanPrimaryCellAtlasData()
  } else if (singler_ref == "BlueprintEncode") {
    ref <- BlueprintEncodeData()
  } else if (singler_ref == "ImmGen") {
    ref <- ImmGenData()
  } else if (singler_ref == "MouseRNAseqData") {
    ref <- MouseRNAseqData()
  } else {
    stop("singler_ref not recognised. Use: HPCA, BlueprintEncode, ImmGen, MouseRNAseqData")
  }

  # Join layers if using Seurat v5
  if (inherits(seu_filtered[["RNA"]], "Assay5")) {
    seu_filtered[["RNA"]] <- JoinLayers(seu_filtered[["RNA"]])
  }

  DefaultAssay(seu_filtered) <- "RNA"
  rna_matrix <- GetAssayData(seu_filtered, layer = "data")

  singler_results <- SingleR(
    test   = rna_matrix,
    ref    = ref,
    labels = ref$label.main
  )

  seu_filtered <- AddMetaData(seu_filtered,
                              metadata = singler_results$labels,
                              col.name = "SingleR_Labels")
  seu_filtered$cell_type <- seu_filtered$SingleR_Labels

  print(DimPlot(seu_filtered, reduction = "umap", group.by = "SingleR_Labels",
          label = TRUE) +
    ggtitle("UMAP — SingleR cell type annotation"))

} else {
  stop("annotation_method must be 'manual' or 'singler'")
}

write.csv(data.frame(cell = colnames(seu_filtered), cell_type = seu_filtered$cell_type),
          "cell_annotations.csv", row.names = FALSE)

invisible(dev.off())

saveRDS(seu_filtered, "15_cell_annotation.rds")
writeLines(c(
  "# Step 15: Annotate cell types",
  "",
  paste("- Method:", annotation_method),
  if (nzchar(label_note)) paste("- WARNING:", label_note),
  paste("- Cell types:", paste(names(table(seu_filtered$cell_type)), as.vector(table(seu_filtered$cell_type)), sep = "=", collapse = ", ")),
  paste("- Seed:", seed)
), "15_cell_annotation_report.md")
