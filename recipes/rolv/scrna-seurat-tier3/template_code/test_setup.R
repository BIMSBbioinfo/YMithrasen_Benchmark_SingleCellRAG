# Small synthetic 10x-format dataset (three cell groups) that passes the default QC filters
library(Seurat)
library(Matrix)
set.seed(42)

markers <- c("MS4A1", "GNLY", "CD3E", "CD14", "FCER1A", "FCGR3A", "LYZ", "PPBP", "CD8A")
mt <- paste0("MT-", c("ND1", "ND2", "CO1", "CO2", "ATP6", "CYB"))
named <- unique(c(markers, cc.genes$s.genes, cc.genes$g2m.genes))
genes <- c(named, mt, paste0("GENE", seq_len(2000 - length(named) - length(mt))))
n_genes <- length(genes)
n_cells <- 360
group <- rep(1:3, length.out = n_cells)

base <- rgamma(n_genes, shape = 0.6, rate = 1)
base[genes %in% mt] <- 2
programs <- lapply(1:3, function(g) {
  m <- base
  block <- which(grepl("^GENE", genes))[((g - 1) * 150 + 1):(g * 150)]
  m[block] <- m[block] * 8
  m[match(markers[((g - 1) * 3 + 1):(g * 3)], genes)] <- 15
  m / sum(m)
})

counts <- sapply(seq_len(n_cells), function(i) {
  depth <- round(runif(1, 1800, 2600))
  as.vector(rmultinom(1, depth, programs[[group[i]]]))
})
barcodes <- paste0("CELL", sprintf("%04d", seq_len(n_cells)), "-1")

dir.create("test_data", showWarnings = FALSE)
invisible(writeMM(Matrix(counts, sparse = TRUE), "test_data/matrix.mtx"))
write.table(data.frame(genes, genes, "Gene Expression"), "test_data/features.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
writeLines(barcodes, "test_data/barcodes.tsv")
# Read10X expects gzipped files when features.tsv is used
for (f in c("matrix.mtx", "features.tsv", "barcodes.tsv")) {
  path <- file.path("test_data", f)
  con <- gzfile(paste0(path, ".gz"), "w")
  writeLines(readLines(path), con)
  close(con)
  invisible(file.remove(path))
}

jsonlite::write_json(list(DATA_DIR = "test_data"), "test_input.json", auto_unbox = TRUE)
cat("Wrote synthetic 10x data:", n_genes, "genes x", n_cells, "cells\n")
