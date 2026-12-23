# Loaded by the benchmark harness through R_PROFILE_USER before each generated script.
# It defines nothing the script can see except a hidden .Last function. When the script
# finishes without error, .Last saves cluster labels, metadata, variable genes and
# embeddings of every Seurat object left in the session to BENCH_EXPORT_DIR.
# That folder is outside the work folder, so the grader never sees these files.
# These exports feed the cross-attempt metrics (ARI, cluster counts, HVG overlap, hashes).
local({
  out_dir <- Sys.getenv("BENCH_EXPORT_DIR")
  if (!nzchar(out_dir)) return(invisible())
  export_all <- function() {
    env  <- globalenv()
    objs <- Filter(function(nm) inherits(get(nm, envir = env), "Seurat"), ls(env))
    if (length(objs) == 0) return(invisible())
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    for (nm in objs) {
      o <- get(nm, envir = env)
      safe <- gsub("[^A-Za-z0-9_.-]", "_", nm)
      try({
        md <- o@meta.data
        utils::write.csv(data.frame(cell = rownames(md), md, check.names = FALSE),
                         file.path(out_dir, paste0(safe, "_metadata.csv")), row.names = FALSE)
      }, silent = TRUE)
      try({
        hvg <- SeuratObject::VariableFeatures(o)
        if (length(hvg) > 0) writeLines(hvg, file.path(out_dir, paste0(safe, "_hvg.txt")))
      }, silent = TRUE)
      for (red in intersect(c("pca", "umap"), names(o@reductions))) {
        try({
          emb <- SeuratObject::Embeddings(o, red)
          if (red == "pca") emb <- emb[, seq_len(min(10, ncol(emb))), drop = FALSE]
          utils::write.csv(data.frame(cell = rownames(emb), emb, check.names = FALSE),
                           file.path(out_dir, paste0(safe, "_", red, ".csv")), row.names = FALSE)
        }, silent = TRUE)
      }
    }
    writeLines(objs, file.path(out_dir, "objects.txt"))
  }
  assign(".Last", function() try(export_all(), silent = TRUE), envir = globalenv())
})
