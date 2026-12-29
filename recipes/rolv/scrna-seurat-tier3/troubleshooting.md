\# Troubleshooting log



Read this before writing code. Add a row only for a fix you verified.



| Symptom | Root Cause | Policy Checked | Verified Fix |

| --- | --- | --- | --- |
| `test_setup failed (exit 1)` before any step ran | `data_input.test_setup` in workflow.json held a file path, which the runner executed as R code | none (test harness only) | Removed the `test_setup` / `test_setup_language` fields; the runner picks up `template_code/test_setup.R` by convention |
| cell_cycle: `No layer matching pattern 'scale.data' not found. Please run ScaleData and retry` | Diagnostic `RunPCA` on cell cycle genes runs after normalisation, before any `ScaleData` | cell_cycle: normal | `ScaleData` on the cell cycle genes before that `RunPCA`; step 09 rescales, so downstream steps are unchanged. The regression branch also skips `RunPCA` on variable features when none exist yet |
| cell_cycle: `Error in data.use[features, ] : subscript out of bounds` in `RunPCA` | Some `cc.genes` are absent from the data and `RunPCA` indexes them anyway | cell_cycle: normal | Pass only `intersect(c(s_genes, g2m_genes), rownames(seu_filtered))` to `ScaleData` and `RunPCA` |
