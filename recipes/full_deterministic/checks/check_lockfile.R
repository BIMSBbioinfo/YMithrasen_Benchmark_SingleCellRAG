#!/usr/bin/env Rscript
# Exits with status 1 if R or any pinned package differs from environment.lock.json.
#   Rscript recipes/full_deterministic/checks/check_lockfile.R [path/to/environment.lock.json]
args <- commandArgs(trailingOnly = TRUE)
lock_path <- if (length(args)) args[1] else "recipes/full_deterministic/environment.lock.json"
lock <- jsonlite::fromJSON(lock_path)

problems <- character()

r_have <- paste(R.version$major, R.version$minor, sep = ".")
if (r_have != lock$r_version) {
  problems <- c(problems, sprintf("R: installed %s, lock %s", r_have, lock$r_version))
}

for (p in names(lock$packages)) {
  want <- lock$packages[[p]]
  if (!requireNamespace(p, quietly = TRUE)) {
    problems <- c(problems, sprintf("%s: not installed, lock %s", p, want))
    next
  }
  have <- packageVersion(p)
  if (have != package_version(want)) {
    problems <- c(problems, sprintf("%s: installed %s, lock %s", p, have, want))
  }
}

for (p in names(lock$github_refs)) {
  sha <- tryCatch(packageDescription(p)$RemoteSha, error = function(e) NULL)
  if (is.null(sha) || !identical(sha, lock$github_refs[[p]])) {
    problems <- c(problems, sprintf("%s: commit %s, lock %s", p,
      if (is.null(sha)) "unknown" else substr(sha, 1, 7), substr(lock$github_refs[[p]], 1, 7)))
  }
}

if (length(problems)) {
  cat("LOCKFILE MISMATCH\n", paste0("  ", problems, "\n"), sep = "")
  quit(status = 1)
}
cat("Lockfile OK:", length(lock$packages), "packages match\n")