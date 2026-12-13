# Only fictional identifiers are used. No participant resources are needed.
source("verification/linked_preflight.R")
main <- function() {
  root <- tempfile("synthetic-review-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  blocks <- c("exposure", "retina", "organ")
  valid <- data.frame(block = blocks, cohort = "test", linkage_reference = "fake",
                      authorization_reference = "synthetic", id_basis = "cohort_assigned_id",
                      path = file.path(root, paste0(blocks, ".tsv")), stringsAsFactors = FALSE)
  stopifnot(validate_manifest(valid))
  rejects <- function(x) inherits(try(validate_manifest(x), silent = TRUE), "try-error")
  for (field in names(valid)) {
    for (value in c(NA_character_, "", " ", "NA", " padded")) {
      bad <- valid
      bad[[field]][1] <- value
      stopifnot(rejects(bad))
    }
    stopifnot(rejects(valid[setdiff(names(valid), field)]))
  }
  for (field in c("block", "cohort", "linkage_reference", "id_basis")) {
    bad <- valid
    bad[[field]][2] <- "row_order"
    stopifnot(rejects(bad))
  }
  for (file in valid$path) writeLines(c("participant_id", "synthetic_1"), file)
  manifest <- file.path(root, "synthetic.tsv")
  out <- file.path(root, "output")
  bad <- valid
  bad$authorization_reference <- NA_character_
  write.table(bad, manifest, row.names = FALSE, sep = "\t")
  stopifnot(inherits(try(run_review(c(root, out, manifest)), silent = TRUE), "try-error"),
            !file.exists(out))
  write.table(valid, manifest, row.names = FALSE, sep = "\t")
  run_review(c(root, out, manifest))
  report <- read.delim(file.path(out, "03_linked_status.tsv"))
  stopifnot(nrow(report) == 3L, all(report$status == "ids_pass_model_review_pending"),
            all(report$common == 1L))
  message("Synthetic preflight checks passed. A complete form only reaches pending review.")
}
main()

