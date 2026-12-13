# Safe entry point for the optional linkage review. Run from the repository root.
# This checks metadata only. It cannot establish permission or linkage validity.
# The original summary analyses do not use a linkage manifest.
validate_manifest <- function(manifest) {
  required <- c("block", "cohort", "linkage_reference", "authorization_reference",
                "id_basis", "path")
  if (anyDuplicated(names(manifest)) || !all(required %in% names(manifest))) {
    stop("Missing or duplicate manifest columns.")
  }
  # nzchar(NA_character_) alone is true in base R. Reject missing values first,
  # then reject padded or empty fields before any participant file is opened.
  for (field in required) {
    x <- manifest[[field]]
    if (!is.character(x) || anyNA(x) || any(trimws(x) != x) ||
        any(!nzchar(x)) || any(toupper(x) %in% c("NA", "N/A", "NULL"))) {
      stop("Incomplete or invalid field: ", field)
    }
  }
  if (nrow(manifest) != 3L ||
      !setequal(manifest$block, c("exposure", "retina", "organ")) ||
      length(unique(manifest$cohort)) != 1L ||
      length(unique(manifest$linkage_reference)) != 1L ||
      !all(manifest$id_basis %in% c("cohort_assigned_id", "approved_crosswalk"))) {
    stop("Inconsistent blocks, study, linkage reference or identifier basis.")
  }
  invisible(TRUE)
}

run_review <- function(args) {
  if (length(args) != 3L) {
    stop("Usage: Rscript verification/linked_preflight.R REFERENCE NEW_OUTPUT MANIFEST")
  }
  # Read as text so a missing field cannot be coerced to a usable identifier.
  manifest <- read.delim(args[3], colClasses = "character", check.names = FALSE,
                         na.strings = c("NA", ""), fill = FALSE)
  validate_manifest(manifest)
  if (file.exists(args[2])) stop("Choose a new output directory.")
  # Pass a private snapshot of the checked metadata to the archived ID checks.
  # Do not print IDs, write a crosswalk or fit a participant-level model.
  snapshot <- tempfile(fileext = ".tsv")
  on.exit(unlink(snapshot), add = TRUE)
  write.table(manifest, snapshot, sep = "\t", row.names = FALSE, quote = TRUE,
              qmethod = "double")
  exe <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  status <- system2(exe, c("--vanilla", "outputs/run_pilot.R", "linked",
                           shQuote(args[1]), shQuote(args[2]), shQuote(snapshot)))
  if (status != 0L) stop("Archived ID review did not complete.")
}

if (sys.nframe() == 0L) run_review(commandArgs(trailingOnly = TRUE))

