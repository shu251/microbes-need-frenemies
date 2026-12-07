# data.R -- sample ids, the handoff table, and the shared paired table.
# Replaces: resolve_sample_unit.R, bin_vent.R, load_long_annot.R,
#           prep_paired.R, load_paired.R (overhaul 2026-12).

#' Value from `params` (config/params.yml), or a fallback when params is not loaded
#'
#' Lets the helpers take their defaults from params.yml, so a threshold is set
#' in one place. The fallback is only used when a helper is sourced on its own
#' (e.g. in tests).
param_or <- function(name, default) {
  p <- get0("params", envir = globalenv(), ifnotfound = NULL)
  if (!is.null(p[[name]])) p[[name]] else default
}


#' Three-level habitat from the site token: Vent, Plume or Background
#'
#' The site token is the last "_" part of the unit label
#' ("Von Damm_Non-vent_Plume" -> "Plume"). BSW and Background are background
#' water; any vent site is Vent. Vent-influenced = `params$vent_influenced`
#' (Vent + Plume), everywhere in the analysis.
#' @param label Unit label (raw_label) or site token.
#' @param vent_bin "Vent" / "Non-vent", aligned to `label`.
#' @return Factor with levels Vent, Plume, Background.
habitat3 <- function(label, vent_bin) {
  token <- stringr::str_extract(label, "[^_]+$")
  factor(dplyr::case_when(vent_bin == "Vent" ~ "Vent",
                          token == "Plume"   ~ "Plume",
                          TRUE               ~ "Background"),
         levels = c("Vent", "Plume", "Background"))
}


#' Replicate-aware sample metadata
#'
#' Ravelin2, Lotsoshrimp and Gorda Plume are true biological replicates (two
#' libraries each). Both ids are kept so each analysis can choose:
#' `sample_id` (one per library; PERMANOVA, PERMDISP) or `sample_unit` (one per
#' site; presence/absence and anything averaged over replicates).
#'
#' @param meta config/sample_metadata.csv (`field`, `habitat` = Vent / Non-vent, `site`).
#' @return `meta` plus `site`, `sample_unit`, `n_reps`, `sample_id`,
#'   `vent_bin` (Vent / Non-vent) and `habitat3` (Vent / Plume / Background).
resolve_sample_unit <- function(meta) {
  stopifnot(all(c("field", "habitat", "site") %in% names(meta)))
  unit <- paste(gsub("\\s+", "", meta$field), meta$site, sep = "|")
  n    <- stats::ave(seq_along(unit), unit, FUN = length)
  rep  <- stats::ave(seq_along(unit), unit, FUN = seq_along)
  meta$sample_unit <- unit
  meta$n_reps      <- n
  meta$sample_id   <- paste0(unit, ifelse(n > 1, paste0("_r", rep), ""))
  meta$vent_bin    <- factor(ifelse(meta$habitat == "Vent", "Vent", "Non-vent"),
                             levels = c("Non-vent", "Vent"))
  meta$habitat3    <- habitat3(meta$site, meta$vent_bin)
  if (anyDuplicated(meta$sample_id)) stop("sample_id not unique; check the site column.", call. = FALSE)
  meta
}


HANDOFF_PATH <- "data/processed/long_frenemies_annot_tax.RData"
PAIRED_PATH  <- "data/processed/paired_L4.RData"

#' Load 02's handoff table and add the replicate-aware ids
#'
#' Ids come from the table's own library key (LIBRARY_NUM + SAMPLEID), not a
#' join to sample_meta on raw_label: replicates share a raw_label, so that join
#' would duplicate every transcript in Ravelin2, Lotsoshrimp and Gorda Plume.
#'
#' @param path RData holding `long_frenemies_annot_tax`.
#' @param long Optional, an already-loaded table (skips the ~420 MB read).
#' @return The table plus `sample_unit` (= raw_label), `sample_id`, `n_reps`,
#'   `field`, `vent_bin` and `habitat3`.
load_long_annot <- function(path = HANDOFF_PATH, long = NULL) {
  if (is.null(long)) {
    if (!file.exists(path)) stop("Handoff RData not found at '", path,
                                 "'. Render 02 first.", call. = FALSE)
    e <- new.env(parent = emptyenv())
    load(path, envir = e)
    long <- e$long_frenemies_annot_tax
  }
  need <- c("raw_label", "VENT_FIELD", "VENT_BIN", "LIBRARY_NUM", "SAMPLEID", "ko_id", "scaledTPM")
  miss <- setdiff(need, names(long))
  if (length(miss)) stop("Handoff table is missing: ", paste(miss, collapse = ", "), call. = FALSE)

  long |>
    dplyr::mutate(sample_unit = raw_label,
                  sample_id   = paste(raw_label, LIBRARY_NUM, SAMPLEID, sep = "|"),
                  field       = VENT_FIELD,
                  vent_bin    = VENT_BIN,
                  habitat3    = habitat3(raw_label, VENT_BIN)) |>
    dplyr::mutate(n_reps = dplyr::n_distinct(sample_id), .by = sample_unit)
}


#' Shared data set for 02-08
#'
#' One rule, so the Methods describe one data set:
#'   1. fields in `fields` only;
#'   2. lineage resolved past "Eukaryota"; Opisthokonta dropped except
#'      choanoflagellates (matched on the full lineage);
#'   3. at least one KO;
#'   4. NEW (2026-12): each transcript must reach `transcript_min_tpm`
#'      scaledTPM in a library to count in that library. Applied per transcript
#'      per library, BEFORE the multi-KO split, so a transcript is kept or
#'      dropped as a whole;
#'   5. multi-KO transcripts split with scaledTPM divided equally;
#'   6. curated taxonomy added (add_curated_taxonomy()); `taxon` = curated
#'      lineage at `depth`.
#'
#' @param long Output of load_long_annot().
#' @param fields,depth,transcript_min_tpm Default to params.yml. `depth = NULL`
#'   skips the `taxon` column (02's grain ladder).
#' @param drop_lineage_pattern,keep_lineage_pattern Regexes on full_classification.
#' @return One row per transcript x KO x library.
prep_paired <- function(long,
                        fields = param_or("fields", c("Gorda Ridge", "Von Damm", "Piccard")),
                        depth = param_or("depth", 4L),
                        transcript_min_tpm = param_or("transcript_min_tpm", 5),
                        drop_lineage_pattern = "Opisthokonta",
                        keep_lineage_pattern = "Choanoflagell") {
  lin_ok <- long |>
    dplyr::distinct(full_classification) |>
    dplyr::filter(!is.na(full_classification)) |>
    dplyr::mutate(.l2 = lineage_depth(full_classification, 2L)) |>
    dplyr::filter(!is.na(.l2), .l2 != "Eukaryota",
                  !grepl(drop_lineage_pattern, full_classification) |
                    grepl(keep_lineage_pattern, full_classification)) |>
    dplyr::pull(full_classification)

  out <- long |>
    dplyr::filter(field %in% fields,
                  full_classification %in% lin_ok,
                  !is.na(ko_id), !ko_id %in% c("", "-"),
                  scaledTPM >= transcript_min_tpm) |>
    dplyr::mutate(.tx = dplyr::row_number()) |>
    tidyr::separate_longer_delim(ko_id, delim = ",") |>
    dplyr::mutate(ko_id = stringr::str_trim(ko_id)) |>
    dplyr::filter(!ko_id %in% c("", "-")) |>
    dplyr::mutate(scaledTPM = scaledTPM / dplyr::n(), .by = .tx) |>
    dplyr::select(-.tx) |>
    add_curated_taxonomy()

  if (!is.null(depth)) {
    key <- dplyr::distinct(out, full_classification, SUPERGROUP_0, SUPERGROUP_PHYLUM) |>
      dplyr::mutate(taxon = curated_lineage(full_classification, SUPERGROUP_0,
                                            SUPERGROUP_PHYLUM, depth))
    out <- dplyr::left_join(out, key, by = c("full_classification", "SUPERGROUP_0", "SUPERGROUP_PHYLUM"))
  }
  stopifnot(all(unique(out$field) %in% fields), !anyNA(out$cur_L4))
  out
}


#' Save / load the paired table built at the end of 02
#'
#' The file records the settings it was built with; load_paired() stops if
#' they differ from params.yml, or if the file is older than the handoff RData
#' or the code that builds it. Re-render 02 to rebuild.
paired_settings <- function() {
  list(fields = param_or("fields", NULL), depth = as.integer(param_or("depth", 4L)),
       transcript_min_tpm = param_or("transcript_min_tpm", 5))
}

save_paired <- function(paired, path = PAIRED_PATH) {
  paired_info <- utils::modifyList(paired_settings(), list(n_rows = nrow(paired), built = Sys.time()))
  save(paired, paired_info, file = path)
  message("[save_paired] ", path, ": ", format(nrow(paired), big.mark = ","), " rows")
  invisible(path)
}

PAIRED_INPUTS <- c(HANDOFF_PATH, "R/data.R", "R/taxonomy.R")

#' Why the saved paired table cannot be used: NULL when it is fine
paired_problem <- function(path = PAIRED_PATH) {
  if (!file.exists(path)) return("not found")
  inputs <- PAIRED_INPUTS[file.exists(PAIRED_INPUTS)]
  if (any(file.mtime(inputs) > file.mtime(path))) return("older than the handoff RData or R/data.R / R/taxonomy.R")
  e <- new.env(parent = emptyenv())
  load(path, envir = e)
  want <- paired_settings()
  got  <- e$paired_info[names(want)]
  if (!isTRUE(all.equal(lapply(got, sort), lapply(want, sort), check.attributes = FALSE))) {
    return(paste0("built with different settings\n  saved:  ",
                  paste(names(got), got, sep = " = ", collapse = "; "), "\n  params: ",
                  paste(names(want), want, sep = " = ", collapse = "; ")))
  }
  NULL
}

#' TRUE when 02 needs to rebuild the paired table
paired_is_stale <- function(path = PAIRED_PATH) !is.null(paired_problem(path))

load_paired <- function(path = PAIRED_PATH) {
  why <- paired_problem(path)
  if (!is.null(why)) stop("'", path, "' ", why, ". Re-render 02.", call. = FALSE)
  e <- new.env(parent = emptyenv())
  load(path, envir = e)
  message("[load_paired] ", path, " (built ", format(e$paired_info$built, "%Y-%m-%d %H:%M"), ")")
  e$paired
}
