# kegg.R -- KEGG BRITE readers and the level-C curation sheet.
# Was read_brite.R (overhaul 2026-12); contents unchanged.

#' Protist-appropriate KEGG pathways from the curation sheet
#'
#' Reads `data/gene-lists/kegg_levelC_curation.csv`, one row per KEGG level-C
#' pathway with a hand-set `keep` column (TRUE / FALSE / review). Only pathways
#' marked TRUE are kept; rows still marked "review" are treated as `review_as`
#' and listed in a message so an undecided pathway is never silently included.
#' Curated 2026-10-25: prokaryote-, plant-, animal- and virus-specific maps are
#' dropped; conserved eukaryotic cell biology drawn on animal maps is kept.
#'
#' @param path Path to the curation sheet.
#' @param review_as Logical; how to treat rows still marked "review".
#' @return Character vector of kept 5-digit level-C ids (e.g. "04145").
#' @export
read_kegg_curation <- function(path = "data/gene-lists/kegg_levelC_curation.csv",
                               review_as = FALSE) {
  if (!file.exists(path)) stop("KEGG curation sheet `", path, "` not found.", call. = FALSE)
  cur <- readr::read_csv(path, col_types = readr::cols(.default = "c")) |>
    dplyr::mutate(keep = toupper(stringr::str_squish(keep)))
  bad <- setdiff(unique(cur$keep), c("TRUE", "FALSE", "REVIEW"))
  if (length(bad)) {
    stop("`keep` in `", path, "` must be TRUE, FALSE or review; found: ",
         paste(bad, collapse = ", "), call. = FALSE)
  }
  pending <- dplyr::filter(cur, keep == "REVIEW")
  if (nrow(pending)) {
    message("[kegg-curation] ", nrow(pending), " pathway(s) still marked review, treated as ",
            review_as, ": ", paste(pending$kegg_c, pending$level_c, collapse = "; "))
  }
  cur |>
    dplyr::filter(keep == "TRUE" | (keep == "REVIEW" & isTRUE(review_as))) |>
    dplyr::pull(kegg_c)
}


# Parse ko00001.keg into one row per D (KO) line with its A, B and C labels.
# A new A or B line blanks the C label so a stale pathway is never carried
# into the next block. Internal; both readers below use it.
.parse_ko00001 <- function(path) {
  if (!file.exists(path)) {
    stop("`", path, "` not found. Download it once with\n",
         "  curl -o ", path, " \"https://rest.kegg.jp/get/br:ko00001\"", call. = FALSE)
  }
  tibble::tibble(line = readr::read_lines(path)) |>
    dplyr::filter(stringr::str_detect(line, "^[ABCD]")) |>
    dplyr::mutate(level  = stringr::str_sub(line, 1, 1),
                  text   = stringr::str_squish(stringr::str_sub(line, 2)),
                  a_text = dplyr::if_else(level == "A", text, NA_character_),
                  b_text = dplyr::if_else(level == "B" & text != "", text, NA_character_),
                  c_text = dplyr::case_when(level == "C" ~ text,
                                            level %in% c("A", "B") ~ "",
                                            TRUE ~ NA_character_)) |>
    tidyr::fill(a_text, b_text, c_text) |>
    dplyr::filter(level == "D") |>
    dplyr::transmute(
      ko_id         = stringr::str_extract(text, "^K\\d{5}"),
      ko_name       = stringr::str_squish(stringr::str_remove(text, "^K\\d{5}")),
      kegg_a        = stringr::str_extract(a_text, "^\\d{5}"),
      a_description = stringr::str_squish(stringr::str_remove(a_text, "^\\d{5}")),
      kegg          = stringr::str_extract(b_text, "^\\d{5}"),
      description   = stringr::str_squish(stringr::str_remove(b_text, "^\\d{5}")),
      kegg_c        = stringr::str_extract(c_text, "^\\d{5}"),
      c_text) |>
    dplyr::filter(!is.na(ko_id), !is.na(kegg))
}

# Stop if the .keg file holds pathways the curation sheet has never seen
# (a newer KEGG download), so a new map is decided on rather than dropped.
.check_curation_covers <- function(kegg_c, curation_path) {
  sheet <- readr::read_csv(curation_path, col_types = readr::cols(.default = "c"))$kegg_c
  unseen <- setdiff(unique(stats::na.omit(kegg_c)), sheet)
  if (length(unseen)) {
    stop(length(unseen), " level-C pathway(s) in ko00001.keg are missing from `",
         curation_path, "` (newer KEGG file?): ", paste(utils::head(unseen, 10), collapse = ", "),
         ". Add them to the sheet with a keep decision.", call. = FALSE)
  }
}


#' KEGG BRITE ko00001: KO -> level-B category map
#'
#' One row per KO x level-B category. Level-B membership is built only from the
#' level-C pathways kept in the curation sheet: a KO belongs to a level-B
#' category when at least one of its kept pathways sits in that category, and a
#' KO in no kept pathway drops out. A KO in two kept pathways of the same level-B
#' category counts once there; `n_cat` is the number of distinct level-B
#' categories per KO after curation, used to split a KO's weight equally across
#' them (same mass-conserving rule as 04).
#'
#' Shared by 04, 05, 05b and 06, so all read the hierarchy identically.
#'
#' @param path Path to ko00001.keg (download once:
#'   curl -o data/external/ko00001.keg "https://rest.kegg.jp/get/br:ko00001").
#' @param exclude_a Top-class ids dropped before mapping. Default drops
#'   09150 Organismal Systems, 09160 Human Diseases, 09180 BRITE hierarchies,
#'   09190 Not included in pathway or BRITE (as in 04).
#' @param curation Path to the level-C curation sheet, or NULL for the
#'   uncurated hierarchy (all pathways).
#' @param review_as Passed to [read_kegg_curation()].
#' @return Tibble: ko_id, ko_name, kegg_a, a_description, kegg, description, n_cat.
#' @export
read_brite_level_b <- function(path = "data/external/ko00001.keg",
                               exclude_a = c("09150", "09160", "09180", "09190"),
                               curation = "data/gene-lists/kegg_levelC_curation.csv",
                               review_as = FALSE) {
  ko <- .parse_ko00001(path) |>
    dplyr::filter(!kegg_a %in% exclude_a)
  if (!is.null(curation)) {
    .check_curation_covers(ko$kegg_c, curation)
    ko <- dplyr::filter(ko, kegg_c %in% read_kegg_curation(curation, review_as))
  }
  ko |>
    dplyr::select(ko_id, ko_name, kegg_a, a_description, kegg, description) |>
    dplyr::distinct(ko_id, kegg, .keep_all = TRUE) |>
    dplyr::mutate(n_cat = dplyr::n(), .by = ko_id)
}


#' KEGG BRITE ko00001: KO -> level-C pathway map
#'
#' Same file as [read_brite_level_b()], one level down: one row per KO x
#' pathway (C line), with its level-B category carried along. Only C lines that
#' are KEGG pathway maps (`[PATH:ko#####]`) are kept, so BRITE-only groupings
#' never become gene sets, and only pathways kept in the curation sheet.
#'
#' @param path Path to ko00001.keg.
#' @param keep_b Level-B ids to keep (default: all).
#' @param curation Path to the level-C curation sheet, or NULL for all pathways.
#' @param review_as Passed to [read_kegg_curation()].
#' @return Tibble: ko_id, ko_name, kegg_b, b_description, pathway_id, pathway_name.
#' @export
read_brite_level_c <- function(path = "data/external/ko00001.keg", keep_b = NULL,
                               curation = "data/gene-lists/kegg_levelC_curation.csv",
                               review_as = FALSE) {
  ko <- .parse_ko00001(path) |>
    dplyr::filter(!is.na(kegg_c), is.null(keep_b) | kegg %in% keep_b)
  if (!is.null(curation)) {
    ko <- dplyr::filter(ko, kegg_c %in% read_kegg_curation(curation, review_as))
  }
  ko |>
    dplyr::transmute(
      ko_id, ko_name,
      kegg_b        = kegg,
      b_description = description,
      pathway_id    = stringr::str_extract(c_text, "(?<=\\[PATH:)ko\\d{5}(?=\\])"),
      pathway_name  = stringr::str_squish(stringr::str_remove_all(c_text, "^\\d{5}|\\[PATH:ko\\d{5}\\]"))) |>
    dplyr::filter(!is.na(pathway_id)) |>
    dplyr::distinct(ko_id, pathway_id, .keep_all = TRUE)
}
