# taxonomy.R -- lineage depth, curated taxonomy, labels, colours and orders.
# Replaces: lineage_depth.R, taxonomy_curated.R, color_order.R, add_factoring.R
# (overhaul 2026-12). Function bodies unchanged.

#' Truncate a full lineage string to a fixed number of REAL ranks
#'
#' EUKulele fills many unresolved Order/Family cells with placeholders
#' ("SG_<Supergroup>_Indeterminate", "<Parent>_XX", or a repeat of the parent).
#' Counting those as ranks made spurious, near-unique bins at intermediate
#' grains (found 2026-09-04: 57.8% of Order and 84.5% of Family values were
#' placeholders). Placeholder tokens are dropped anywhere in the string before
#' truncating, so `depth` counts real ranks. A lineage with fewer than `depth`
#' real ranks returns all it has, so the transcript set is the same at every
#' depth (Ramond, Galand & Logares 2025, FEMS Microbiol Rev 49:fuae031).
#'
#' @param x Character vector of lineage strings ("Eukaryota; Sar; ...").
#' @param depth Integer >= 1: real ranks to keep.
#' @param sep Rank separator.
#' @return Character vector; NA only when no real rank parses.
lineage_depth <- function(x, depth, sep = ";") {
  stopifnot(length(depth) == 1L, depth >= 1L)

  placeholder_re <- stringr::regex("(_XX|_Indeterminate|_indet\\.?)$", ignore_case = TRUE)

  parts <- stringr::str_split(x, stringr::fixed(sep))

  vapply(parts, function(p) {
    p <- stringr::str_trim(p)
    p <- p[nzchar(p) & !is.na(p)]
    if (length(p) == 0L) return(NA_character_)

    is_pattern    <- stringr::str_detect(p, placeholder_re)
    is_dup_of_prev <- c(FALSE, p[-1] == p[-length(p)])
    real <- p[!(is_pattern | is_dup_of_prev)]

    if (length(real) == 0L) return(NA_character_)
    paste(real[seq_len(min(depth, length(real)))], collapse = "; ")
  }, character(1))
}


#' Curated, nested taxonomy built from the 02 manual curation
#'
#' 02 (`manual curation of taxa`) adds `SUPERGROUP_0` and `SUPERGROUP_PHYLUM` to
#' `long_frenemies_annot_tax`. Those columns fix naming inconsistencies in the
#' EUKulele reference (Haptista -> Hacrobia, Rhodelphea -> Archaeplastida,
#' incertae sedis -> Picozoa / Telonemia), regroup Stramenopiles into Gyrista and
#' Bigyra (Obiol et al. 2024, FEMS Microbiol Ecol 100:fiae130), and split
#' Alveolata into Dinophyta, Ciliophora, Myzozoa, Syndiniales and Unannotated.
#' Syndiniales is kept as a phylum-level group, parallel to Dinophyta
#' (decision 2026-10-12), so it no longer sits inside the class "Dinophyceae" as
#' it does in the raw EUKulele ranks.
#'
#' This function turns those columns into ONE nested hierarchy, so every taxon at
#' a finer rank belongs to exactly one taxon at each coarser rank:
#'
#'   depth 1  "Eukaryota"
#'   depth 2  curated supergroup   (SUPERGROUP_0 with Alveolata re-merged)
#'   depth 3  curated phylum       (SUPERGROUP_PHYLUM, e.g. "Alveolata-Dinophyta")
#'   depth 4  class-level taxon    (rank-4 name from lineage_depth(), inside its
#'                                  curated phylum; "(unres.)" when the lineage
#'                                  has fewer than 4 real ranks)
#'   depth 5+ deeper real ranks from lineage_depth(), appended
#'
#' Each level is returned as a "; "-joined path, so the last token is the label
#' and the string is unique within its parent. Depth 4 is the analysis grain
#' chosen in 03.
#'
#' @param full_classification,supergroup_0,supergroup_phylum Character vectors of
#'   equal length (columns of the long table).
#' @param depth Integer >= 1.
#' @return Character vector of curated lineage paths truncated to `depth`.
#' @seealso [lineage_depth()], [add_curated_taxonomy()]
#' @export
curated_lineage <- function(full_classification, supergroup_0, supergroup_phylum, depth) {
  stopifnot(length(depth) == 1L, depth >= 1L,
            length(full_classification) == length(supergroup_0),
            length(full_classification) == length(supergroup_phylum))

  key <- tibble::tibble(fc = full_classification, sg0 = supergroup_0, sgp = supergroup_phylum)
  uniq <- dplyr::distinct(key)

  # real (non-placeholder) ranks of the raw lineage, as a list of token vectors
  real_tokens <- stringr::str_split(lineage_depth(uniq$fc, 99L), stringr::fixed("; "))
  n_real      <- lengths(real_tokens)

  supergroup <- stringr::str_split_i(uniq$sg0, "-", 1)
  rank4      <- vapply(real_tokens, \(p) p[min(4L, length(p))], character(1))
  rank4      <- dplyr::if_else(n_real >= 4L, rank4, paste(rank4, "(unres.)"))

  path <- purrr::pmap_chr(
    list(supergroup, uniq$sgp, rank4, real_tokens),
    function(sg, ph, r4, toks) {
      parts <- c("Eukaryota", sg, ph, r4, if (length(toks) > 4L) toks[-(1:4)])
      paste(parts[seq_len(min(depth, length(parts)))], collapse = "; ")
    })

  uniq$path <- path
  dplyr::left_join(key, uniq, by = c("fc", "sg0", "sgp"))$path
}


#' Add the curated rank columns used by 05-07
#'
#' Joins on the distinct lineages only (about 1,400), so it is cheap on the full
#' long table. Adds:
#'   * `cur_supergroup` (depth 2), `cur_group` (= SUPERGROUP_0, the 02 display
#'     grouping used for "summed to supergroup" totals and the 02 palette),
#'     `cur_phylum` (depth 3), `cur_L4` (depth 4), each as a full path;
#'   * `resolved_L4`: TRUE when the raw lineage has >= 4 real ranks.
#'
#' Stops if one lineage maps to more than one curated group (it should not:
#' the 02 curation is a deterministic function of the rank columns).
#'
#' @param df Long table carrying `full_classification`, `SUPERGROUP_0`,
#'   `SUPERGROUP_PHYLUM`.
#' @return `df` with the added columns.
#' @export
add_curated_taxonomy <- function(df) {
  need <- c("full_classification", "SUPERGROUP_0", "SUPERGROUP_PHYLUM")
  miss <- setdiff(need, names(df))
  if (length(miss)) {
    stop("add_curated_taxonomy() needs column(s) ", paste(miss, collapse = ", "),
         " from 02's manual curation.", call. = FALSE)
  }
  key <- dplyr::distinct(df, full_classification, SUPERGROUP_0, SUPERGROUP_PHYLUM)
  if (anyDuplicated(key$full_classification)) {
    stop("A full_classification maps to more than one curated group; check 02.",
         call. = FALSE)
  }
  key <- key |>
    dplyr::mutate(
      cur_supergroup = curated_lineage(full_classification, SUPERGROUP_0, SUPERGROUP_PHYLUM, 2),
      cur_group      = SUPERGROUP_0,
      cur_phylum     = curated_lineage(full_classification, SUPERGROUP_0, SUPERGROUP_PHYLUM, 3),
      cur_L4         = curated_lineage(full_classification, SUPERGROUP_0, SUPERGROUP_PHYLUM, 4),
      resolved_L4    = !stringr::str_detect(cur_L4, "\\(unres\\.\\)$")) |>
    dplyr::select(-SUPERGROUP_0, -SUPERGROUP_PHYLUM)
  dplyr::left_join(df, key, by = "full_classification")
}


#' Short display label for a curated path (its last token)
#' @export
taxon_label <- function(path) stringr::str_remove(path, "^.*; ")

#' Display labels that stay unique: a class name shared by two curated phyla
#' (e.g. "Dinophyceae" under Dinophyta and under Syndiniales) gets its phylum
#' appended in brackets.
#' @export
taxon_label_unique <- function(path) {
  u  <- unique(path)
  lu <- taxon_label(u)
  d  <- lu %in% lu[duplicated(lu)]
  ph <- stringr::str_remove(stringr::str_split_i(u[d], "; ", 3), "^[^-]*-")
  lu[d] <- paste0(lu[d], " [", ph, "]")
  lu[match(path, u)]
}


# --- colours and orders (was color_order.R; values unchanged) -------------------
yl_red <- c("#ffffcc", "#fed976", "#feb24c", "#fc4e2a", "#e31a1c", "#b10026")

reds <- c("#f7f7f7","#fee5d9", "#fcae91", "#fb6a4a", "#a50f15")

orange_heat <- c("#fff2d4", "#f3d38a", "#ffc94a", "#c76549", "#915e0f", "#62410e")

red_darkred <- c("white","#f2d5d3","#ff7070","#ab333e","darkred", "#410905")

blues <- c("#dde4f0","#b7cae8","#96b3e3",
           "#6b94d6","#3473d9", "#0b4fbd",
           "#0b429c", "#07214a", "#081730")

order_sample_names <- c("Von Damm_Vent_ArrowLoop", "Von Damm_Vent_Bartizan", "Von Damm_Vent_MustardStand", "Von Damm_Vent_OldManTree", "Von Damm_Vent_Ravelin2", "Von Damm_Vent_ShrimpHole", "Von Damm_Vent_WhiteCastle", "Von Damm_Vent_X18",
                        "Piccard_Vent_Lotsoshrimp", "Piccard_Vent_Shrimpocalypse",
                        "Gorda Ridge_Vent_Candelabra", "Gorda Ridge_Vent_MtEdwards", "Gorda Ridge_Vent_SirVentsAlot", "Gorda Ridge_Vent_VentiLatte", 
                        "Von Damm_Non-vent_Plume", "Von Damm_Non-vent_Background",
                        "Piccard_Non-vent_Plume", "Piccard_Non-vent_Background", 
                        "Gorda Ridge_Non-vent_Plume", "Gorda Ridge_Non-vent_BSW")

label_sample_names <- c("Von Damm Arrow Loop", "Von Damm Bartizan", "Von Damm Mustard Stand", "Von Damm Old Man Tree", "Von Damm Ravelin #2", "Von Damm Shrimp Hole", "Von Damm White Castle", "Von Damm X18",
                        "Piccard LotsOshrimp", "Piccard Shrimpocalypse",
                        "Gorda Ridge Candelabra", "Gorda Ridge Mt. Edwards", "Gorda Ridge SirVentsAlot", "Gorda Ridge Venti Latte", 
                        "Von Damm Plume", "Von Damm Background",
                        "Piccard Plume", "Piccard Background", 
                        "Gorda Ridge Plume", "Gorda Ridge Background")

label_sample_names_SHORT <- c("Arrow Loop", "Bartizan", "Mustard Stand", "Old Man Tree", "Ravelin #2", "Shrimp Hole", "White Castle", "X18",
                              "LotsOshrimp", "Shrimpocalypse",
                              "Candelabra", "Mt. Edwards", "SirVentsAlot", "Venti Latte", 
                              "Plume", "Background",
                              "Plume", "Background", 
                              "Plume", "Background")

names(label_sample_names) <- order_sample_names
names(label_sample_names_SHORT) <- order_sample_names

order_field <- c("Von Damm", "Piccard", "Gorda Ridge")
color_field <- c("#973c46", "#b5682d", "#6a89ac")

names(color_field) <- order_field

order_bin <- c("Vent", "Non-vent")
color_bin <- c("#b74a70", "#346D6E")
names(color_bin) <- order_bin

# Curated taxonomic groups (SUPERGROUP_0 from 02's manual curation) and their colors.
# Moved here from 02 on 2026-10-12 so 03, 05 and 06 draw from one palette.
SUPERGROUP_0_ordering <- c("Alveolata-Dinophyta", "Alveolata-Myzozoa", "Alveolata-Syndiniales", "Alveolata-Ciliophora", "Alveolata-Unannotated",
                           "Telonemia", "Stramenopiles", "Rhizaria",
                           "Breviatea", "Excavata", "Hacrobia", "CRuMs",
                           "Apusozoa", "Amoebozoa", "Picozoa",
                           "Ancyromonadida", "Archaeplastida",
                           "Opisthokonta",
                           "Eukaryota incertae sedis", "Eukaryote")

tax_color_metaT <- c("#1abc9c", "#34495e", "#9b59b6", "#fea02f", "#002663","#ff6f61", "#189ab4", "#f5bfb0", "#3f9c2a","#de6600", "#007a7a", "#93c47d","#ee429b", "#d7b6d7", "#e71414", "#ffe8a4", "#753c71","#2986cc", "#bcbcbc", "#444444")

names(tax_color_metaT) <- SUPERGROUP_0_ordering


#' Ordered factors for plotting (was add_factoring.R)
order_factor <- function(df) {
  df |>
    dplyr::mutate(SAMPLE_NAME_ORDER       = factor(raw_label, levels = order_sample_names, labels = label_sample_names),
                  SAMPLE_NAME_ORDER_SHORT = factor(raw_label, levels = order_sample_names, labels = label_sample_names_SHORT),
                  VENT_BIN_ORDER          = factor(VENT_BIN, levels = order_bin),
                  VENT_FIELD_ORDER        = factor(VENT_FIELD, levels = order_field))
}

order_habitat3 <- c("Vent", "Plume", "Background")
color_habitat3 <- c(Vent = "#b74a70", Plume = "#d9a441", Background = "#346D6E")
