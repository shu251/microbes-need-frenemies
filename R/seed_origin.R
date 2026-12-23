# seed_origin.R -- what kind of organism each eggNOG seed ortholog comes from.
#
# eggNOG seed_ortholog = "<NCBI taxid>.<gene id>": eggNOG-mapper's single best-hit
# protein; the taxid is the genome it comes from. Every seed taxid is placed in
# the NCBI taxonomy (taxizedb, offline taxdump) and typed from its lineage, so no
# hand-made taxid list is needed (replaces 05's 14 prokaryote + 9 animal/plant/
# fungal taxids, 2026-12-18).
#
#   prokaryote           lineage is Bacteria or Archaea, or the gene id has the
#                        MAG form ABCD12345678_gene123 (proGenomes, eggNOG 5)
#   animal/plant/fungal  kingdom Metazoa, Fungi or Viridiplantae
#   protist              any other Eukaryota
#   unknown              no seed, or a taxid NCBI cannot place
#
# The taxid -> lineage table is cached in data/external/seed_taxid_lineage.csv.
# It is built on first use (needs install.packages("taxizedb") and a one-time
# ~100 MB NCBI taxdump download) and extended automatically when new taxids
# appear. Used by 05_pairs.qmd and prok_origin_ABC.R.

SEED_LIN_PATH <- "data/external/seed_taxid_lineage.csv"
SEED_MAG_GENE <- "^[A-Z]{4}[0-9]{8}_gene[0-9]+$"
SEED_LIN_COLS <- c("seed_domain", "seed_kingdom", "seed_phylum", "seed_tax_class",
                   "seed_genus", "seed_name")

#' Look up NCBI lineages for taxids (taxizedb, offline).
build_seed_lineage <- function(taxids) {
  if (!requireNamespace("taxizedb", quietly = TRUE))
    stop('taxizedb is needed to place seed taxids in the NCBI taxonomy: install.packages("taxizedb")',
         call. = FALSE)
  taxizedb::db_download_ncbi()                       # no-op once the taxdump is cached
  cls <- taxizedb::classification(taxids, db = "ncbi")
  pick_rank <- function(df, r) { x <- df$name[df$rank == r]; if (length(x)) x[1] else NA_character_ }
  purrr::imap(cls, \(df, id) {
    if (!is.data.frame(df) || !nrow(df)) return(tibble::tibble(seed_taxid = id))
    tibble::tibble(seed_taxid = id,
                   seed_domain    = dplyr::coalesce(pick_rank(df, "superkingdom"), pick_rank(df, "domain")),
                   seed_kingdom   = pick_rank(df, "kingdom"),
                   seed_phylum    = pick_rank(df, "phylum"),
                   seed_tax_class = pick_rank(df, "class"),
                   seed_genus     = pick_rank(df, "genus"),
                   seed_name      = utils::tail(df$name, 1))
  }) |> purrr::list_rbind()
}

#' Cached taxid -> lineage table covering `taxids` (built or extended as needed).
seed_lineage <- function(taxids, path = SEED_LIN_PATH) {
  taxids <- sort(unique(stats::na.omit(as.character(taxids))))
  lin <- if (file.exists(path)) {
    readr::read_csv(path, col_types = readr::cols(.default = "c")) |>
      dplyr::rename(dplyr::any_of(c(seed_tax_class = "seed_class")))   # older cache name
  } else tibble::tibble(seed_taxid = character())
  new_ids <- setdiff(taxids, lin$seed_taxid)
  if (length(new_ids)) {
    message("[seed_lineage] placing ", length(new_ids), " new seed taxids in the NCBI taxonomy")
    lin <- dplyr::bind_rows(lin, build_seed_lineage(new_ids))
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    readr::write_csv(lin, path)
  }
  for (col in SEED_LIN_COLS) if (!col %in% names(lin)) lin[[col]] <- NA_character_
  dplyr::distinct(lin, seed_taxid, .keep_all = TRUE)
}

#' Seed type from lineage fields and the seed gene id.
seed_type_of <- function(domain, kingdom, gene) {
  dplyr::case_when(
    domain %in% c("Bacteria", "Archaea")                           ~ "prokaryote",
    dplyr::coalesce(stringr::str_detect(gene, SEED_MAG_GENE), FALSE) ~ "prokaryote",
    kingdom %in% c("Metazoa", "Fungi", "Viridiplantae")            ~ "animal/plant/fungal",
    domain %in% "Eukaryota"                                        ~ "protist",
    TRUE                                                           ~ "unknown")
}

#' One row per distinct seed ortholog: taxid, gene, lineage and seed_type.
#' MAG-form genes and unplaced prokaryotic taxids get seed_phylum
#' "unresolved prokaryote".
seed_types <- function(seed_ortholog, path = SEED_LIN_PATH) {
  s <- tibble::tibble(seed_ortholog = unique(seed_ortholog)) |>
    dplyr::mutate(seed_taxid = stringr::str_extract(seed_ortholog, "^[0-9]+"),
                  seed_gene  = stringr::str_remove(seed_ortholog, "^[0-9]+\\."))
  s |>
    dplyr::left_join(seed_lineage(s$seed_taxid, path), by = "seed_taxid") |>
    dplyr::mutate(seed_type = seed_type_of(seed_domain, seed_kingdom, seed_gene),
                  seed_phylum = dplyr::if_else(
                    seed_type == "prokaryote" &
                      (is.na(seed_phylum) | !seed_domain %in% c("Bacteria", "Archaea")),
                    "unresolved prokaryote", seed_phylum))
}
