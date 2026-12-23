# prok_origin_ABC.R -- steps A-C of the prokaryote-origin plan (v2, 2026-12-02)
# 2026-12-18: v2 = every prokaryote-matched ORF, 3 output tables, 0-1 scores per
# step. Earlier versions: scripts/_to_delete/backup_prok_origin_2026-12-18/.
# Read-only on the repo: writes only to output-tables/prok_origin/.
#
# Question: are the prokaryote-type genes on protist-assigned transcripts from
# horizontal gene transfer (HGT), symbionts, or contamination/carry-through?
#
# TARGETS: every ORF in paired_L4 (eukaryote-assigned, KO-annotated) whose eggNOG
# seed ortholog comes from a bacterial or archaeal genome, in ANY lineage.
#   "Prokaryote-matched" = the NCBI lineage of the seed-ortholog taxid is Bacteria
#   or Archaea (taxizedb), or the seed gene id has the MAG form ABCD12345678_gene123.
#   (05_pairs.qmd uses a hand list of 14 taxids; run_log.txt compares the two.)
# The six Excavata energy genes from v1 are kept as a `focal_gene` flag.
#
# Three steps, each giving a 0-1 score read on its own as "more likely X than Y".
# The scores are NOT added or combined (Sarah, 2026-12-18).
#   A_score (per lineage): 1 = the matched bacteria are specific to this lineage
#     (symbiont, HGT, or a contaminated reference for this lineage) rather than the
#     same bacteria shared across the data set (carry-through / contamination).
#     A = s_lin / (s_lin + s_bg); s_lin = share of the lineage's ORFs matching its
#     top-3 prokaryotic phyla, s_bg = share of all other lineages' ORFs matching them.
#   B_score (per transcript, averaged): 1 = protist-encoded (a protist/animal/plant/
#     fungal-matched ORF on the same transcript) rather than a bacterial transcript
#     (another prokaryote-matched ORF on it); single-ORF / unannotated = NA.
#   C_score (per lineage x KO, 13 vent units): 1 = expression tracks the host
#     lineage's own genes rather than the same bacterial phylum under other
#     lineages. C = (rho_host - rho_bact + 2) / 4; NA when undefined or when the
#     host and bacterial signals are themselves correlated (rho > 0.7).
#
# Inputs (all already in the repo):
#   data/processed/paired_L4.RData                (load_paired())
#   data/processed/long_frenemies_annot_tax.RData (`long_frenemies_annot`, all domains; B)
#   data/external/seed_taxid_lineage.csv          (built here once with taxizedb; see A0)
#
# Outputs (output-tables/prok_origin/):
#   prok_lineage_summary.csv      one row per lineage: A, B, C scores + evidence counts
#   prok_gene_by_lineage.csv      one row per lineage x KO (prokaryote-matched ORFs)
#   prok_orf_detail.csv           every ORF on every target transcript (targets + neighbours)
#   prok_lineage_ABC_scores.png   lineage-by-lineage comparison of A, B, C
#   C_host_vs_bacterial_covariation.png   diagnostic for C
#   run_log.txt                   counts, definition check vs 05, skipped lineages
#   ids/                          ID lists read by prok_origin_DH.sh
#
# Run from the project root:  Rscript scripts/prok_origin_ABC.R

source(if (file.exists("_setup.R")) "_setup.R" else "scripts/_setup.R")

OUT <- "output-tables/prok_origin"
IDS <- file.path(OUT, "ids")
dir.create(IDS, recursive = TRUE, showWarnings = FALSE)

# --- run log -------------------------------------------------------------------
LOG <- file.path(OUT, "run_log.txt")
cat("prok_origin_ABC.R  ", format(Sys.time()), "\n", file = LOG)
log_out <- function(title, x) {
  cat("\n## ", title, "\n", file = LOG, append = TRUE, sep = "")
  if (is.data.frame(x)) x <- as.data.frame(x)
  capture.output(print(x, row.names = FALSE), file = LOG, append = TRUE)
}
log_msg <- function(...) {
  m <- paste0(...); message(m)
  cat(m, "\n", file = LOG, append = TRUE, sep = "")
}

# --- small helpers -------------------------------------------------------------
check_cols <- function(df, cols, what) {
  miss <- setdiff(cols, names(df))
  if (length(miss)) stop(what, " is missing column(s): ", paste(miss, collapse = ", "), call. = FALSE)
  invisible(df)
}
safe_div   <- function(a, b) ifelse(!is.na(b) & b > 0, a / b, NA_real_)
safe_wmean <- function(x, w) {
  ok <- !is.na(x) & !is.na(w)
  if (!any(ok)) return(NA_real_)
  if (sum(w[ok]) > 0) weighted.mean(x[ok], w[ok]) else mean(x[ok])
}
safe_mean  <- function(x) if (any(!is.na(x))) mean(x, na.rm = TRUE) else NA_real_
top_k      <- function(x, k = 3) {
  x <- x[!is.na(x)]
  if (!length(x)) return(NA_character_)
  t <- sort(table(x), decreasing = TRUE); paste(head(names(t), k), collapse = "; ")
}
safe_fisher <- function(a, n1, b, n2) {
  if (any(is.na(c(a, n1, b, n2))) || n1 <= 0 || n2 <= 0) return(NA_real_)
  tryCatch(fisher.test(matrix(c(a, n1 - a, b, n2 - b), 2, byrow = TRUE))$p.value,
           error = function(e) NA_real_)
}

# --- data ----------------------------------------------------------------------
paired <- load_paired()
check_cols(paired, c("SequenceID", "SEQ_ID", "seed_ortholog", "ko_id", "cur_group", "cur_L4",
                     "classification_level", "classification", "max_pid", "scaledTPM",
                     "sample_unit", "habitat3"), "paired_L4")
units <- unit_table(paired)
check_cols(units, c("unit", "habitat3"), "unit_table(paired)")

# --- settings ------------------------------------------------------------------
# v1 targets, kept as a flag so their rows can be pulled out of the v2 tables.
FOCAL <- tribble(
  ~cur_group,  ~ko_id,   ~focal_gene,
  "Excavata",  "K17222", "soxA",
  "Excavata",  "K17226", "soxY",
  "Excavata",  "K17218", "sqr",
  "Excavata",  "K22468", "ppk2",
  "Excavata",  "K00404", "ccoN",
  "Excavata",  "K02567", "napA")
MIN_UNITS_C       <- 3     # a lineage x KO must be detected in >= 3 vent units to be tested in C
MIN_VENT_UNITS_C  <- 6     # skip C if fewer vent units: with n units the smallest two-sided
                           # permutation p for Spearman is 2/n! (n = 4: 0.083, never < 0.05;
                           # n = 5: 0.017; n = 6: 0.003). The data set has 13.
CONFOUND_RHO      <- 0.7   # C = NA when host and bacterial signals correlate above this
MIN_PROK_ORFS_FIG <- 10    # lineages with fewer prokaryote-matched ORFs are left out of the figure
N_PERM            <- params$permutations %||% 9999

# 05_pairs.qmd's hand list, copied only to report how far it differs (run_log.txt).
PROK_TAXIDS_05 <- c("572480", "944547", "367737", "944546", "267747", "929558", "1165841",
                    "525898", "387093", "563040", "749222", "598659", "709032", "326298")
MAG_GENE <- "^[A-Z]{4}[0-9]{8}_gene[0-9]+$"

#' Parse what the assembler wrote into each transcript name
#' (rnaSPAdes: NODE_x_length_L_cov_C; Trinity: len=L path=[...]; MEGAHIT: len=L).
parse_transcript <- function(seq_id) {
  tibble(SEQ_ID = seq_id) |>
    mutate(assembler   = str_extract(SEQ_ID, "^[a-z]+"),
           assembly_group = str_extract(SEQ_ID, "(?<=_)[A-Z]+_[A-Za-z0-9]+_(vent|nonvent)(_[A-Z])?(?=_merged)"),
           tx_length   = as.integer(coalesce(str_match(SEQ_ID, "_length_([0-9]+)")[, 2],
                                             str_match(SEQ_ID, "len=([0-9]+)")[, 2])),
           spades_cov  = as.numeric(str_match(SEQ_ID, "_cov_([0-9.]+)")[, 2]),
           trinity_path_segments = str_count(str_extract(SEQ_ID, "path=\\[[^]]*\\]"), "_[0-9]+:") + 1L)
}

# ==============================================================================
# A0. Seed-ortholog taxid -> lineage (built once, cached)
# ==============================================================================
# eggNOG seed_ortholog = "<NCBI taxid>.<gene>": eggNOG-mapper's single best-hit
# protein; the taxid is the genome it comes from. taxizedb works offline from a
# local NCBI taxdump (~100 MB, one-time download).
SEED_LIN_PATH <- "data/external/seed_taxid_lineage.csv"

all_seed <- paired |>
  distinct(SequenceID, seed_ortholog) |>
  mutate(seed_taxid = str_extract(seed_ortholog, "^[0-9]+"),
         seed_gene  = str_remove(seed_ortholog, "^[0-9]+\\."))

build_seed_lineage <- function(taxids) {
  if (!requireNamespace("taxizedb", quietly = TRUE))
    stop('taxizedb is needed once to build ', SEED_LIN_PATH, ': install.packages("taxizedb")', call. = FALSE)
  taxizedb::db_download_ncbi()                               # once; cached by taxizedb
  cls <- taxizedb::classification(taxids, db = "ncbi")
  pick_rank <- function(df, r) { x <- df$name[df$rank == r]; if (length(x)) x[1] else NA_character_ }
  imap(cls, \(df, id) {
    if (!is.data.frame(df) || !nrow(df)) return(tibble(seed_taxid = id))
    tibble(seed_taxid = id,
           seed_domain = coalesce(pick_rank(df, "superkingdom"), pick_rank(df, "domain")),
           seed_kingdom = pick_rank(df, "kingdom"),
           seed_phylum = pick_rank(df, "phylum"),
           seed_tax_class = pick_rank(df, "class"),
           seed_genus  = pick_rank(df, "genus"),
           seed_name   = tail(df$name, 1))
  }) |> list_rbind()
}

need_ids <- sort(unique(na.omit(all_seed$seed_taxid)))
if (!file.exists(SEED_LIN_PATH)) {
  dir.create(dirname(SEED_LIN_PATH), recursive = TRUE, showWarnings = FALSE)
  write_csv(build_seed_lineage(need_ids), SEED_LIN_PATH)
}
seed_lin <- read_csv(SEED_LIN_PATH, col_types = cols(.default = "c")) |>
  rename(any_of(c(seed_tax_class = "seed_class")))          # v1 cache used seed_class
# If paired_L4 was rebuilt since the cache, add the new taxids instead of failing.
new_ids <- setdiff(need_ids, seed_lin$seed_taxid)
if (length(new_ids)) {
  log_msg(length(new_ids), " seed taxids not in ", SEED_LIN_PATH, "; adding them.")
  seed_lin <- bind_rows(seed_lin, build_seed_lineage(new_ids))
  write_csv(seed_lin, SEED_LIN_PATH)
}
for (col in c("seed_domain", "seed_kingdom", "seed_phylum", "seed_tax_class", "seed_genus", "seed_name"))
  if (!col %in% names(seed_lin)) seed_lin[[col]] <- NA_character_
seed_lin <- distinct(seed_lin, seed_taxid, .keep_all = TRUE)

seed_type_of <- function(domain, kingdom, gene) {
  case_when(domain %in% c("Bacteria", "Archaea")                 ~ "prokaryote",
            coalesce(str_detect(gene, MAG_GENE), FALSE)          ~ "prokaryote",
            kingdom %in% c("Metazoa", "Fungi", "Viridiplantae")  ~ "animal/plant/fungal",
            domain %in% "Eukaryota"                              ~ "protist",
            TRUE                                                 ~ "unknown")
}

orf_seed <- all_seed |>
  left_join(seed_lin, by = "seed_taxid") |>
  mutate(seed_type = seed_type_of(seed_domain, seed_kingdom, seed_gene),
         prok_05   = seed_taxid %in% PROK_TAXIDS_05 | coalesce(str_detect(seed_gene, MAG_GENE), FALSE),
         # MAG-form genes or unplaced taxids: prokaryotic, but no phylum to name
         seed_phylum = if_else(seed_type == "prokaryote" &
                                 (is.na(seed_phylum) | !seed_domain %in% c("Bacteria", "Archaea")),
                               "unresolved prokaryote", seed_phylum))
log_out("Seed types (ORFs)", count(orf_seed, seed_type))

# ==============================================================================
# A. Which ORFs are prokaryote-matched, and is that specific to the lineage?
# ==============================================================================
site_of <- function(unit) str_extract(unit, "[^_]+$")
orf_expr <- paired |>
  summarise(tpm_total  = sum(scaledTPM),
            n_units    = n_distinct(sample_unit),
            n_vent_units = n_distinct(sample_unit[habitat3 == "Vent"]),
            units      = paste(sort(unique(site_of(sample_unit))), collapse = ", "),
            vent_tpm_share = safe_div(sum(scaledTPM[habitat3 == "Vent"]), sum(scaledTPM)),
            # site-neutral concentration: share of the ORF's TPM in its single top site
            top_site = { s <- tapply(scaledTPM, site_of(sample_unit), sum); names(s)[which.max(s)] },
            top_site_share = { s <- tapply(scaledTPM, site_of(sample_unit), sum); safe_div(max(s), sum(s)) },
            .by = c(SequenceID, SEQ_ID, ko_id, cur_group, cur_L4, classification_level,
                    classification, max_pid))

orf_all <- orf_expr |>
  left_join(select(orf_seed, SequenceID, seed_ortholog, seed_taxid, seed_name, seed_domain,
                   seed_phylum, seed_genus, seed_type, prok_05), by = "SequenceID") |>
  mutate(lineage = taxon_label(cur_L4),
         prok    = seed_type %in% "prokaryote")

target_orfs <- orf_all |>
  filter(prok) |>
  left_join(FOCAL, by = c("cur_group", "ko_id")) |>
  mutate(focal = !is.na(focal_gene))
if (!nrow(target_orfs)) stop("No prokaryote-matched ORFs found; check ", SEED_LIN_PATH, call. = FALSE)
target_orfs <- target_orfs |>
  left_join(parse_transcript(unique(target_orfs$SEQ_ID)), by = "SEQ_ID") |>
  # a genus/species-level eukaryote call on a prokaryote-matched ORF is the sharpest conflict
  mutate(conflict = if_else(classification_level %in% c("genus", "species"),
                            "strong (genus/species euk call)", "coarse euk call")) |>
  arrange(cur_group, lineage, ko_id, desc(tpm_total))
log_msg(n_distinct(target_orfs$SequenceID), " prokaryote-matched ORFs on ",
        n_distinct(target_orfs$SEQ_ID), " transcripts in ",
        n_distinct(target_orfs$cur_L4), " lineages; focal (v1) ORFs: ",
        sum(target_orfs$focal), " (77 on 2026-12-16)")
log_out("Prokaryote-matched ORFs by seed domain / phylum (top 30)",
        count(target_orfs, seed_domain, seed_phylum, sort = TRUE) |> head(30))

# Definition check: lineage rule (this script) vs 05's 14-taxid list.
log_out("Definition check: lineage rule (prok) vs 05's 14-taxid list (prok_05)",
        orf_all |>
          summarise(n_orfs = n_distinct(SequenceID), tpm = sum(tpm_total), .by = c(prok, prok_05)) |>
          mutate(share_tpm = tpm / sum(tpm)) |> arrange(desc(prok), desc(prok_05)))

# Per lineage: how much of what is assigned to it is prokaryote-matched?
A_lineage <- orf_all |>
  summarise(n_orfs          = n_distinct(SequenceID),
            n_prok_orfs     = n_distinct(SequenceID[prok]),
            share_prok_orfs = safe_div(n_prok_orfs, n_orfs),
            share_prok_tpm  = safe_div(sum(tpm_total[prok]), sum(tpm_total)),
            share_campy_tpm = safe_div(sum(tpm_total[seed_phylum %in% "Campylobacterota"]), sum(tpm_total)),
            n_prok_kos      = n_distinct(ko_id[prok]),
            n_prok_strong_conflict = n_distinct(SequenceID[prok & classification_level %in% c("genus", "species")]),
            .by = c(cur_group, cur_L4, lineage))

# A score: are the bacteria matched by this lineage's ORFs SPECIFIC to it?
#   top3_phyla         = the 3 prokaryotic phyla with the most matched ORFs in the lineage
#   share_top3_lineage = share of the lineage's ORFs matching those 3 phyla
#   share_top3_other   = share of all OTHER lineages' ORFs matching the same 3 phyla
#   A_score            = lineage / (lineage + other); 0.5 = same rate as everywhere
#   assoc_p(_bh)       = Fisher's exact test, lineage vs all other lineages (BH across lineages)
lin_phy <- orf_all |> filter(prok) |> distinct(cur_L4, SequenceID, seed_phylum) |>
  count(cur_L4, seed_phylum, name = "n")
phy_all <- summarise(lin_phy, n_all = sum(n), .by = seed_phylum)
n_orf_all <- n_distinct(orf_all$SequenceID)
A_assoc <- lin_phy |>
  slice_max(n, n = 3, by = cur_L4, with_ties = FALSE) |>
  left_join(phy_all, by = "seed_phylum") |>
  left_join(select(A_lineage, cur_L4, n_orfs), by = "cur_L4") |>
  summarise(top3_phyla   = paste(seed_phylum, collapse = "; "),
            n_top3       = sum(n),
            n_top3_other = sum(n_all - n),
            n_orfs       = first(n_orfs), .by = cur_L4) |>
  mutate(n_other            = n_orf_all - n_orfs,
         share_top3_lineage = safe_div(n_top3, n_orfs),
         share_top3_other   = safe_div(n_top3_other, n_other),
         share_diff         = share_top3_lineage - share_top3_other,
         A_score            = safe_div(share_top3_lineage, share_top3_lineage + share_top3_other),
         assoc_p    = pmap_dbl(list(n_top3, n_orfs, n_top3_other, n_other), safe_fisher),
         assoc_p_bh = p.adjust(assoc_p, "BH")) |>
  select(-n_orfs, -n_other)
A_lineage <- left_join(A_lineage, A_assoc, by = "cur_L4")

# Per lineage x KO (the unit C tests).
A_lineage_ko <- target_orfs |>
  summarise(n_orfs = n_distinct(SequenceID), n_transcripts = n_distinct(SEQ_ID),
            vent_tpm_share = safe_wmean(vent_tpm_share, tpm_total),   # before tpm_total is summed
            top_site_share = safe_wmean(top_site_share, tpm_total),
            tpm_total   = sum(tpm_total),
            seed_phyla  = top_k(seed_phylum),
            seed_genera = top_k(seed_genus),
            max_vent_units = max(n_vent_units),
            median_tx_len  = median(tx_length, na.rm = TRUE),
            focal_gene  = first(focal_gene),
            .by = c(cur_group, lineage, cur_L4, ko_id))

# ID lists for the sequence steps (D-H, prok_origin_DH.sh).
# Controls: protist-matched transcripts from the SAME lineages, as many per lineage
# as that lineage has target transcripts (same assemblies, so GC / poly-A / Tiara
# differences are not an assembly artefact).
set.seed(params$seed)
n_tgt_tx <- count(distinct(target_orfs, cur_L4, SEQ_ID), cur_L4, name = "n_target")
ctrl_tx <- orf_all |>
  filter(seed_type == "protist", !SEQ_ID %in% target_orfs$SEQ_ID) |>
  distinct(cur_L4, SEQ_ID) |>
  inner_join(n_tgt_tx, by = "cur_L4") |>
  group_by(cur_L4) |>
  group_modify(\(d, k) slice_sample(d, n = min(nrow(d), d$n_target[1]))) |>
  ungroup()
# For trees (G): the most-expressed ORF per lineage x KO; one tree per KO.
tree_orfs <- target_orfs |>
  slice_max(tpm_total, n = 1, by = c(cur_L4, ko_id), with_ties = FALSE) |>
  select(SequenceID, ko_id, lineage)

writeLines(unique(target_orfs$SEQ_ID),     file.path(IDS, "ids_target_transcripts.txt"))
writeLines(unique(target_orfs$SequenceID), file.path(IDS, "ids_target_orfs.txt"))
writeLines(unique(ctrl_tx$SEQ_ID),         file.path(IDS, "ids_control_transcripts.txt"))
write_csv(tree_orfs,                       file.path(IDS, "ids_tree_orfs.csv"))

# ==============================================================================
# B. Same-transcript neighbours
# ==============================================================================
# paired_L4 holds only eukaryote-assigned ORFs with a KO, so a bacterial or
# un-annotated neighbour ORF would be invisible there. `long_frenemies_annot`
# in the handoff RData is the pre-filter table (all domains, KO or not). If it is
# missing, B falls back to paired_L4 (it then only sees KO-annotated neighbours).
annot_all <- NULL
if (file.exists(HANDOFF_PATH)) {
  e <- new.env(parent = emptyenv())
  load(HANDOFF_PATH, envir = e)
  if (exists("long_frenemies_annot", envir = e)) annot_all <- e$long_frenemies_annot
  rm(e); invisible(gc())
}
if (is.null(annot_all)) {
  log_msg("WARNING: long_frenemies_annot not found in ", HANDOFF_PATH,
          "; step B uses paired_L4 only (KO-annotated, eukaryote-assigned neighbours).")
  annot_all <- paired
}
check_cols(annot_all, c("SEQ_ID", "SequenceID", "seed_ortholog"), "annotation table for step B")
annot_all$ko <- if ("ko_id" %in% names(annot_all)) annot_all$ko_id else
                if ("KEGG" %in% names(annot_all)) annot_all$KEGG else NA_character_
for (col in c("Domain", "full_classification", "classification_level"))
  if (!col %in% names(annot_all)) annot_all[[col]] <- NA_character_

target_tx <- unique(target_orfs$SEQ_ID)
neighbours <- annot_all |>
  filter(SEQ_ID %in% target_tx) |>
  distinct(SEQ_ID, SequenceID, seed_ortholog, ko, Domain, full_classification, classification_level) |>
  mutate(seed_taxid = str_extract(seed_ortholog, "^[0-9]+"),
         seed_gene  = str_remove(seed_ortholog, "^[0-9]+\\.")) |>
  left_join(seed_lin, by = "seed_taxid") |>
  mutate(seed_type = seed_type_of(seed_domain, seed_kingdom, seed_gene),
         is_target = SequenceID %in% target_orfs$SequenceID,
         orf_n     = as.integer(str_extract(SequenceID, "(?<=\\.p)[0-9]+$")))
rm(annot_all); invisible(gc())
log_msg("Domains in the annotation used for B: ",
        paste(names(table(neighbours$Domain, useNA = "ifany")), collapse = ", "))

# Verdict uses the neighbours' SEED orthologs only (an unseeded neighbour is
# "unannotated"; its taxonomy call is the same transcript's and says nothing new).
# Neighbours are summarised per SequenceID first, so an ORF with several KOs
# counts once.
tgt_tx_info <- target_orfs |>
  summarise(target_kos    = paste(sort(unique(ko_id)), collapse = "; "),
            n_target_orfs = n_distinct(SequenceID),
            across(c(cur_group, lineage, tx_length, spades_cov, trinity_path_segments, assembler), first),
            .by = SEQ_ID)                                   # one row per transcript
B_tx <- neighbours |>
  filter(!is_target) |>
  summarise(seed_type = paste(sort(unique(seed_type)), collapse = "; "), .by = c(SEQ_ID, SequenceID)) |>
  summarise(n_neighbours   = n_distinct(SequenceID),
            neighbour_seed = paste(sort(unique(unlist(str_split(seed_type, "; ")))), collapse = "; "),
            .by = SEQ_ID) |>
  right_join(tgt_tx_info, by = "SEQ_ID") |>
  mutate(n_neighbours   = coalesce(n_neighbours, 0L),
         neighbour_seed = coalesce(neighbour_seed, ""),
         verdict = case_when(
           n_neighbours == 0 & n_target_orfs > 1                  ~ "only prokaryote-matched ORFs (operon-like)",
           n_neighbours == 0                                      ~ "single ORF: uninformative",
           str_detect(neighbour_seed, "protist|animal/plant/fungal") ~ "eukaryotic neighbour: HGT or chimera candidate",
           str_detect(neighbour_seed, "prokaryote")               ~ "prokaryotic neighbour(s): bacterial transcript",
           TRUE                                                   ~ "neighbours unannotated"),
         B_score = case_when(str_detect(verdict, "^eukaryotic")              ~ 1,
                             str_detect(verdict, "^prokaryotic|operon-like") ~ 0,
                             TRUE                                            ~ NA_real_),
         # many Trinity path segments or a long transcript = chimera risk; check
         # read coverage across the join (step E) before trusting B = 1
         chimera_watch = coalesce(tx_length > 3000, FALSE) | coalesce(trinity_path_segments > 5, FALSE))
log_out("B verdicts (target transcripts)", count(B_tx, verdict, B_score))

# ==============================================================================
# C. Host co-variation across vent units, per lineage x KO
# ==============================================================================
# Unit = sample unit (replicates averaged); expression = share of the unit's
# protist KO-mapped TPM (same basis as 05/06), so depth does not drive the
# correlations. Vent units only.
vent_units <- units |> filter(habitat3 == "Vent") |> pull(unit) |> unique()
log_msg(length(vent_units), " vent units used in C.")

rho <- function(x, y) suppressWarnings(cor(x, y, method = "spearman"))

empty_C <- tibble(cur_L4 = character(), ko_id = character(), main_phylum = character(),
                  n_units_detected = integer(), top_site = character(), top_site_share = double(),
                  rho_host = double(), p_host = double(), rho_bact = double(), p_bact = double(),
                  rho_host_vs_bact = double(), p_host_bh = double(), p_bact_bh = double(),
                  pct_rank_vs_host_genes = double(), reading = character(), C_score = double())

if (length(vent_units) < MIN_VENT_UNITS_C) {
  log_msg("WARNING: only ", length(vent_units), " vent units; step C skipped.")
  C_cor <- empty_C
} else {
  ue_orf <- unit_expression(paired |> left_join(select(orf_seed, SequenceID, seed_type, seed_phylum),
                                                by = "SequenceID"),
                            by = c("cur_L4", "SequenceID", "ko_id", "seed_type", "seed_phylum"))
  check_cols(ue_orf, c("unit", "share"), "unit_expression() output")
  share_wide <- function(df, feature) {
    df |> filter(unit %in% vent_units) |>
      summarise(share = sum(share), .by = c(unit, all_of(feature))) |>
      complete(unit = vent_units, nesting(!!!syms(feature)), fill = list(share = 0))
  }

  # (i) feature = one KO's prokaryote-matched ORFs in one lineage;
  # (ii) host = that lineage's protist-matched ORFs (ordinary host genes);
  # (iii) bact = ORFs matched to the feature's main bacterial phylum in all OTHER
  #      lineages (own lineage left out): the same bacterial signal arriving under
  #      other protist names.
  feat_phylum <- target_orfs |>
    summarise(tpm = sum(tpm_total), .by = c(cur_L4, ko_id, seed_phylum)) |>
    slice_max(tpm, n = 1, by = c(cur_L4, ko_id), with_ties = FALSE) |>
    select(cur_L4, ko_id, main_phylum = seed_phylum)

  C_target <- ue_orf |> filter(seed_type %in% "prokaryote") |> share_wide(c("cur_L4", "ko_id"))
  C_keep   <- C_target |> summarise(n_det = sum(share > 0), .by = c(cur_L4, ko_id)) |>
    filter(n_det >= MIN_UNITS_C)
  C_target <- semi_join(C_target, C_keep, by = c("cur_L4", "ko_id")) |>
    left_join(feat_phylum, by = c("cur_L4", "ko_id"))
  log_msg(nrow(C_keep), " lineage x KO features detected in >= ", MIN_UNITS_C, " vent units (tested in C).")

  if (!nrow(C_keep)) {
    C_cor <- empty_C
  } else {
    tgt_lin <- unique(C_target$cur_L4)
    C_host <- ue_orf |> filter(cur_L4 %in% tgt_lin, seed_type %in% "protist") |>
      share_wide("cur_L4") |> rename(host = share)
    phy_lin <- ue_orf |> filter(seed_type %in% "prokaryote") |>
      rename(main_phylum = seed_phylum) |>
      summarise(phy_in_lin = sum(share), .by = c(unit, cur_L4, main_phylum))
    phy_all <- summarise(phy_lin, phy_total = sum(phy_in_lin), .by = c(unit, main_phylum))
    C_bact <- distinct(C_target, unit, cur_L4, main_phylum) |>
      left_join(phy_all, by = c("unit", "main_phylum")) |>
      left_join(phy_lin, by = c("unit", "cur_L4", "main_phylum")) |>
      transmute(unit, cur_L4, main_phylum,
                bact = coalesce(phy_total, 0) - coalesce(phy_in_lin, 0))

    C_tab <- C_target |>
      left_join(C_host, by = c("unit", "cur_L4")) |>
      left_join(C_bact, by = c("unit", "cur_L4", "main_phylum")) |>
      mutate(across(c(host, bact), \(x) coalesce(x, 0)),
             site = site_of(unit))

    # Spearman with a permutation p. One seeded permutation matrix is reused for
    # every feature: Spearman = Pearson on ranks, so all permuted rhos for a
    # feature come from one cor() call.
    set.seed(params$seed)
    n_u  <- length(vent_units)
    PERM <- t(replicate(N_PERM, sample(n_u)))
    perm_p <- function(x, y) {
      if (length(x) != n_u) return(NA_real_)
      rx <- rank(x); ry <- rank(y)
      obs <- suppressWarnings(cor(rx, ry)); if (is.na(obs)) return(NA_real_)
      null <- suppressWarnings(cor(t(matrix(rx[PERM], nrow = nrow(PERM))), ry))
      (1 + sum(abs(null) >= abs(obs), na.rm = TRUE)) / (nrow(PERM) + 1)
    }

    C_cor <- C_tab |>
      arrange(cur_L4, ko_id, unit) |>
      summarise(main_phylum      = first(main_phylum),
                n_units_detected = sum(share > 0),
                top_site         = site[which.max(share)],
                top_site_share   = safe_div(max(share), sum(share)),
                rho_host  = rho(share, host),  p_host = perm_p(share, host),
                rho_bact  = rho(share, bact),  p_bact = perm_p(share, bact),
                # host and bacterial signals can co-vary themselves (both peak at
                # the same vent units); when this is high, C cannot separate them.
                rho_host_vs_bact = rho(host, bact),
                .by = c(cur_L4, ko_id)) |>
      mutate(across(c(p_host, p_bact), \(p) p.adjust(p, "BH"), .names = "{.col}_bh"))

    # Reference: how do ORDINARY host genes of the same lineage co-vary with the
    # rest of the lineage? (leave-one-KO-out)
    C_ref <- ue_orf |>
      filter(cur_L4 %in% tgt_lin, seed_type %in% "protist") |>
      share_wide(c("cur_L4", "ko_id")) |>
      left_join(C_host, by = c("unit", "cur_L4")) |>
      mutate(host_minus = coalesce(host, 0) - share) |>
      summarise(n_det = sum(share > 0), rho = rho(share, host_minus), .by = c(cur_L4, ko_id)) |>
      filter(n_det >= MIN_UNITS_C, !is.na(rho))
    ref_by_lin <- split(C_ref$rho, C_ref$cur_L4)

    C_cor <- C_cor |>
      mutate(pct_rank_vs_host_genes = map2_dbl(cur_L4, rho_host, \(l, r) {
               ref <- ref_by_lin[[l]]
               if (is.null(ref) || !length(ref) || is.na(r)) NA_real_ else mean(ref <= r)
             }),
             reading = case_when(
               coalesce(rho_host_vs_bact > CONFOUND_RHO, FALSE)                   ~ "host and bacterial signals confounded",
               coalesce(rho_bact > rho_host & p_bact_bh <= .05, FALSE)            ~ "tracks same phylum in other lineages",
               coalesce(pct_rank_vs_host_genes >= .05 & rho_host > 0, FALSE)      ~ "behaves like a host gene",
               coalesce(top_site_share > .8, FALSE)                               ~ "single-site spike",
               TRUE                                                               ~ "unresolved"),
             C_score = if_else(is.na(rho_host) | is.na(rho_bact) |
                                 coalesce(rho_host_vs_bact > CONFOUND_RHO, FALSE),
                               NA_real_, (rho_host - rho_bact + 2) / 4))
  }
}
log_out("C readings (lineage x KO features)", count(C_cor, reading))

# ==============================================================================
# Outputs
# ==============================================================================
# 1. gene table: one row per lineage x KO (prokaryote-matched ORFs only)
B_feat <- distinct(target_orfs, cur_L4, ko_id, SEQ_ID) |>
  left_join(select(B_tx, SEQ_ID, B_score, chimera_watch), by = "SEQ_ID") |>
  summarise(B_n_informative          = sum(!is.na(B_score)),
            B_n_eukaryotic_neighbour = sum(B_score %in% 1),
            B_n_bacterial_transcript = sum(B_score %in% 0),
            B_n_chimera_watch        = sum(chimera_watch, na.rm = TRUE),
            B_score                  = safe_mean(B_score),
            .by = c(cur_L4, ko_id))

prok_gene <- A_lineage_ko |>
  left_join(select(A_lineage, cur_L4, A_score), by = "cur_L4") |>
  left_join(B_feat, by = c("cur_L4", "ko_id")) |>
  left_join(select(C_cor, cur_L4, ko_id, main_phylum, n_units_detected, top_site,
                   rho_host, p_host_bh, rho_bact, p_bact_bh, rho_host_vs_bact,
                   pct_rank_vs_host_genes, C_reading = reading, C_score),
            by = c("cur_L4", "ko_id")) |>
  relocate(A_score, B_score, C_score, .after = ko_id) |>
  arrange(cur_group, lineage, desc(tpm_total))
stopifnot(!anyDuplicated(prok_gene[c("cur_L4", "ko_id")]))
write_csv(prok_gene, file.path(OUT, "prok_gene_by_lineage.csv"))

# 2. lineage table: one row per lineage
B_lin <- distinct(target_orfs, cur_L4, SEQ_ID) |>
  left_join(select(B_tx, SEQ_ID, B_score), by = "SEQ_ID") |>
  summarise(B_n_informative          = sum(!is.na(B_score)),
            B_n_eukaryotic_neighbour = sum(B_score %in% 1),
            B_n_bacterial_transcript = sum(B_score %in% 0),
            B_score                  = safe_mean(B_score),
            .by = cur_L4)
C_lin <- C_cor |>
  left_join(select(A_lineage_ko, cur_L4, ko_id, tpm_total), by = c("cur_L4", "ko_id")) |>
  summarise(C_n_tested          = n(),
            C_n_scored          = sum(!is.na(C_score)),
            C_n_host_like       = sum(reading == "behaves like a host gene"),
            C_n_tracks_bacteria = sum(reading == "tracks same phylum in other lineages"),
            C_n_confounded      = sum(reading == "host and bacterial signals confounded"),
            C_score             = safe_wmean(C_score, tpm_total),   # TPM-weighted over KOs
            .by = cur_L4)
prok_lineage <- A_lineage |>
  left_join(B_lin, by = "cur_L4") |>
  left_join(C_lin, by = "cur_L4") |>
  relocate(A_score, B_score, C_score, .after = lineage) |>
  arrange(desc(A_score), desc(n_prok_orfs))
stopifnot(!anyDuplicated(prok_lineage$cur_L4))
write_csv(prok_lineage, file.path(OUT, "prok_lineage_summary.csv"))

# 3. ORF detail: every ORF on every target transcript (targets and neighbours)
prok_orf <- neighbours |>
  select(SEQ_ID, SequenceID, orf_n, is_target, ko, seed_ortholog, seed_type,
         seed_domain, seed_phylum, seed_genus, seed_name, Domain, classification_level) |>
  distinct() |>
  left_join(distinct(target_orfs, SequenceID, cur_group, lineage, tpm_total, n_units,
                     n_vent_units, vent_tpm_share, top_site, top_site_share,
                     classification, max_pid, conflict, focal_gene),
            by = "SequenceID", relationship = "many-to-many") |>
  left_join(select(B_tx, SEQ_ID, tx_length, spades_cov, trinity_path_segments,
                   assembler, B_verdict = verdict, B_score, chimera_watch), by = "SEQ_ID") |>
  arrange(lineage, SEQ_ID, orf_n)
write_csv(prok_orf, file.path(OUT, "prok_orf_detail.csv"))

# ==============================================================================
# Figures
# ==============================================================================
# Main: lineage-by-lineage comparison of A, B, C. Each panel is its own 0-1
# scale (read separately; not combined). Point size = the evidence behind it.
SCORE_LABS <- c(A_score = "A\n0 shared bacteria\n1 lineage-specific",
                B_score = "B\n0 bacterial transcript\n1 protist-encoded",
                C_score = "C\n0 tracks bacteria\n1 tracks host")
fig_dat <- prok_lineage |>
  filter(n_prok_orfs >= MIN_PROK_ORFS_FIG)
log_msg(sum(prok_lineage$n_prok_orfs > 0 & prok_lineage$n_prok_orfs < MIN_PROK_ORFS_FIG),
        " lineages with 1-", MIN_PROK_ORFS_FIG - 1, " prokaryote-matched ORFs left out of the figure (still in the table).")
if (nrow(fig_dat)) {
  fig_dat <- fig_dat |>
    mutate(lineage = fct_reorder(lineage, coalesce(A_score, -1))) |>
    pivot_longer(c(A_score, B_score, C_score), names_to = "score", values_to = "value") |>
    mutate(n_evidence = case_when(score == "A_score" ~ n_prok_orfs,
                                  score == "B_score" ~ B_n_informative,
                                  TRUE               ~ C_n_scored),
           # evidence in bins, so A (hundreds of ORFs) and B/C (a few) share one legend
           evidence = cut(n_evidence, c(0, 2, 9, 99, Inf), labels = c("1-2", "3-9", "10-99", "100+")),
           score = factor(SCORE_LABS[score], levels = SCORE_LABS)) |>
    filter(!is.na(value))
  n_lin <- n_distinct(paste(fig_dat$cur_group, fig_dat$lineage))
  fig_abc <- ggplot(fig_dat, aes(x = value, y = lineage)) +
    geom_vline(xintercept = 0.5, linetype = 2, colour = "grey60") +
    geom_point(aes(size = evidence), colour = "grey15", alpha = .85) +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, .5, 1), labels = c("0", "0.5", "1")) +
    scale_size_manual(values = c(`1-2` = 1, `3-9` = 2, `10-99` = 3.2, `100+` = 4.5), drop = FALSE,
                      name = "Evidence (n)\nA: matched ORFs\nB: informative transcripts\nC: scored KOs") +
    facet_grid(cur_group ~ score, scales = "free_y", space = "free_y", switch = "y") +
    labs(x = "Score (each panel read on its own; dashed line = 0.5)", y = NULL) +
    theme_bw(base_size = 10) +
    theme(strip.placement = "outside",
          strip.text.y.left = element_text(angle = 0, hjust = 1, size = 8),
          strip.text.x = element_text(size = 8.5, lineheight = .9),
          strip.background = element_rect(fill = "grey92", colour = NA),
          panel.grid.minor = element_blank(), panel.spacing.y = unit(2, "pt"))
  ggsave(file.path(OUT, "prok_lineage_ABC_scores.png"), fig_abc,
         width = 11, height = min(48, 2.5 + 0.2 * n_lin), dpi = 200, limitsize = FALSE)
}

# Diagnostic for C: each lineage x KO, rho with host genes vs rho with the same
# bacterial phylum in other lineages. Above the diagonal = more bacterial.
if (nrow(C_cor) && any(!is.na(C_cor$rho_host) & !is.na(C_cor$rho_bact))) {
  fig_c <- C_cor |>
    mutate(lineage = fct_lump_n(taxon_label(cur_L4), 11, w = n_units_detected)) |>
    filter(!is.na(rho_host), !is.na(rho_bact)) |>
    ggplot(aes(x = rho_host, y = rho_bact, colour = top_site_share)) +
    geom_abline(linetype = 2, colour = "grey60") +
    geom_point(size = 1.6, alpha = .8) +
    scale_colour_viridis_c(limits = c(0, 1), name = "Share in top\nvent unit") +
    coord_equal(xlim = c(-1, 1), ylim = c(-1, 1)) +
    facet_wrap(~ lineage, ncol = 4) +
    labs(x = "Spearman rho with same-lineage host genes",
         y = "Spearman rho with same bacterial phylum, other lineages") +
    theme_bw(base_size = 10)
  ggsave(file.path(OUT, "C_host_vs_bacterial_covariation.png"), fig_c, width = 10, height = 9, dpi = 200)
}

log_msg("Wrote prok_lineage_summary.csv, prok_gene_by_lineage.csv, prok_orf_detail.csv, ",
        "prok_lineage_ABC_scores.png, C_host_vs_bacterial_covariation.png, run_log.txt and ids/ to ", OUT)
capture.output(sessionInfo(), file = LOG, append = TRUE)
