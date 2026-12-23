# prok_origin_ABC.R  (v2, all prokaryote-seeded ORFs) -- steps A-C of the
# prokaryote-origin plan (v2, 2026-12-02)
# 2026-12-18: replaces v1 (six Excavata genes); v1 backup in
# scripts/_to_delete/backup_prok_origin_2026-12-18/.
# Read-only on the repo: writes only to output-tables/prok_origin/.
#
# Question: are the prokaryote-type genes on protist-assigned transcripts from
# horizontal gene transfer (HGT), symbionts, or contamination/carry-through?
#
# TARGETS (v2): every ORF in paired_L4 (eukaryote-assigned, KO-annotated) whose
# eggNOG seed ortholog comes from a bacterial or archaeal genome, in ANY lineage.
#   "Prokaryote-seeded" = the NCBI lineage of the seed-ortholog taxid is Bacteria
#   or Archaea (taxizedb), or the seed gene id has the MAG form ABCD12345678_gene123.
#   05_pairs.qmd uses a hand list of 14 taxids instead; A_definition_check.csv
#   reports how far the two definitions disagree.
# The six Excavata energy genes from v1 are kept as a `focal` flag.
#
#   A. Taxonomy conflict per ORF + prokaryote-seeded share per lineage.
#   B. Same-transcript neighbours: other ORFs (.p2, .p3 ...) on the same
#      transcript, from the UNFILTERED annotation (all domains, KO or not).
#   C. Host co-variation across the 13 vent units, per lineage x KO: does the
#      feature track its assigned host lineage like an ordinary host gene, or
#      the same bacterial phylum's signal in OTHER lineages, or one site?
#
# Inputs (all already in the repo):
#   data/processed/paired_L4.RData                (load_paired())
#   data/processed/long_frenemies_annot_tax.RData (`long_frenemies_annot`, all domains; B)
#   data/external/seed_taxid_lineage.csv          (built here once with taxizedb; see A0)
#
# Run from the project root:  Rscript scripts/prok_origin_ABC.R

source(if (file.exists("_setup.R")) "_setup.R" else "scripts/_setup.R")

OUT <- "output-tables/prok_origin"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

paired <- load_paired()
units  <- unit_table(paired)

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
MIN_UNITS_C  <- 3      # a lineage x KO feature must be detected in >= 3 vent units to test in C

# 05_pairs.qmd's hand list, copied so the two definitions can be compared (A).
PROK_TAXIDS_05 <- c("572480", "944547", "367737", "944546", "267747", "929558", "1165841",
                    "525898", "387093", "563040", "749222", "598659", "709032", "326298")
MAG_GENE <- "^[A-Z]{4}[0-9]{8}_gene[0-9]+$"

# Transcript id = ORF id without the TransDecoder ".pN" suffix (as SEQ_ID in 01).
transcript_id <- function(orf) str_remove(orf, "\\.p[0-9]+$")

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

if (!file.exists(SEED_LIN_PATH)) {
  stopifnot(requireNamespace("taxizedb", quietly = TRUE))   # install.packages("taxizedb")
  taxizedb::db_download_ncbi()                               # once; cached by taxizedb
  ids <- sort(unique(na.omit(all_seed$seed_taxid)))
  cls <- taxizedb::classification(ids, db = "ncbi")
  pick_rank <- function(df, r) { x <- df$name[df$rank == r]; if (length(x)) x[1] else NA_character_ }
  seed_lin <- imap(cls, \(df, id) {
    if (!is.data.frame(df)) return(tibble(seed_taxid = id))
    tibble(seed_taxid = id,
           seed_domain = coalesce(pick_rank(df, "superkingdom"), pick_rank(df, "domain")),
           seed_kingdom = pick_rank(df, "kingdom"),
           seed_phylum = pick_rank(df, "phylum"),
           seed_tax_class = pick_rank(df, "class"),
           seed_genus  = pick_rank(df, "genus"),
           seed_name   = tail(df$name, 1))
  }) |> list_rbind()
  write_csv(seed_lin, SEED_LIN_PATH)
}
seed_lin <- read_csv(SEED_LIN_PATH, col_types = cols(.default = "c")) |>
  rename(any_of(c(seed_tax_class = "seed_class")))          # v1 cache used seed_class

seed_type_of <- function(domain, kingdom, gene) {
  case_when(domain %in% c("Bacteria", "Archaea")               ~ "prokaryote",
            str_detect(gene, MAG_GENE)                         ~ "prokaryote",
            kingdom %in% c("Metazoa", "Fungi", "Viridiplantae") ~ "animal/plant/fungal",
            domain == "Eukaryota"                               ~ "protist",
            TRUE                                                ~ "unknown")
}

orf_seed <- all_seed |>
  left_join(seed_lin, by = "seed_taxid") |>
  mutate(seed_type = seed_type_of(seed_domain, seed_kingdom, seed_gene),
         prok_05   = seed_taxid %in% PROK_TAXIDS_05 | str_detect(seed_gene, MAG_GENE),
         # MAG-form genes or unplaced taxids: prokaryotic, but no phylum to name
         seed_phylum = if_else(seed_type == "prokaryote" &
                                 (is.na(seed_phylum) | !seed_domain %in% c("Bacteria", "Archaea")),
                               "unresolved prokaryote", seed_phylum))

# ==============================================================================
# A. Taxonomy conflict + prokaryote-seeded share per lineage
# ==============================================================================
orf_expr <- paired |>
  summarise(tpm_total  = sum(scaledTPM),
            n_units    = n_distinct(sample_unit),
            n_vent_units = n_distinct(sample_unit[habitat3 == "Vent"]),
            units      = paste(sort(unique(str_extract(sample_unit, "[^_]+$"))), collapse = ", "),
            vent_tpm_share = sum(scaledTPM[habitat3 == "Vent"]) / sum(scaledTPM),
            # site-neutral concentration: share of the ORF's TPM in its single top site
            top_site = { s <- tapply(scaledTPM, str_extract(sample_unit, "[^_]+$"), sum); names(s)[which.max(s)] },
            top_site_share = { s <- tapply(scaledTPM, str_extract(sample_unit, "[^_]+$"), sum); max(s) / sum(s) },
            .by = c(SequenceID, SEQ_ID, ko_id, cur_group, cur_L4, classification_level,
                    classification, max_pid))

orf_all <- orf_expr |>
  left_join(select(orf_seed, SequenceID, seed_ortholog, seed_taxid, seed_name, seed_domain,
                   seed_phylum, seed_genus, seed_type, prok_05), by = "SequenceID") |>
  mutate(lineage = taxon_label(cur_L4),
         prok    = seed_type == "prokaryote")

target_orfs <- orf_all |>
  filter(prok) |>
  left_join(FOCAL, by = c("cur_group", "ko_id")) |>
  mutate(focal = !is.na(focal_gene))
target_orfs <- target_orfs |>
  left_join(parse_transcript(unique(target_orfs$SEQ_ID)), by = "SEQ_ID") |>
  # a genus/species-level eukaryote call on a prokaryote-seeded ORF is the sharpest conflict
  mutate(conflict = if_else(classification_level %in% c("genus", "species"),
                            "strong (genus/species euk call)", "coarse euk call")) |>
  arrange(cur_group, lineage, ko_id, desc(tpm_total))
message(n_distinct(target_orfs$SequenceID), " prokaryote-seeded ORFs on ",
        n_distinct(target_orfs$SEQ_ID), " transcripts in ",
        n_distinct(target_orfs$cur_L4), " lineages; focal (v1) ORFs: ",
        sum(target_orfs$focal), " (77 on 2026-12-16)")

write_csv(target_orfs, file.path(OUT, "A_prok_orf_taxonomy_conflict.csv"))

# Per lineage: how much of what is assigned to it is prokaryote-seeded? A lineage
# where most ORFs and TPM are prokaryote-seeded is a contamination suspect as a
# whole (e.g. xenic-culture reference transcriptomes), not a gene-by-gene HGT case.
top_k <- function(x, k = 3) { t <- sort(table(x), decreasing = TRUE); paste(head(names(t), k), collapse = "; ") }
A_lineage <- orf_all |>
  summarise(n_orfs          = n_distinct(SequenceID),
            n_prok_orfs     = n_distinct(SequenceID[prok]),
            share_prok_orfs = n_prok_orfs / n_orfs,
            share_prok_tpm  = sum(tpm_total[prok]) / sum(tpm_total),
            share_campy_tpm = sum(tpm_total[seed_phylum %in% "Campylobacterota"]) / sum(tpm_total),
            n_prok_kos      = n_distinct(ko_id[prok]),
            .by = c(cur_group, cur_L4, lineage))

# --- Lineage association score (0-1) -------------------------------------------
# Are the bacteria matched by this lineage's ORFs SPECIFIC to this lineage, or do
# the same bacteria turn up at the same rate under every other protist name?
#   1. top3_phyla = the 3 bacterial/archaeal phyla with the most prokaryote-matched
#      ORFs in the lineage.
#   2. share_top3_lineage = share of the lineage's ORFs matching those 3 phyla.
#      share_top3_other   = share of all OTHER lineages' ORFs matching the same 3 phyla.
#      share_diff         = lineage minus other (the excess).
#   3. association_score  = share_top3_lineage / (share_top3_lineage + share_top3_other)
#        ~1   = these bacteria are concentrated in this lineage -> lineage-specific
#               association: symbiont or HGT (or a contaminated reference
#               transcriptome for this lineage; see share_prok_orfs)
#        0.5  = same rate as everywhere else -> environmental carry-through /
#               contamination shared across the whole data set
#        <0.5 = rarer here than elsewhere
#   Fisher's exact test (lineage vs all other lineages, top-3-phyla ORFs vs rest)
#   says whether the excess is more than chance; BH across lineages.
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
  mutate(n_other = n_orf_all - n_orfs,
         share_top3_lineage = n_top3 / n_orfs,
         share_top3_other   = n_top3_other / n_other,
         share_diff         = share_top3_lineage - share_top3_other,
         association_score  = share_top3_lineage / (share_top3_lineage + share_top3_other),
         assoc_p = pmap_dbl(list(n_top3, n_orfs, n_top3_other, n_other), \(a, n1, b, n2)
                     fisher.test(matrix(c(a, n1 - a, b, n2 - b), 2, byrow = TRUE))$p.value),
         assoc_p_bh = p.adjust(assoc_p, "BH")) |>
  select(-n_orfs, -n_other)

A_lineage <- A_lineage |>
  left_join(A_assoc, by = "cur_L4") |>
  arrange(desc(association_score))
write_csv(A_lineage, file.path(OUT, "A_lineage_prok_share.csv"))

# Per lineage x KO (the unit C tests), and by seed phylum / genus.
A_lineage_ko <- target_orfs |>
  summarise(n_orfs = n(), n_transcripts = n_distinct(SEQ_ID),
            vent_tpm_share = weighted.mean(vent_tpm_share, tpm_total),  # before tpm_total is summed
            top_site_share = weighted.mean(top_site_share, tpm_total),
            tpm_total = sum(tpm_total),
            seed_phyla  = top_k(seed_phylum),
            seed_genera = top_k(seed_genus),
            max_vent_units = max(n_vent_units),
            median_tx_len = median(tx_length, na.rm = TRUE),
            focal_gene = first(focal_gene),
            .by = c(cur_group, lineage, cur_L4, ko_id)) |>
  arrange(desc(tpm_total))
A_by_seed <- count(target_orfs, seed_domain, seed_phylum, seed_genus, sort = TRUE)
write_csv(A_lineage_ko, file.path(OUT, "A_lineage_ko_prok.csv"))
write_csv(A_by_seed,    file.path(OUT, "A_summary_seed_genus.csv"))

# Definition check: lineage-based (this script) vs 05's 14-taxid list.
A_def <- orf_all |>
  summarise(n_orfs = n_distinct(SequenceID), tpm = sum(tpm_total), .by = c(prok, prok_05)) |>
  mutate(share_tpm = tpm / sum(tpm))
write_csv(A_def, file.path(OUT, "A_definition_check.csv"))
print(A_def)

# ID lists for the sequence steps (D-H, prok_origin_DH.sh).
# Controls: protist-seeded transcripts from the SAME lineages, as many per lineage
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
# For trees (G): the most-expressed transcript per lineage x KO keeps the gene
# tree count manageable.
tree_tx <- target_orfs |> slice_max(tpm_total, n = 1, by = c(cur_L4, ko_id), with_ties = FALSE)

writeLines(unique(target_orfs$SEQ_ID),     file.path(OUT, "ids_target_transcripts.txt"))
writeLines(unique(target_orfs$SequenceID), file.path(OUT, "ids_target_orfs.txt"))
writeLines(unique(ctrl_tx$SEQ_ID),         file.path(OUT, "ids_control_transcripts.txt"))
writeLines(unique(tree_tx$SequenceID),     file.path(OUT, "ids_tree_orfs_top_per_lineage_ko.txt"))
write_csv(distinct(target_orfs, SequenceID, SEQ_ID, ko_id, lineage, seed_phylum, focal_gene),
          file.path(OUT, "ids_target_orf_info.csv"))

# ==============================================================================
# B. Same-transcript neighbours (needs the unfiltered annotation)
# ==============================================================================
# paired_L4 holds only eukaryote-assigned ORFs with a KO, so a bacterial or
# un-annotated neighbour ORF would be invisible there. `long_frenemies_annot`
# in the handoff RData is the pre-filter table (all domains, KO or not).
e <- new.env(parent = emptyenv())
load(HANDOFF_PATH, envir = e)
if (!exists("long_frenemies_annot", envir = e))
  stop("long_frenemies_annot not in ", HANDOFF_PATH, ". Use the HPRC TaxonomicAndFunctionalAnnotations.csv instead (01).")
annot_all <- e$long_frenemies_annot
rm(e); gc()

annot_orf <- annot_all |>
  rename(any_of(c(ko = "ko_id", ko = "KEGG"))) |>
  distinct(SEQ_ID, SequenceID, seed_ortholog, ko, Domain, full_classification, classification_level)
rm(annot_all); gc()
message("Domains in the unfiltered annotation: ",
        paste(names(table(annot_orf$Domain, useNA = "ifany")), collapse = ", "))

target_tx <- unique(target_orfs$SEQ_ID)

neighbours <- annot_orf |>
  filter(SEQ_ID %in% target_tx) |>
  mutate(seed_taxid = str_extract(seed_ortholog, "^[0-9]+"),
         seed_gene  = str_remove(seed_ortholog, "^[0-9]+\\.")) |>
  left_join(seed_lin, by = "seed_taxid") |>
  mutate(seed_type = seed_type_of(seed_domain, seed_kingdom, seed_gene),
         is_target = SequenceID %in% target_orfs$SequenceID,
         orf_n     = as.integer(str_extract(SequenceID, "(?<=\\.p)[0-9]+$")))

# Verdict uses the neighbours' SEED orthologs only. The taxonomy Domain of a
# neighbour is the same transcript's call and cannot say anything independent,
# so an unseeded neighbour counts as unannotated, not as eukaryotic (fix of v1).
tgt_tx_info <- target_orfs |>
  summarise(target_kos = paste(sort(unique(ko_id)), collapse = "; "),
            n_target_orfs = n_distinct(SequenceID),
            .by = c(SEQ_ID, cur_group, lineage, tx_length, trinity_path_segments, assembler))
B_tx <- neighbours |>
  summarise(n_orfs           = n_distinct(SequenceID),
            n_neighbours     = n_distinct(SequenceID[!is_target]),
            neighbour_seed   = paste(sort(unique(seed_type[!is_target])), collapse = "; "),
            neighbour_domain = paste(sort(unique(na.omit(Domain[!is_target]))), collapse = "; "),
            neighbour_kos    = paste(sort(unique(na.omit(ko[!is_target]))), collapse = "; "),
            .by = SEQ_ID) |>
  right_join(tgt_tx_info, by = "SEQ_ID") |>
  mutate(n_orfs = coalesce(n_orfs, n_target_orfs), n_neighbours = coalesce(n_neighbours, 0L),
         neighbour_seed = coalesce(neighbour_seed, ""),
         verdict = case_when(
           n_neighbours == 0 & n_target_orfs > 1               ~ "only prokaryote-seeded ORFs (operon-like)",
           n_neighbours == 0                                   ~ "single ORF: uninformative",
           str_detect(neighbour_seed, "protist|animal/plant/fungal") ~ "eukaryotic neighbour: HGT or chimera candidate",
           str_detect(neighbour_seed, "prokaryote")            ~ "prokaryotic neighbour(s): symbiont/contaminant transcript",
           TRUE                                                ~ "neighbours unannotated"))
# Operon check: sox/nap/cco genes sit in operons in Campylobacterota. A bacterial
# polycistronic transcript carries >1 ORF with prokaryotic seeds.
write_csv(neighbours, file.path(OUT, "B_same_transcript_orfs.csv"))
write_csv(B_tx, file.path(OUT, "B_transcript_verdict.csv"))
B_by_lineage <- count(B_tx, cur_group, lineage, verdict) |>
  pivot_wider(names_from = verdict, values_from = n, values_fill = 0)
write_csv(B_by_lineage, file.path(OUT, "B_verdict_by_lineage.csv"))
print(count(B_tx, verdict))

# Chimera flag: many Trinity path segments = many de Bruijn nodes joined;
# check coverage along these in step E.
B_chimera_watch <- filter(B_tx, tx_length > 3000 | trinity_path_segments > 5)
write_csv(B_chimera_watch, file.path(OUT, "B_long_or_multi_segment_transcripts.csv"))

# ==============================================================================
# C. Host co-variation across vent units, per lineage x KO
# ==============================================================================
# Unit = sample unit (replicates averaged); expression = share of the unit's
# protist KO-mapped TPM (same basis as 05/06), so depth does not drive the
# correlations. Vent units only (13).
vent_units <- units |> filter(habitat3 == "Vent") |> pull(unit)

ue_orf <- unit_expression(paired |> left_join(select(orf_seed, SequenceID, seed_type, seed_phylum),
                                              by = "SequenceID"),
                          by = c("cur_L4", "SequenceID", "ko_id", "seed_type", "seed_phylum"))
share_wide <- function(df, feature) {
  df |> filter(unit %in% vent_units) |>
    summarise(share = sum(share), .by = c(unit, all_of(feature))) |>
    complete(unit = vent_units, nesting(!!!syms(feature)), fill = list(share = 0))
}

# (i) feature = one KO's prokaryote-seeded ORFs in one lineage;
# (ii) host = that lineage's protist-seeded ORFs (ordinary host genes);
# (iii) bact = ORFs seeded by the feature's main bacterial phylum in all OTHER
#      lineages (leave-own-lineage-out), i.e. the same bacterial signal arriving
#      under other protist names. Tracking (iii) over (ii) = carry-through.
feat_phylum <- target_orfs |>
  summarise(tpm = sum(tpm_total), .by = c(cur_L4, ko_id, seed_phylum)) |>
  slice_max(tpm, n = 1, by = c(cur_L4, ko_id), with_ties = FALSE) |>
  select(cur_L4, ko_id, main_phylum = seed_phylum)

C_target <- ue_orf |> filter(seed_type == "prokaryote") |> share_wide(c("cur_L4", "ko_id"))
C_keep   <- C_target |> summarise(n_det = sum(share > 0), .by = c(cur_L4, ko_id)) |>
  filter(n_det >= MIN_UNITS_C)
C_target <- semi_join(C_target, C_keep, by = c("cur_L4", "ko_id")) |>
  left_join(feat_phylum, by = c("cur_L4", "ko_id"))
tgt_lin  <- unique(C_target$cur_L4)

C_host <- ue_orf |> filter(cur_L4 %in% tgt_lin, seed_type == "protist") |>
  share_wide("cur_L4") |> rename(host = share)
phy_lin <- ue_orf |> filter(seed_type == "prokaryote") |>
  share_wide(c("cur_L4", "seed_phylum")) |> rename(main_phylum = seed_phylum, phy_in_lin = share)
phy_all <- phy_lin |> summarise(phy_total = sum(phy_in_lin), .by = c(unit, main_phylum))
C_bact  <- phy_lin |> filter(cur_L4 %in% tgt_lin) |>
  right_join(phy_all, by = c("unit", "main_phylum"), relationship = "many-to-many") |>
  transmute(unit, cur_L4, main_phylum, bact = phy_total - coalesce(phy_in_lin, 0))

C_tab <- C_target |>
  left_join(C_host, by = c("unit", "cur_L4")) |>
  left_join(C_bact, by = c("unit", "cur_L4", "main_phylum")) |>
  mutate(across(c(host, bact), \(x) coalesce(x, 0)),
         site = str_extract(unit, "[^_]+$"))
write_csv(C_tab, file.path(OUT, "C_vent_unit_shares.csv"))

# Spearman with a permutation p. One fixed permutation matrix (seeded) is reused
# for every feature: Spearman = Pearson on ranks, so B permuted rhos come from
# one cor() call.
set.seed(params$seed)
n_u  <- length(vent_units)
PERM <- t(replicate(params$permutations, sample(n_u)))
rho  <- function(x, y) suppressWarnings(cor(x, y, method = "spearman"))
perm_p <- function(x, y) {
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
            top_site_share   = max(share) / sum(share),
            rho_host  = rho(share, host),  p_host = perm_p(share, host),
            rho_bact  = rho(share, bact),  p_bact = perm_p(share, bact),
            # host and bacterial signals can co-vary themselves (both peak at
            # same vent units); when this is high, C cannot separate them.
            rho_host_vs_bact = rho(host, bact),
            occ_host_jaccard = sum(share > 0 & host > 0) / sum(share > 0 | host > 0),
            occ_bact_jaccard = sum(share > 0 & bact > 0) / sum(share > 0 | bact > 0),
            .by = c(cur_L4, ko_id)) |>
  mutate(across(c(p_host, p_bact), \(p) p.adjust(p, "BH"), .names = "{.col}_bh"),
         lineage = taxon_label(cur_L4)) |>
  left_join(distinct(target_orfs, cur_L4, ko_id, focal_gene), by = c("cur_L4", "ko_id"))

# Reference distribution: how do ORDINARY host genes of the same lineage
# co-vary with the rest of the lineage? (leave-one-KO-out). A feature whose
# rho_host sits inside this distribution behaves like a host gene.
C_ref <- ue_orf |>
  filter(cur_L4 %in% tgt_lin, seed_type == "protist") |>
  share_wide(c("cur_L4", "ko_id")) |>
  left_join(C_host, by = c("unit", "cur_L4")) |>
  mutate(host_minus = host - share) |>
  summarise(n_det = sum(share > 0), rho = rho(share, host_minus), .by = c(cur_L4, ko_id)) |>
  filter(n_det >= MIN_UNITS_C)

C_cor <- C_cor |>
  left_join(C_ref |> summarise(ref_rho_q05 = quantile(rho, .05, na.rm = TRUE),
                               ref_rho_median = median(rho, na.rm = TRUE),
                               ref_n_kos = n(), .by = cur_L4), by = "cur_L4") |>
  mutate(pct_rank_vs_host_genes = map2_dbl(cur_L4, rho_host, \(l, r)
           mean(C_ref$rho[C_ref$cur_L4 == l] <= r, na.rm = TRUE)),
         reading = case_when(
           rho_host_vs_bact > .7                         ~ "host and bacterial signals confounded",
           rho_bact > rho_host & p_bact_bh <= .05        ~ "tracks same phylum in other lineages",
           pct_rank_vs_host_genes >= .05 & rho_host > 0  ~ "behaves like a host gene",
           top_site_share > .8                           ~ "single-site spike",
           TRUE                                          ~ "unresolved"))
write_csv(C_cor, file.path(OUT, "C_host_covariation.csv"))
write_csv(C_ref, file.path(OUT, "C_reference_host_gene_rho.csv"))
C_by_lineage <- count(C_cor, lineage, reading) |>
  pivot_wider(names_from = reading, values_from = n, values_fill = 0)
write_csv(C_by_lineage, file.path(OUT, "C_reading_by_lineage.csv"))
print(C_by_lineage, n = Inf)

# Figure: each lineage x KO feature, rho with host genes vs rho with the same
# bacterial phylum in other lineages. Above the diagonal = more bacterial.
fig_c <- C_cor |>
  mutate(lineage = fct_lump_n(lineage, 11, w = n_units_detected)) |>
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

sessionInfo()
