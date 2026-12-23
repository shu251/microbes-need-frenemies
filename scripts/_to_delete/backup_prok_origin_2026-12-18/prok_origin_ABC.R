# prok_origin_ABC.R -- steps A-C of the prokaryote-origin plan (v2, 2026-12-02)
# DRAFT for Sarah's review (2026-12-16). Proposed home: scripts/extras/.
# Read-only on the repo: writes only to output-tables/prok_origin/.
#
# Question: are the prokaryote-type genes on protist-assigned transcripts
# (first targets: Excavata soxA, soxY, sqr, ppk2, ccoN, napA = 77 ORFs) from
# horizontal gene transfer (HGT), symbionts, or contamination/carry-through?
#
#   A. Taxonomy-conflict table: what the seed ortholog says vs what the
#      taxonomy call says, per ORF, plus a same-lineage control.
#   B. Same-transcript neighbours: other ORFs (.p2, .p3 ...) on the same
#      assembled transcript, from the UNFILTERED annotation (all domains, KO or not).
#   C. Host co-variation across the 13 vent units: does the flagged gene track
#      its assigned host lineage like an ordinary host gene does, or does it
#      track Campylobacterota / one site?
#
# Inputs (all already in the repo):
#   data/processed/paired_L4.RData               (load_paired())
#   data/processed/long_frenemies_annot_tax.RData (`long_frenemies_annot`, all domains; B and C-ii)
#   data/external/seed_taxid_lineage.csv         (built here once with taxizedb; see A0)
#
# Run from the project root:  Rscript scripts/extras/prok_origin_ABC.R

source(if (file.exists("_setup.R")) "_setup.R" else "scripts/_setup.R")

OUT <- "output-tables/prok_origin"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

paired <- load_paired()
units  <- unit_table(paired)

# --- target set ----------------------------------------------------------------
# KO ids checked against paired_L4 on 2026-12-16 (77 Excavata ORFs).
TARGET_KOS <- tribble(
  ~ko_id,   ~gene,
  "K17222", "soxA",
  "K17226", "soxY",
  "K17218", "sqr",
  "K22468", "ppk2",
  "K00404", "ccoN",
  "K02567", "napA")
TARGET_GROUP <- "Excavata"
SHRIMP_SITES <- c("ShrimpHole", "Lotsoshrimp", "Shrimpocalypse")   # Rimicaris sites in our set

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
# eggNOG seed_ortholog = "<NCBI taxid>.<gene>". The taxid is the source genome.
# taxizedb works offline from a local NCBI taxdump (~100 MB, one-time download).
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
           seed_class  = pick_rank(df, "class"),
           seed_genus  = pick_rank(df, "genus"),
           seed_name   = tail(df$name, 1))
  }) |> list_rbind()
  write_csv(seed_lin, SEED_LIN_PATH)
}
seed_lin <- read_csv(SEED_LIN_PATH, col_types = cols(.default = "c"))

# Same seed classes as 05 ("evidence of prokaryote origin"), but from the lineage
# instead of a hand list; MAG-form gene ids (ABCD12345678_gene123) count as prokaryotic.
seed_class_of <- function(domain, kingdom, gene) {
  case_when(domain %in% c("Bacteria", "Archaea")                 ~ "prokaryote",
            str_detect(gene, "^[A-Z]{4}[0-9]{8}_gene[0-9]+$")     ~ "prokaryote",
            kingdom %in% c("Metazoa", "Fungi", "Viridiplantae")   ~ "animal/plant/fungal",
            domain == "Eukaryota"                                 ~ "protist",
            TRUE                                                  ~ "unknown")
}

orf_seed <- all_seed |>
  left_join(seed_lin, by = "seed_taxid") |>
  mutate(seed_class = seed_class_of(seed_domain, seed_kingdom, seed_gene))

# ==============================================================================
# A. Taxonomy-conflict table
# ==============================================================================
orf_expr <- paired |>
  summarise(tpm_total  = sum(scaledTPM),
            n_units    = n_distinct(sample_unit),
            n_vent_units = n_distinct(sample_unit[habitat3 == "Vent"]),
            units      = paste(sort(unique(str_extract(sample_unit, "[^_]+$"))), collapse = ", "),
            shrimp_share = sum(scaledTPM[str_extract(sample_unit, "[^_]+$") %in% SHRIMP_SITES]) / sum(scaledTPM),
            .by = c(SequenceID, SEQ_ID, ko_id, cur_group, cur_L4, classification_level,
                    classification, max_pid))

target_orfs <- orf_expr |>
  filter(cur_group == TARGET_GROUP) |>
  inner_join(TARGET_KOS, by = "ko_id") |>
  left_join(select(orf_seed, SequenceID, seed_ortholog, seed_taxid, seed_name,
                   seed_phylum, seed_genus, seed_class), by = "SequenceID")
target_orfs <- target_orfs |>
  left_join(parse_transcript(unique(target_orfs$SEQ_ID)), by = "SEQ_ID") |>
  mutate(lineage = taxon_label(cur_L4),
         # a genus/species-level eukaryote call on a prokaryote-seeded ORF is the sharpest conflict
         conflict = case_when(seed_class == "prokaryote" &
                                classification_level %in% c("genus", "species") ~ "strong (genus/species euk call)",
                              seed_class == "prokaryote"                         ~ "prokaryote seed, coarse euk call",
                              TRUE                                               ~ "no conflict")) |>
  arrange(gene, desc(tpm_total))
stopifnot(n_distinct(target_orfs$SequenceID) == 77)   # 2026-12-16 count; update if 02 is re-run

write_csv(target_orfs, file.path(OUT, "A_target_orf_taxonomy_conflict.csv"))

# Summary by lineage x gene, and by seed genus (what the collaborator will ask first)
A_by_gene <- target_orfs |>
  summarise(n_orfs = n(), n_transcripts = n_distinct(SEQ_ID),
            share_prok_seed = mean(seed_class == "prokaryote"),
            seed_genera = paste(sort(unique(na.omit(seed_genus))), collapse = "; "),
            median_tx_len = median(tx_length, na.rm = TRUE),
            mean_shrimp_share = mean(shrimp_share),
            .by = c(gene, lineage))
A_by_seed <- count(target_orfs, seed_phylum, seed_genus, seed_name, sort = TRUE)
write_csv(A_by_gene, file.path(OUT, "A_summary_gene_by_lineage.csv"))
write_csv(A_by_seed, file.path(OUT, "A_summary_seed_genus.csv"))

# Control: every OTHER ORF assigned to the same lineages. If the background rate
# of prokaryote seeds is also high, the lineage call itself is suspect.
A_control <- orf_expr |>
  filter(cur_L4 %in% target_orfs$cur_L4, !SequenceID %in% target_orfs$SequenceID) |>
  distinct(SequenceID, cur_L4, classification_level) |>
  left_join(select(orf_seed, SequenceID, seed_class, seed_phylum), by = "SequenceID") |>
  summarise(n_orfs = n(),
            share_prok_seed = mean(seed_class == "prokaryote"),
            share_campylobacterota_seed = mean(seed_phylum %in% "Campylobacterota"),
            .by = cur_L4) |>
  mutate(lineage = taxon_label(cur_L4))
write_csv(A_control, file.path(OUT, "A_control_same_lineage_other_orfs.csv"))

# Formal comparison: are Campylobacterota seeds over-represented in the target
# set vs the rest of the same lineages? (Fisher's exact; one test per lineage.)
A_fisher <- orf_expr |>
  filter(cur_L4 %in% target_orfs$cur_L4) |>
  distinct(SequenceID, cur_L4) |>
  left_join(select(orf_seed, SequenceID, seed_phylum), by = "SequenceID") |>
  mutate(target = SequenceID %in% target_orfs$SequenceID,
         campy  = seed_phylum %in% "Campylobacterota") |>
  nest(.by = cur_L4) |>
  mutate(tab = map(data, \(d) table(factor(d$target, c(TRUE, FALSE)), factor(d$campy, c(TRUE, FALSE)))),
         ft  = map(tab, fisher.test),
         odds_ratio = map_dbl(ft, "estimate"), p = map_dbl(ft, "p.value"),
         n_target_campy = map_int(tab, \(t) t[1, 1]), n_other_campy = map_int(tab, \(t) t[2, 1]),
         n_other = map_int(tab, \(t) sum(t[2, ]))) |>
  select(cur_L4, n_target_campy, n_other_campy, n_other, odds_ratio, p) |>
  mutate(p_bh = p.adjust(p, "BH"))
write_csv(A_fisher, file.path(OUT, "A_fisher_campy_seed_target_vs_lineage.csv"))

# ID lists for the sequence steps (D-H, prok_origin_DH.sh): target transcripts
# and ORFs, plus 200 control transcripts from the same lineages whose ORFs have
# a protist seed ortholog (same lineages and assemblies, so GC / poly-A / Tiara
# differences are not an assembly artefact).
set.seed(params$seed)
ctrl_tx <- orf_expr |>
  filter(cur_L4 %in% target_orfs$cur_L4, !SEQ_ID %in% target_orfs$SEQ_ID) |>
  left_join(select(orf_seed, SequenceID, seed_class), by = "SequenceID") |>
  filter(seed_class == "protist") |>
  distinct(SEQ_ID) |>
  slice_sample(n = 200)
writeLines(unique(target_orfs$SEQ_ID),     file.path(OUT, "ids_target_transcripts.txt"))
writeLines(unique(target_orfs$SequenceID), file.path(OUT, "ids_target_orfs.txt"))
writeLines(ctrl_tx$SEQ_ID,                 file.path(OUT, "ids_control_transcripts.txt"))
write_csv(distinct(target_orfs, SequenceID, SEQ_ID, gene, lineage), file.path(OUT, "ids_target_orf_gene.csv"))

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
message("Domains in the unfiltered annotation: ",
        paste(names(table(annot_orf$Domain, useNA = "ifany")), collapse = ", "))

target_tx <- unique(target_orfs$SEQ_ID)

neighbours <- annot_orf |>
  filter(SEQ_ID %in% target_tx) |>
  mutate(seed_taxid = str_extract(seed_ortholog, "^[0-9]+"),
         seed_gene  = str_remove(seed_ortholog, "^[0-9]+\\.")) |>
  left_join(seed_lin, by = "seed_taxid") |>
  mutate(seed_class = seed_class_of(seed_domain, seed_kingdom, seed_gene),
         is_target  = SequenceID %in% target_orfs$SequenceID,
         orf_n      = as.integer(str_extract(SequenceID, "(?<=\\.p)[0-9]+$")))

# Taxonomy can also be missing for an ORF (unclassified); keep it as its own state.
B_tx <- neighbours |>
  summarise(n_orfs           = n_distinct(SequenceID),
            n_neighbours     = n_distinct(SequenceID[!is_target]),
            neighbour_seed   = paste(sort(unique(seed_class[!is_target])), collapse = "; "),
            neighbour_domain = paste(sort(unique(na.omit(Domain[!is_target]))), collapse = "; "),
            neighbour_kos    = paste(sort(unique(na.omit(ko[!is_target]))), collapse = "; "),
            .by = SEQ_ID) |>
  right_join(distinct(target_orfs, SEQ_ID, gene, lineage, tx_length, trinity_path_segments, assembler),
             by = "SEQ_ID") |>
  mutate(n_orfs = coalesce(n_orfs, 1L), n_neighbours = coalesce(n_neighbours, 0L),
         verdict = case_when(
           n_neighbours == 0                                      ~ "single ORF: uninformative",
           str_detect(neighbour_seed, "protist|animal/plant/fungal") |
             (str_detect(neighbour_domain, "Eukaryota") &
                !str_detect(neighbour_seed, "prokaryote"))        ~ "eukaryotic neighbour: HGT or chimera candidate",
           str_detect(neighbour_seed, "prokaryote")               ~ "prokaryotic neighbour(s): symbiont/contaminant transcript",
           TRUE                                                   ~ "neighbours unannotated"))
# Operon check: sox/nap/cco genes sit in operons in Campylobacterota. A bacterial
# polycistronic transcript would carry >1 ORF with prokaryotic seeds in order.
write_csv(neighbours, file.path(OUT, "B_same_transcript_orfs.csv"))
write_csv(B_tx, file.path(OUT, "B_transcript_verdict.csv"))
count(B_tx, gene, verdict) |> print(n = Inf)

# Chimera flag for long Trinity transcripts (e.g. the 7,209 bp Lotsoshrimp one):
# many path segments = many de Bruijn nodes joined; check coverage along it in step E.
B_chimera_watch <- filter(B_tx, tx_length > 3000 | trinity_path_segments > 5)
write_csv(B_chimera_watch, file.path(OUT, "B_long_or_multi_segment_transcripts.csv"))

# ==============================================================================
# C. Host co-variation across vent units
# ==============================================================================
# Unit = sample unit (replicates averaged); expression = share of the unit's
# protist KO-mapped TPM (same basis as 05/06), so depth does not drive the
# correlations. Vent units only (13): the flagged genes are vent-only.
vent_units <- units |> filter(habitat3 == "Vent") |> pull(unit)

ue_orf <- unit_expression(paired |> left_join(select(orf_seed, SequenceID, seed_class, seed_phylum),
                                              by = "SequenceID"),
                          by = c("cur_L4", "SequenceID", "ko_id", "seed_class", "seed_phylum"))
share_wide <- function(df, feature) {
  df |> filter(unit %in% vent_units) |>
    summarise(share = sum(share), .by = c(unit, all_of(feature))) |>
    complete(unit = vent_units, nesting(!!!syms(feature)), fill = list(share = 0))
}

# (i) the target gene per lineage, (ii) the lineage's ordinary host genes =
# protist-seeded ORFs of the same lineage (target KOs excluded), (iii) every
# Campylobacterota-seeded ORF in the data set (any lineage) = the bacterial signal
# that reaches the protist table.
tgt_lin  <- unique(target_orfs$cur_L4)
C_target <- ue_orf |> filter(cur_L4 %in% tgt_lin, SequenceID %in% target_orfs$SequenceID) |>
  left_join(TARGET_KOS, by = "ko_id") |> share_wide(c("cur_L4", "gene"))
C_host   <- ue_orf |> filter(cur_L4 %in% tgt_lin, seed_class == "protist", !ko_id %in% TARGET_KOS$ko_id) |>
  share_wide("cur_L4") |> rename(host = share)
C_campy  <- ue_orf |> filter(seed_phylum %in% "Campylobacterota", !SequenceID %in% target_orfs$SequenceID) |>
  share_wide(character(0)) |> rename(campy = share)

# Optional (iv): transcripts the taxonomy itself calls Campylobacterota, from the
# unfiltered annotation. Only possible if 01 kept bacterial calls.
campy_tx <- annot_all |>
  filter(str_detect(coalesce(full_classification, ""), "Campylobacterota|Epsilonproteobacteria")) |>
  distinct(SEQ_ID)
if (nrow(campy_tx)) {
  C_campy_tax <- annot_all |>
    filter(SEQ_ID %in% campy_tx$SEQ_ID, raw_label %in% vent_units) |>
    distinct(raw_label, LIBRARY_NUM, SEQ_ID, scaledTPM) |>
    summarise(tpm = sum(scaledTPM), .by = c(raw_label, LIBRARY_NUM)) |>
    summarise(campy_tax_tpm = mean(tpm), .by = raw_label) |>
    rename(unit = raw_label)
} else {
  message("No Campylobacterota-classified transcripts in the unfiltered annotation; (iv) skipped.")
  C_campy_tax <- tibble(unit = vent_units, campy_tax_tpm = NA_real_)
}

rho <- function(x, y) suppressWarnings(cor(x, y, method = "spearman"))
# Exact-enough permutation p for Spearman with n = 13 and many ties at zero.
perm_p <- function(x, y, B = params$permutations) {
  obs <- rho(x, y); if (is.na(obs)) return(NA_real_)
  null <- replicate(B, rho(sample(x), y))
  (1 + sum(abs(null) >= abs(obs), na.rm = TRUE)) / (B + 1)
}

C_tab <- C_target |>
  left_join(C_host, by = c("unit", "cur_L4")) |>
  left_join(C_campy, by = "unit") |>
  left_join(C_campy_tax, by = "unit") |>
  mutate(site = str_extract(unit, "[^_]+$"))
write_csv(C_tab, file.path(OUT, "C_vent_unit_shares.csv"))

set.seed(params$seed)
C_cor <- C_tab |>
  summarise(n_units_detected = sum(share > 0),
            top_site         = site[which.max(share)],
            top_site_share   = max(share) / sum(share),
            shrimp_site_share = sum(share[site %in% SHRIMP_SITES]) / sum(share),
            rho_host   = rho(share, host),   p_host  = perm_p(share, host),
            rho_campy  = rho(share, campy),  p_campy = perm_p(share, campy),
            occ_host_jaccard  = sum(share > 0 & host > 0) / sum(share > 0 | host > 0),
            occ_campy_jaccard = sum(share > 0 & campy > 0) / sum(share > 0 | campy > 0),
            .by = c(cur_L4, gene)) |>
  mutate(across(c(p_host, p_campy), \(p) p.adjust(p, "BH"), .names = "{.col}_bh"),
         lineage = taxon_label(cur_L4))

# Reference distribution: how do ORDINARY host genes of the same lineage
# co-vary with the rest of the lineage? (leave-one-KO-out). A flagged gene whose
# rho_host sits inside this distribution behaves like a host gene.
C_ref <- ue_orf |>
  filter(cur_L4 %in% tgt_lin, seed_class == "protist", !ko_id %in% TARGET_KOS$ko_id) |>
  share_wide(c("cur_L4", "ko_id")) |>
  left_join(C_host, by = c("unit", "cur_L4")) |>
  mutate(host_minus = host - share) |>
  summarise(n_det = sum(share > 0), rho = rho(share, host_minus), .by = c(cur_L4, ko_id)) |>
  filter(n_det >= 3)                                     # same detection floor as below

C_cor <- C_cor |>
  left_join(C_ref |> summarise(ref_rho_q05 = quantile(rho, .05, na.rm = TRUE),
                               ref_rho_median = median(rho, na.rm = TRUE),
                               ref_n_kos = n(), .by = cur_L4), by = "cur_L4") |>
  mutate(pct_rank_vs_host_genes = map2_dbl(cur_L4, rho_host, \(l, r)
           mean(C_ref$rho[C_ref$cur_L4 == l] <= r, na.rm = TRUE)),
         reading = case_when(
           n_units_detected < 3                          ~ "too few units to test",
           rho_campy > rho_host & p_campy_bh <= .05     ~ "tracks Campylobacterota signal",
           pct_rank_vs_host_genes >= .05 & rho_host > 0 ~ "behaves like a host gene",
           top_site_share > .8                          ~ "single-site spike",
           TRUE                                         ~ "unresolved"))
write_csv(C_cor, file.path(OUT, "C_host_covariation.csv"))
write_csv(C_ref, file.path(OUT, "C_reference_host_gene_rho.csv"))
print(select(C_cor, lineage, gene, n_units_detected, top_site, shrimp_site_share,
             rho_host, rho_campy, pct_rank_vs_host_genes, reading), n = Inf)

# Figure: target gene share vs host and vs Campylobacterota signal per vent unit
fig_c <- C_tab |>
  filter(share > 0 | host > 0) |>
  pivot_longer(c(host, campy), names_to = "against", values_to = "x") |>
  mutate(against = recode(against, host = "Same-lineage host genes",
                          campy = "Campylobacterota-seeded ORFs (all lineages)"),
         lineage = taxon_label(cur_L4)) |>
  ggplot(aes(x = x, y = share, colour = site %in% SHRIMP_SITES)) +
  geom_point(size = 2) +
  scale_x_continuous(trans = "log1p") + scale_y_continuous(trans = "log1p") +
  scale_colour_manual(values = c(`TRUE` = "#d9a441", `FALSE` = "grey40"),
                      labels = c(`TRUE` = "Shrimp site", `FALSE` = "Other vent")) +
  facet_grid(gene ~ against, scales = "free") +
  labs(x = "Share of unit protist TPM", y = "Target gene share of unit protist TPM",
       colour = NULL) +
  theme_bw(base_size = 10)
ggsave(file.path(OUT, "C_host_covariation.png"), fig_c, width = 8, height = 10, dpi = 200)

sessionInfo()
