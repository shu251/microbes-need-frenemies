# prok_origin_evidence.R -- one evidence table for the prokaryote-origin question
# 2026-12-22. Joins steps A-C (scripts/prok_origin_ABC.R) with steps D-H
# (scripts/prok_origin_DH.sh on Grace, then scripts/classify_trees.py) and tests each
# line of evidence within lineage, targets against controls.
# Read-only on the repo: writes only to output-tables/prok_origin/evidence/.
#
# Question: are the prokaryote-type genes on protist-assigned transcripts from
# horizontal gene transfer (HGT), symbionts, or contamination?
# Each line is read on its own as "more likely X than Y"; lines are never added or
# combined (Sarah, 2026-12-18). A line can point either way. NA = the line is silent.
#
# Lines of evidence and what each can say:
#   A_score (lineage)        1 = the matched bacteria are specific to this lineage
#                            (symbiont, HGT or a contaminated reference); near 0.5 = the
#                            same bacteria across lineages (contamination / carry-through)
#   B_score (transcript)     1 = eukaryote-matched neighbour ORF (HGT or chimera);
#                            0 = prokaryote-matched neighbours (bacterial transcript)
#   C_score (lineage x KO)   high = expression tracks the host lineage (HGT or faithful
#                            symbiont); C_reading "tracks same phylum in other lineages" =
#                            follows the bacteria (contamination)
#   genome mapping           >= 95% nt over >= 80% to a bacterial/archaeal reference =
#                            that bacterium's transcript (symbiont or contamination);
#                            to a eukaryotic reference = gene in a eukaryote genome (HGT,
#                            once the contig is checked)
#   tree call                prok_close = near-identical to a sequenced prokaryote;
#                            prok_sister = beside prokaryotes, not close (HGT or an
#                            unsequenced prokaryote); eukaryotic = among eukaryotes
#   Tiara, GC                eukaryote-like vs prokaryote-like transcript; only
#                            meaningful against the same lineage's controls
#   poly-A reads             reported, but NOT a eukaryote marker here: transcripts
#                            assigned to a bacterial genome carry soft-clipped poly-A
#                            reads more often than eukaryotic controls (positive_control.csv)
# Contamination flags (each its own column; no new thresholds):
#   flag_kit_contaminant     best prokaryotic nr hit in a kit-contaminant genus
#                            (Salter et al. 2014, Table 1, plus Cutibacterium)
#   flag_C_tracks_bacteria   C_reading = "tracks same phylum in other lineages"
#   flag_shared_clade        tree call prok_sister_shared (one bacterium may have been
#                            assigned to several lineages; check within-clade identity)
#   A_score                  kept as its score: near 0.5 = shared bacteria
#
# Inputs (run from the project root):
#   output-tables/prok_origin/prok_orf_detail.csv, prok_lineage_summary.csv,
#     prok_gene_by_lineage.csv, ids/ids_tree_orfs_priority.csv   (prok_origin_ABC.R)
#   data/processed/paired_L4.RData via load_paired()            (control TPM, lineage)
#   <DH_DIR>/ map/, tiara/, comp/, phylo/, ids/                  (Grace outputs; DH_DIR
#     defaults to prok_origin_code_and_refs, or set env var PROK_DH_DIR)
#   phylo/tree_calls.tsv must come from classify_trees.py v2 (has best_prok_* columns)
#
# Outputs (output-tables/prok_origin/evidence/):
#   evidence_by_orf_ko.csv       one row per target ORF x KO: every line + flags
#   evidence_by_transcript.csv   one row per target or control transcript: the
#                                transcript-level lines (mapping, Tiara, poly-A, GC, TPM)
#   evidence_by_lineage.csv      one row per lineage: A, B, C, target vs control shares,
#                                tree-call counts, contamination flags, shortlist size
#   tests_by_lineage.csv         within-lineage tests, targets vs controls, BH-adjusted
#   positive_control.csv         genome-assigned bacterial transcripts vs other targets vs
#                                controls (can poly-A / Tiara / GC tell origins apart here?)
#   hgt_shortlist.csv            trees to inspect by hand: supported prok_sister or
#                                prok_sister_shared, best prokaryotic hit < 80%, not
#                                genome-assigned, and B = 1 or a eukaryotic Tiara call
#                                (poly-A is left out: see positive_control.csv)
#   run_log.txt                  counts and settings
#
# Run:  Rscript scripts/prok_origin_evidence.R

source(if (file.exists("_setup.R")) "_setup.R" else "scripts/_setup.R")
suppressPackageStartupMessages(library(tidyverse))

# --- settings ------------------------------------------------------------------
DH_DIR    <- Sys.getenv("PROK_DH_DIR", "prok_origin_code_and_refs")
ABC_DIR   <- "output-tables/prok_origin"
OUT       <- file.path(ABC_DIR, "evidence")
TIARA_MIN <- 500      # Tiara was run on transcripts >= 500 bp (prok_origin_DH.sh)
LONG_TX   <- 1000     # length classes for Tiara: 500-999 bp, >= 1 kb
LIB_KEEP  <- "_insitu_"   # poly-A libraries: in situ only, as in the rest of the paper
LIB_DROP  <- "_Tf_"       # (the 16 Tf_FLP incubation libraries are left out)
MIN_TEST  <- 10       # a lineage is tested only with >= 10 targets and >= 10 controls
SHORT_PID <- 80       # shortlist: best prokaryotic nr hit below this % identity
PROK_TIARA <- c("bacteria", "archaea", "prokarya")
SISTER    <- c("prok_sister", "prok_sister_shared")

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
LOG <- file.path(OUT, "run_log.txt")
cat("prok_origin_evidence.R  ", format(Sys.time()), "\nDH_DIR = ", DH_DIR, "\n", file = LOG, sep = "")
log_msg <- function(...) { m <- paste0(...); message(m); cat(m, "\n", file = LOG, append = TRUE, sep = "") }
need <- function(path) { if (!file.exists(path)) stop("missing input: ", path, call. = FALSE); path }
dh   <- function(...) need(file.path(DH_DIR, ...))
lineage_of <- function(cur_L4) str_trim(str_extract(cur_L4, "[^;]+$"))

# --- A-C outputs -----------------------------------------------------------------
detail <- read_csv(need(file.path(ABC_DIR, "prok_orf_detail.csv")), show_col_types = FALSE,
                   guess_max = 1e5) |>
  filter(is_target) |>
  mutate(ko_id = str_remove(ko, "^ko:"))
lin_sum <- read_csv(need(file.path(ABC_DIR, "prok_lineage_summary.csv")), show_col_types = FALSE)
gene_lin <- read_csv(need(file.path(ABC_DIR, "prok_gene_by_lineage.csv")), show_col_types = FALSE,
                     guess_max = 1e5) |>
  distinct(cur_L4, ko_id, C_score, C_reading)
priority <- read_csv(need(file.path(ABC_DIR, "ids", "ids_tree_orfs_priority.csv")),
                     show_col_types = FALSE, col_types = cols(.default = "c")) |>
  transmute(SequenceID, ko_id, tree_set = if_else(is.na(priority) | priority == "NA", "context", "priority"),
            priority_reason = na_if(priority, "NA"))
ctrl_ids <- read_lines(dh("ids", "ids_control_transcripts.txt")) |> discard(\(x) x == "")
tgt_tx   <- unique(detail$SEQ_ID)
log_msg("targets: ", n_distinct(detail$SequenceID), " ORFs on ", length(tgt_tx),
        " transcripts; controls: ", length(ctrl_ids), " transcripts")

# --- TPM and lineage (same source for targets and controls) ------------------------
# Lineage names repeat across cur_L4 paths (e.g. two "Dictyosteliales"), so every join
# is on cur_L4. A transcript's ORFs can carry different lineages (160 target transcripts):
# a target transcript takes the lineage of its most-expressed target ORF, a control
# transcript that of its most-expressed ORF.
paired <- load_paired()
orf_expr <- paired |>
  filter(SEQ_ID %in% c(tgt_tx, ctrl_ids)) |>
  summarise(tpm_orf = sum(scaledTPM), .by = c(SEQ_ID, SequenceID, cur_group, cur_L4))
rm(paired); invisible(gc())
orf_l4 <- orf_expr |> distinct(SequenceID, cur_group, cur_L4) |> distinct(SequenceID, .keep_all = TRUE)
tx_expr <- orf_expr |>
  filter(!(SEQ_ID %in% tgt_tx) | SequenceID %in% detail$SequenceID) |>
  arrange(desc(tpm_orf)) |>
  summarise(tpm_total = first(tpm_orf), cur_group = first(cur_group), cur_L4 = first(cur_L4),
            .by = SEQ_ID) |>
  mutate(lineage = lineage_of(cur_L4))

# --- transcript-level lines (D-F) ----------------------------------------------------
len_gc <- bind_rows(
  read_tsv(dh("comp", "target_len_gc.tsv"),  col_names = c("set", "SEQ_ID", "length", "gc"), show_col_types = FALSE),
  read_tsv(dh("comp", "control_len_gc.tsv"), col_names = c("set", "SEQ_ID", "length", "gc"), show_col_types = FALSE)) |>
  distinct(SEQ_ID, .keep_all = TRUE) |>
  select(SEQ_ID, length, gc)

tails_asm <- c(read_lines(dh("comp", "target_polyA_end.txt")),   read_lines(dh("comp", "control_polyA_end.txt")),
               read_lines(dh("comp", "target_polyT_start.txt")), read_lines(dh("comp", "control_polyT_start.txt"))) |>
  discard(\(x) x == "") |> unique()

clip_files <- list.files(file.path(DH_DIR, "comp"), pattern = "^polyA_softclip_.*\\.txt$", full.names = TRUE)
clip_keep  <- clip_files[str_detect(basename(clip_files), LIB_KEEP) & !str_detect(basename(clip_files), LIB_DROP)]
log_msg("poly-A libraries: ", length(clip_keep), " in situ used of ", length(clip_files))
polyA <- map(clip_keep, \(f) {
  m <- str_match(read_lines(f), "^\\s*(\\d+)\\s+(\\S+)\\t(\\S+)\\t(\\S+)\\s*$")
  tibble(reads = as.integer(m[, 2]), library = m[, 3], SEQ_ID = m[, 4], end = m[, 5])
}) |>
  list_rbind() |>
  filter(!is.na(reads)) |>
  summarise(polyA_reads = sum(reads), polyA_libraries = n_distinct(library), .by = SEQ_ID)

read_tiara <- function(path) read_tsv(path, show_col_types = FALSE, col_types = cols(.default = "c")) |>
  transmute(SEQ_ID = sequence_id, tiara_class = class_fst_stage)
tiara <- bind_rows(read_tiara(dh("tiara", "target_tiara.tsv")), read_tiara(dh("tiara", "control_tiara.tsv"))) |>
  distinct(SEQ_ID, .keep_all = TRUE)

read_map <- function(path) read_tsv(path, show_col_types = FALSE, col_types = cols(.default = "c")) |>
  transmute(SEQ_ID = qseqid, map_best_ref = best_ref, map_ref_organism = ref_organism,
            map_ref_domain = ref_domain, map_pident = as.numeric(pident),
            map_qcovs = as.numeric(qcovs), map_assigned = assigned == "yes")
genome_map <- bind_rows(read_map(dh("map", "target_best_ref.tsv")), read_map(dh("map", "control_best_ref.tsv"))) |>
  distinct(SEQ_ID, .keep_all = TRUE)

transcripts <- tibble(SEQ_ID = c(tgt_tx, ctrl_ids),
                      group  = c(rep("target", length(tgt_tx)), rep("control", length(ctrl_ids)))) |>
  distinct(SEQ_ID, .keep_all = TRUE) |>
  left_join(tx_expr, by = "SEQ_ID") |>
  left_join(len_gc, by = "SEQ_ID") |>
  left_join(tiara, by = "SEQ_ID") |>
  left_join(polyA, by = "SEQ_ID") |>
  left_join(genome_map, by = "SEQ_ID") |>
  mutate(polyA_reads     = replace_na(polyA_reads, 0L),
         polyA_libraries = replace_na(polyA_libraries, 0L),
         polyA_any       = polyA_reads >= 1,
         polyA_tail_assembled = SEQ_ID %in% tails_asm,
         length_class    = case_when(is.na(length) ~ NA_character_,
                                     length < TIARA_MIN ~ "<500 bp (no Tiara)",
                                     length < LONG_TX ~ "500-999 bp", TRUE ~ ">=1 kb"),
         tiara_prok      = if_else(is.na(tiara_class), NA, tiara_class %in% PROK_TIARA),
         map_assigned    = replace_na(map_assigned, FALSE),
         map_bacterial   = map_assigned & map_ref_domain %in% c("Bacteria", "Archaea"),
         map_eukaryotic  = map_assigned & map_ref_domain %in% "Eukaryota")
miss <- transcripts |> summarise(no_lineage = sum(is.na(lineage)), no_length = sum(is.na(length)), .by = group)
log_msg("transcripts missing lineage/TPM or length: ", paste(capture.output(print(as.data.frame(miss))), collapse = "\n"))

# --- ORF-level lines (refprot, trees) -------------------------------------------------
refprot <- read_tsv(dh("map", "target_vs_refprot.tsv"), show_col_types = FALSE,
                    col_names = c("SequenceID", "sseqid", "pident", "length", "qlen", "slen", "evalue", "bitscore")) |>
  slice_max(bitscore, n = 1, by = SequenceID, with_ties = FALSE) |>
  transmute(SequenceID, refprot_best = sseqid, refprot_pident = pident,
            refprot_qcov = round(pmin(1, length / qlen), 2))

trees <- read_tsv(dh("phylo", "tree_calls.tsv"), show_col_types = FALSE, col_types = cols(.default = "c"))
if (!"best_prok_pident" %in% names(trees))
  stop("phylo/tree_calls.tsv is from classify_trees.py v1; rerun scripts/classify_trees.py first", call. = FALSE)
trees <- trees |>
  transmute(SequenceID, ko_id, tree_call = call, tree_supported = supported == "true",
            tree_support = as.numeric(support), tree_join_at_root = join_at_root == "true",
            tree_qclade_n = as.integer(qclade_n), tree_qclade_lineages = qclade_lineages,
            tree_best_prok_pident = as.numeric(best_prok_pident),
            tree_best_prok_qcov = as.numeric(best_prok_qcov), tree_best_prok_taxon = best_prok_taxon,
            tree_best_hit_pident = as.numeric(best_hit_pident), tree_best_hit_taxon = best_hit_taxon,
            kit_contaminant_genus = na_if(kit_contaminant_genus, ""))
trees_orf <- read_tsv(dh("phylo", "tree_calls_by_orf.tsv"), show_col_types = FALSE,
                      col_types = cols(.default = "c")) |>
  transmute(SequenceID, tree_orf_call = orf_call, tree_n_trees = as.integer(n_trees))

# --- one row per target ORF x KO ------------------------------------------------------
tx_cols <- transcripts |>
  select(SEQ_ID, tpm_total, length, gc, length_class, tiara_class, tiara_prok, polyA_reads,
         polyA_libraries, polyA_tail_assembled, map_assigned, map_ref_domain, map_ref_organism,
         map_pident, map_qcovs, map_bacterial, map_eukaryotic)
lin_scores <- lin_sum |> select(cur_L4, A_score, lineage_B_score = B_score, lineage_C_score = C_score)

orf_ko <- detail |>
  distinct(SequenceID, ko_id, .keep_all = TRUE) |>
  select(SequenceID, SEQ_ID, ko_id, focal_gene, seed_phylum, seed_genus,
         B_score, B_verdict, chimera_watch) |>
  left_join(orf_l4, by = "SequenceID", relationship = "many-to-one") |>
  mutate(lineage = lineage_of(cur_L4), .after = cur_L4) |>
  left_join(lin_scores, by = "cur_L4", relationship = "many-to-one") |>
  left_join(gene_lin, by = c("cur_L4", "ko_id"), relationship = "many-to-one") |>
  left_join(tx_cols, by = "SEQ_ID", relationship = "many-to-one") |>
  left_join(refprot, by = "SequenceID", relationship = "many-to-one") |>
  left_join(priority, by = c("SequenceID", "ko_id"), relationship = "many-to-one") |>
  left_join(trees, by = c("SequenceID", "ko_id"), relationship = "many-to-one") |>
  left_join(trees_orf, by = "SequenceID", relationship = "many-to-one") |>
  mutate(flag_kit_contaminant   = !is.na(kit_contaminant_genus),
         flag_C_tracks_bacteria = C_reading %in% "tracks same phylum in other lineages",
         flag_shared_clade      = tree_call %in% "prok_sister_shared",
         # poly-A reads are left out: in the positive control, transcripts assigned to a
         # bacterial genome carry them MORE often than eukaryotic controls (positive_control.csv)
         euk_side_line          = B_score %in% 1 | tiara_class %in% "eukarya",
         hgt_shortlist          = tree_call %in% SISTER & tree_supported %in% TRUE &
                                  tree_best_prok_pident < SHORT_PID & !map_assigned & euk_side_line) |>
  relocate(A_score, B_score, C_score, .after = ko_id)
write_csv(orf_ko, file.path(OUT, "evidence_by_orf_ko.csv"), na = "")
write_csv(transcripts, file.path(OUT, "evidence_by_transcript.csv"), na = "")
log_msg("evidence_by_orf_ko: ", nrow(orf_ko), " rows; tree-tested rows: ", sum(!is.na(orf_ko$tree_call)))

shortlist <- orf_ko |>
  filter(hgt_shortlist) |>
  select(lineage, ko_id, SequenceID, tree_call, tree_support, tree_best_prok_pident,
         tree_best_prok_qcov, tree_best_prok_taxon, B_score, polyA_reads, tiara_class, A_score,
         C_score, C_reading, kit_contaminant_genus, tree_qclade_lineages) |>
  arrange(lineage, ko_id)
write_csv(shortlist, file.path(OUT, "hgt_shortlist.csv"), na = "")
log_msg("HGT shortlist (supported prok_sister/shared, best prokaryotic hit < ", SHORT_PID,
        "%, not genome-assigned, B = 1 or Tiara eukarya): ", nrow(shortlist), " ORF x KO rows")

# --- per lineage: shares, counts ----------------------------------------------------------
share <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
tx_lin <- transcripts |>
  filter(!is.na(lineage)) |>
  summarise(n_tx = n(),
            map_assigned = share(map_assigned),
            polyA_any = share(polyA_any),
            tiara_prok_500_999 = share(tiara_prok[length_class == "500-999 bp"]),
            tiara_prok_1kb = share(tiara_prok[length_class == ">=1 kb"]),
            median_gc = median(gc, na.rm = TRUE),
            .by = c(cur_L4, group)) |>
  pivot_wider(names_from = group, values_from = -c(cur_L4, group), names_glue = "{.value}_{group}")
tree_lin <- orf_ko |>
  filter(!is.na(tree_call)) |>
  count(cur_L4, tree_call) |>
  pivot_wider(names_from = tree_call, values_from = n, values_fill = 0, names_prefix = "tree_")
flag_lin <- orf_ko |>
  summarise(n_target_orfs = n_distinct(SequenceID),
            n_kit_contaminant = n_distinct(SequenceID[flag_kit_contaminant]),
            n_C_tracks_bacteria = sum(flag_C_tracks_bacteria),
            n_shared_clade = n_distinct(SequenceID[flag_shared_clade]),
            n_map_bacterial = n_distinct(SEQ_ID[map_bacterial]),
            n_map_eukaryotic = n_distinct(SEQ_ID[map_eukaryotic]),
            top_map_organism = { x <- map_ref_organism[map_assigned]; if (length(x)) names(which.max(table(x))) else NA_character_ },
            n_hgt_shortlist = sum(hgt_shortlist),
            .by = c(cur_group, cur_L4, lineage))
by_lineage <- flag_lin |>
  left_join(lin_scores, by = "cur_L4") |>
  relocate(A_score, lineage_B_score, lineage_C_score, .after = lineage) |>
  left_join(tx_lin, by = "cur_L4") |>
  left_join(tree_lin, by = "cur_L4") |>
  arrange(desc(n_target_orfs))

# --- within-lineage tests, targets vs controls --------------------------------------------
wald <- function(fit, term) {
  co <- summary(fit)$coefficients
  if (!term %in% rownames(co)) return(c(or = NA, lo = NA, hi = NA, p = NA))
  b <- co[term, 1]; se <- co[term, 2]
  c(or = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = co[term, 4])
}
test_lineage <- function(d) {
  d <- mutate(d, target = group == "target")
  out <- list()
  # genome assignment
  tab <- table(factor(d$target, c(TRUE, FALSE)), factor(d$map_assigned, c(TRUE, FALSE)))
  ft  <- tryCatch(fisher.test(tab), error = \(e) NULL)
  out$map <- tibble(key = "map", test = "genome assignment (Fisher)", estimate = ft$estimate %||% NA,
                    lo = ft$conf.int[1] %||% NA, hi = ft$conf.int[2] %||% NA, p = ft$p.value %||% NA)
  # poly-A reads, adjusted for expression and length
  dp <- filter(d, !is.na(tpm_total), !is.na(length))
  r  <- if (n_distinct(dp$polyA_any) == 2 && n_distinct(dp$target) == 2)
          tryCatch(wald(glm(polyA_any ~ target + log1p(tpm_total) + log(length), binomial, dp), "targetTRUE"),
                   error = \(e) NULL, warning = \(w) NULL) else NULL
  out$polyA <- tibble(key = "polyA", test = "poly-A reads (logistic, + log TPM + log length)",
                      estimate = r["or"] %||% NA, lo = r["lo"] %||% NA, hi = r["hi"] %||% NA, p = r["p"] %||% NA)
  # Tiara, within length class
  dt <- filter(d, !is.na(tiara_prok), length_class %in% c("500-999 bp", ">=1 kb"))
  form <- if (n_distinct(dt$length_class) == 2) tiara_prok ~ target + length_class else tiara_prok ~ target
  r  <- if (nrow(dt) && n_distinct(dt$tiara_prok) == 2 && n_distinct(dt$target) == 2)
          tryCatch(wald(glm(form, binomial, dt), "targetTRUE"), error = \(e) NULL, warning = \(w) NULL) else NULL
  out$tiara <- tibble(key = "tiara", test = "Tiara prokaryotic call (logistic, + length class)",
                      estimate = r["or"] %||% NA, lo = r["lo"] %||% NA, hi = r["hi"] %||% NA, p = r["p"] %||% NA)
  # GC
  dg <- filter(d, !is.na(gc))
  wt <- if (n_distinct(dg$target) == 2) tryCatch(wilcox.test(gc ~ target, dg, conf.int = TRUE, exact = FALSE), error = \(e) NULL) else NULL
  out$gc <- tibble(key = "gc", test = "GC % (Wilcoxon; estimate = control minus target shift)",
                   estimate = wt$estimate %||% NA, lo = wt$conf.int[1] %||% NA,
                   hi = wt$conf.int[2] %||% NA, p = wt$p.value %||% NA)
  bind_rows(out)
}
testable <- transcripts |>
  filter(!is.na(lineage)) |>
  count(cur_group, cur_L4, lineage, group) |>
  pivot_wider(names_from = group, values_from = n, values_fill = 0) |>
  filter(target >= MIN_TEST, control >= MIN_TEST)
tests <- transcripts |>
  semi_join(testable, by = "cur_L4") |>
  nest(.by = c(cur_group, cur_L4, lineage)) |>
  mutate(res = map(data, test_lineage),
         n_target = map_int(data, \(d) sum(d$group == "target")),
         n_control = map_int(data, \(d) sum(d$group == "control"))) |>
  select(-data) |>
  unnest(res) |>
  mutate(p_bh = p.adjust(p, "BH"), .by = key) |>
  arrange(test, p)
write_csv(tests, file.path(OUT, "tests_by_lineage.csv"), na = "")
log_msg("lineages tested (>= ", MIN_TEST, " targets and controls): ", nrow(testable))

by_lineage <- by_lineage |>
  left_join(tests |> select(cur_L4, key, estimate, p_bh) |>
              pivot_wider(names_from = key, values_from = c(estimate, p_bh), names_glue = "{key}_{.value}"),
            by = "cur_L4")
write_csv(by_lineage, file.path(OUT, "evidence_by_lineage.csv"), na = "")

# --- positive control: transcripts assigned to a bacterial genome ---------------------------
pc <- transcripts |>
  filter(!is.na(lineage)) |>
  mutate(class = factor(case_when(group == "control" ~ "control (eukaryote-seeded)",
                                  map_bacterial ~ "target, bacterial genome >= 95%",
                                  TRUE ~ "target, other"),
                        levels = c("control (eukaryote-seeded)", "target, other", "target, bacterial genome >= 95%")))
pc_share <- pc |>
  summarise(n = n(), polyA_any = share(polyA_any),
            tiara_prok_1kb = share(tiara_prok[length_class == ">=1 kb"]),
            median_gc = median(gc, na.rm = TRUE), median_tpm = median(tpm_total, na.rm = TRUE), .by = class) |>
  arrange(class)
pc_fit <- tryCatch(glm(polyA_any ~ class + log1p(tpm_total) + log(length), binomial,
                       filter(pc, !is.na(tpm_total), !is.na(length))), error = \(e) NULL)
pc_or <- if (is.null(pc_fit)) tibble() else
  map(levels(pc$class)[-1], \(l) { r <- wald(pc_fit, paste0("class", l))
    tibble(class = l, polyA_OR_vs_control = r["or"], lo = r["lo"], hi = r["hi"], p = r["p"]) }) |> list_rbind()
positive <- left_join(pc_share, pc_or, by = "class")
write_csv(positive, file.path(OUT, "positive_control.csv"), na = "")
log_msg("positive control:\n", paste(capture.output(print(as.data.frame(positive))), collapse = "\n"))

log_msg("tree calls (ORF x KO rows): ",
        paste(capture.output(print(count(orf_ko, tree_call))), collapse = "\n"))
log_msg("done: ", OUT)
