# ALT_06-appeared-vs-current.R (side-by-side comparison of the two rules)
# Alternate to 06 (trophic-mode panel presence/absence) and to the 05 level-B
# habitat-class heatmaps, with an "appeared" rule in place of the >= 3 unit filter.
#
# DRAFT 2026-11-28 (Sarah's request). Run from the repo root:
#   Rscript scripts/ALT_06-appeared-vs-current.R
#
# Rules compared side by side
#   current  (05/06, 2026-11-23): associated with a habitat when detected in >= 3 of
#            its units (3 of 13 vent, 3 of 6 non-vent); vent-only = never detected in
#            background water (plume detections allowed).
#   appeared (this script): a feature "appeared" in a habitat when detected in >= 1 of
#            its units. Vent-only = appeared at vents (>= 1 vent unit) and never
#            detected in background water; plume detections allowed. Nothing is
#            "below filter" any more: every detected feature gets a class.
#            APPEAR_MIN below sets the unit counts (set nonvent = 3 to relax only
#            the vent side).
# Detection per unit is unchanged (tpm >= 1 and >= 10 per million of the unit's
# protistan expression).
#
# Inputs (read-only): data/processed/paired_L4.RData, data/gene-lists/
#   gene_candidates_central.csv, trophic_gene_sets.csv, protist_phagotrophy_experimental.csv,
#   data/external/ko00001.keg, kegg_levelC_curation.csv,
#   output-tables/06_panel_habitat.csv and 05_habitat_class_kegg.csv (checks only).
# Outputs: output-tables/ALT_06/*.csv, figures/ALT_06/*.svg. Existing 05/06 files are untouched.

# --- 0. Setup -----------------------------------------------------------------
source(if (file.exists("_setup.R")) "_setup.R" else "scripts/_setup.R")

FIELDS_IN_SCOPE <- c("Gorda Ridge", "Von Damm", "Piccard")
CHOSEN_DEPTH    <- 4
MIN_TPM         <- params$detect_min_tpm
MIN_PER_MILLION <- params$detect_min_per_million
VENTONLY_TOLERATED <- params$ventonly_tolerated_tokens                              # "Plume"
CURRENT_MIN <- c(vent = params$vent_min_units, nonvent = params$nonvent_min_units)  # 3, 3
APPEAR_MIN  <- c(vent = 1L, nonvent = 1L)                                           # "appeared"
RULE_LAB <- c(current  = glue("Current (>= {CURRENT_MIN[['vent']]} vent / >= {CURRENT_MIN[['nonvent']]} non-vent units)"),
              appeared = glue("Appeared (>= {APPEAR_MIN[['vent']]} vent / >= {APPEAR_MIN[['nonvent']]} non-vent unit)"))

TROPHIC_MODES <- c("Heterotrophy/phagotrophy", "Osmotrophy", "Symbiosis", "Parasitism")
PANEL_TABLE  <- "data/gene-lists/gene_candidates_central.csv"
SETS_TABLE   <- "data/gene-lists/trophic_gene_sets.csv"
EXPERIMENTAL <- "data/gene-lists/protist_phagotrophy_experimental.csv"

class_levels <- c("vent_only", "vent_skewed", "shared", "nonvent_skewed", "nonvent_only",
                  "below_filter", "not_detected")
class_pal <- c(vent_only = "#b74a70", vent_skewed = "#dba3b8", shared = "grey45",
               nonvent_skewed = "#9cc2c2", nonvent_only = "#346D6E",
               below_filter = "grey85", not_detected = "white")
presence_lab <- c(vent_only = "Vent only", nonvent_only = "Non-vent only",
                  both = "Vent and non-vent")

OUT_TAB <- "output-tables/ALT/compare"
OUT_FIG <- "figures/ALT/compare"
dir.create(OUT_TAB, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT_FIG, showWarnings = FALSE, recursive = TRUE)

# --- 1. The panel (same as 06 section A) ---------------------------------------
panel_ref <- read_csv(PANEL_TABLE, show_col_types = FALSE) |>
  filter(!is.na(subcategory), status != "unresolved", !is.na(feature_id))
stopifnot(all(panel_ref$category %in% TROPHIC_MODES))

panel_long <- panel_ref |>
  distinct(feature_id, match_type, category, subcategory, gene) |>
  mutate(category = factor(category, levels = TROPHIC_MODES))

shared_key <- panel_ref |>
  summarise(shared_modes = first(na.omit(shared_modes)),
            shared = any(shared_flag %in% TRUE), .by = feature_id) |>
  mutate(primary_category = if_else(shared, "Heterotrophy/phagotrophy", NA_character_))

panel_plot <- panel_long |>
  left_join(select(shared_key, feature_id, primary_category), by = "feature_id") |>
  filter(is.na(primary_category) | category == primary_category) |>
  select(-primary_category)

ko_symbols <- read_lines("data/external/ko00001.keg") |>
  str_subset("^D\\s+K\\d{5}") |>
  str_match("^D\\s+(K\\d{5})\\s+([^;]+)") |>
  as_tibble(.name_repair = ~ c("line", "feature_id", "symbols")) |>
  distinct(feature_id, .keep_all = TRUE) |>
  mutate(ko_symbol = map_chr(str_split(symbols, ",\\s*"),
                             \(s) if (length(s) > 1 && str_detect(s[1], "^E\\d")) s[2] else s[1])) |>
  select(feature_id, ko_symbol)

multi_ko_features <- panel_ref |>
  filter(match_type == "ko") |>
  distinct(gene, feature_id) |>
  filter(n() > 1, .by = gene) |>
  pull(feature_id) |> unique()

panel_features <- panel_long |>
  summarise(across(c(category, subcategory, gene),
                   \(x) paste(sort(unique(as.character(x))), collapse = " | ")),
            .by = c(feature_id, match_type)) |>
  mutate(gene_short = str_remove(gene, " \\(.*$")) |>
  left_join(ko_symbols, by = "feature_id") |>
  mutate(gene_disp = if_else(feature_id %in% multi_ko_features & !is.na(ko_symbol),
                             paste0(gene_short, ": ", ko_symbol), gene_short),
         feature_lab = glue("{gene_disp} ({feature_id})")) |>
  left_join(shared_key, by = "feature_id") |>
  mutate(primary_category = coalesce(primary_category, category))

# --- 2. Detection (same as 06) -------------------------------------------------
paired <- load_paired(fields = FIELDS_IN_SCOPE, depth = CHOSEN_DEPTH)

units <- paired |>
  distinct(unit = sample_unit, vent_bin, field) |>
  mutate(habitat = if_else(vent_bin == "Vent", "vent", "nonvent"),
         background = !ventonly_tolerated(unit, vent_bin, VENTONLY_TOLERATED) & vent_bin != "Vent")
n_units <- units |> count(habitat) |> deframe()

unit_totals <- paired |>
  mutate(unit = sample_unit) |>
  summarise(unit_total = sum(scaledTPM) / first(n_reps), .by = c(unit, vent_bin, field))

pfam_genes <- panel_ref |>
  filter(match_type == "pfam") |>
  distinct(feature_id, pfam_name) |>
  mutate(domains = str_split(pfam_name, ";"))
pfam_key <- tibble(PFAMs = character(), feature_id = character())
if (nrow(pfam_genes)) {
  pfam_key <- paired |>
    distinct(PFAMs) |>
    filter(!is.na(PFAMs), !PFAMs %in% c("", "-")) |>
    mutate(feature_id = map_chr(PFAMs, \(p) {
      d   <- str_split_1(p, ",")
      hit <- pfam_genes$feature_id[map_lgl(pfam_genes$domains, \(f) all(d %in% f))]
      if (length(hit)) hit[1] else NA_character_
    })) |>
    filter(!is.na(feature_id))
}

keep_cols <- c("sample_unit", "n_reps", "scaledTPM", "cur_group", "cur_L4")
panel_kos <- panel_features$feature_id[panel_features$match_type == "ko"]
panel_rows <- bind_rows(
  paired |> filter(ko_id %in% panel_kos) |> select(all_of(keep_cols), feature_id = ko_id),
  paired |> inner_join(pfam_key, by = "PFAMs") |> select(all_of(keep_cols), feature_id)
)
taxon_info <- panel_rows |> distinct(cur_L4, cur_group)

ue_feature <- unit_expression(panel_rows, "feature_id", MIN_TPM, MIN_PER_MILLION, totals = unit_totals)
ue_pair    <- unit_expression(panel_rows, c("cur_L4", "feature_id"), MIN_TPM, MIN_PER_MILLION,
                              totals = unit_totals)
all_taxa <- paired |> distinct(cur_L4, cur_group)

# --- 3. Feature x habitat: current vs appeared ---------------------------------
occ_units <- select(units, unit, vent_bin, field)
feature_class <- function(min_units) {
  habitat_occupancy(ue_feature, occ_units, "feature_id", min_units, VENTONLY_TOLERATED) |>
    transmute(feature_id, n_det_vent, n_det_nonvent, n_det_background,
              habitat_class = as.character(habitat_class))
}
panel_habitat <- panel_features |>
  select(feature_id, match_type, category, subcategory, gene, feature_lab, primary_category) |>
  left_join(feature_class(CURRENT_MIN) |> rename(class_current = habitat_class), by = "feature_id") |>
  left_join(feature_class(APPEAR_MIN) |> select(feature_id, class_appeared = habitat_class),
            by = "feature_id") |>
  mutate(across(c(class_current, class_appeared),
                \(x) factor(replace_na(x, "not_detected"), levels = class_levels)),
         across(c(n_det_vent, n_det_nonvent, n_det_background), \(x) replace_na(x, 0L)),
         newly_vent_only = class_appeared == "vent_only" & class_current != "vent_only")

# check: current rule reproduces 06
chk06 <- read_csv("output-tables/06_panel_habitat.csv", show_col_types = FALSE) |>
  distinct(feature_id, habitat_class) |>
  inner_join(distinct(panel_habitat, feature_id, class_current), by = "feature_id")
message("[ALT_06] current-rule classes matching 06_panel_habitat.csv: ",
        sum(as.character(chk06$class_current) == chk06$habitat_class), " of ", nrow(chk06))

# per mode (a feature in two modes counted once, under heterotrophy, as in 06)
habitat_mode <- panel_plot |>
  distinct(feature_id, category) |>
  left_join(select(panel_habitat, feature_id, class_current, class_appeared), by = "feature_id") |>
  pivot_longer(c(class_current, class_appeared), names_to = "rule", values_to = "habitat_class",
               names_prefix = "class_") |>
  count(rule, category, habitat_class, .drop = FALSE) |>
  mutate(rule = factor(RULE_LAB[rule], levels = RULE_LAB))

class_transitions <- panel_habitat |>
  count(class_current, class_appeared, name = "n_features")
print(class_transitions, n = 40)

fig_habitat_mode <- ggplot(habitat_mode, aes(n, fct_rev(category), fill = habitat_class)) +
  geom_col(colour = "grey40", linewidth = 0.2) +
  scale_fill_manual(values = class_pal, name = "Habitat class", drop = FALSE) +
  facet_wrap(~rule, ncol = 1) +
  labs(x = "Panel features", y = NULL,
       title = "Trophic-mode panel: habitat class per feature, current vs appeared rule") +
  theme_bw(base_size = 9)
ggsave(file.path(OUT_FIG, "ALT_06-panel-habitat-current-vs-appeared.svg"), fig_habitat_mode,
       width = 8, height = 5.5)

# --- 4. Taxon x feature: current vs appeared ------------------------------------
pair_counts <- ue_pair |>
  left_join(select(units, unit, background), by = "unit") |>
  summarise(n_det_vent       = sum(detected & vent_bin == "Vent"),
            n_det_nonvent    = sum(detected & vent_bin != "Vent"),
            n_det_background = sum(detected & background),
            .by = c(cur_L4, feature_id)) |>
  filter(n_det_vent + n_det_nonvent > 0)

# current = the 06 call (vent / non-vent unit counts, no plume tolerance)
presence_current <- function(df, vent_min = CURRENT_MIN[["vent"]], nonvent_min = CURRENT_MIN[["nonvent"]]) {
  df |>
    mutate(in_vent = n_det_vent >= vent_min, in_nonvent = n_det_nonvent >= nonvent_min,
           presence = case_when(in_vent & in_nonvent ~ "both", in_vent ~ "vent_only",
                                in_nonvent ~ "nonvent_only", TRUE ~ NA_character_)) |>
    select(-in_vent, -in_nonvent)
}
# appeared = >= 1 unit; vent only = appeared at vents and never in background
# (plume detections allowed), matching the 2026-11-23 vent-only definition
presence_appeared <- function(df, vent_min = APPEAR_MIN[["vent"]], nonvent_min = APPEAR_MIN[["nonvent"]]) {
  df |>
    mutate(in_vent = n_det_vent >= vent_min, in_nonvent = n_det_nonvent >= nonvent_min,
           presence = case_when(in_vent & n_det_background == 0 ~ "vent_only",
                                in_vent & in_nonvent ~ "both",
                                in_vent ~ "vent_only",   # only reached when nonvent_min > 1
                                in_nonvent ~ "nonvent_only", TRUE ~ NA_character_)) |>
    select(-in_vent, -in_nonvent)
}

taxon_presence <- pair_counts |>
  mutate(presence_current  = presence_current(pick(everything()))$presence,
         presence_appeared = presence_appeared(pick(everything()))$presence) |>
  left_join(taxon_info, by = "cur_L4") |>
  mutate(taxon = taxon_label_unique(cur_L4)) |>
  inner_join(panel_long, by = "feature_id", relationship = "many-to-many") |>
  select(cur_group, cur_L4, taxon, category, subcategory, feature_id, match_type, gene,
         n_det_vent, n_det_nonvent, n_det_background, presence_current, presence_appeared)

# check: current rule reproduces 06 pair calls
chk06p <- read_csv("output-tables/06_panel_taxon_presence.csv", show_col_types = FALSE) |>
  distinct(cur_L4, feature_id, presence) |>
  full_join(distinct(taxon_presence, cur_L4, feature_id, presence_current) |>
              filter(!is.na(presence_current)), by = c("cur_L4", "feature_id"))
message("[ALT_06] current-rule pair calls matching 06_panel_taxon_presence.csv: ",
        sum(chk06p$presence == chk06p$presence_current, na.rm = TRUE), " of ", nrow(chk06p))

# background: every taxon x KO pair, same two calls (is the panel split panel-specific?)
bg_pairs <- unit_expression(paired, c("cur_L4", "ko_id"), MIN_TPM, MIN_PER_MILLION) |>
  left_join(select(units, unit, background), by = "unit") |>
  summarise(n_det_vent       = sum(detected & vent_bin == "Vent"),
            n_det_nonvent    = sum(detected & vent_bin != "Vent"),
            n_det_background = sum(detected & background),
            .by = c(cur_L4, ko_id)) |>
  filter(n_det_vent + n_det_nonvent > 0)

split_counts <- bind_rows(
  panel_current       = distinct(taxon_presence, cur_L4, feature_id, presence = presence_current),
  panel_appeared      = distinct(taxon_presence, cur_L4, feature_id, presence = presence_appeared),
  background_current  = presence_current(bg_pairs) |> select(cur_L4, ko_id, presence),
  background_appeared = presence_appeared(bg_pairs) |> select(cur_L4, ko_id, presence),
  .id = "set") |>
  filter(!is.na(presence)) |>
  count(set, presence) |>
  mutate(frac = round(n / sum(n), 3), .by = set) |>
  separate_wider_delim(set, "_", names = c("pairs", "rule"))
print(split_counts)

taxon_mode_summary <- taxon_presence |>
  filter(!is.na(presence_appeared)) |>
  distinct(cur_group, taxon, category, feature_id, presence_appeared) |>
  count(cur_group, taxon, category, presence = presence_appeared) |>
  pivot_wider(names_from = presence, values_from = n, values_fill = 0) |>
  mutate(n_features = rowSums(across(any_of(names(presence_lab))))) |>
  arrange(category, desc(n_features))

# --- 5. Every panel gene x every L4 taxon (appeared rule) ---------------------
# states per panel: vent = vent_only (appeared at vents, never in background) /
# appeared (also detected in background) / absent; non-vent and all samples =
# appeared / absent.
taxon_pa_matrix <- all_taxa |>
  mutate(taxon = taxon_label_unique(cur_L4)) |>
  cross_join(select(panel_features, feature_id, match_type, category, subcategory, gene)) |>
  left_join(select(pair_counts, cur_L4, feature_id, n_det_vent, n_det_nonvent, n_det_background),
            by = c("cur_L4", "feature_id")) |>
  mutate(across(c(n_det_vent, n_det_nonvent, n_det_background), \(x) as.integer(coalesce(x, 0L))),
         n_det_all = n_det_vent + n_det_nonvent,
         vent = factor(case_when(n_det_vent >= APPEAR_MIN[["vent"]] & n_det_background == 0 ~ "vent_only",
                                 n_det_vent >= APPEAR_MIN[["vent"]] ~ "appeared",
                                 TRUE ~ "absent"), levels = c("vent_only", "appeared", "absent")),
         nonvent = factor(if_else(n_det_nonvent >= APPEAR_MIN[["nonvent"]], "appeared", "absent"),
                          levels = c("appeared", "absent")),
         all_samples = factor(if_else(n_det_all >= 1, "appeared", "absent"),
                              levels = c("appeared", "absent"))) |>
  arrange(cur_group, taxon, feature_id)

feature_taxon_breadth <- taxon_pa_matrix |>
  summarise(n_taxa_vent_only = sum(vent == "vent_only"),
            n_taxa_vent      = sum(vent != "absent"),
            n_taxa_nonvent   = sum(nonvent == "appeared"),
            n_taxa_all       = sum(all_samples == "appeared"),
            .by = c(feature_id, match_type, category, subcategory, gene)) |>
  arrange(category, desc(n_taxa_all))

# figure: split tiles as in 06 (vent top-left, non-vent bottom-right)
grp <- unique(taxon_pa_matrix$cur_group)
grp_levels <- c(intersect(SUPERGROUP_0_ordering, grp), setdiff(grp, SUPERGROUP_0_ordering))
burns_ids <- read_csv(SETS_TABLE, show_col_types = FALSE) |>
  filter(set_source == "burns2018") |> distinct(ko_id) |> pull(ko_id)
experimental_ids <- read_csv(EXPERIMENTAL, show_col_types = FALSE) |>
  select(ko_id, pfam_acc) |>
  pivot_longer(everything(), values_to = "id") |>
  separate_longer_delim(id, ";") |>
  mutate(id = str_squish(id)) |>
  filter(!is.na(id), id != "") |>
  distinct(id) |> pull(id)
feature_label_fun <- function(x) {
  hit <- panel_features[match(x, panel_features$feature_lab), ]
  lapply(seq_along(x), \(i) {
    gene <- hit$gene_disp[i]; id <- hit$feature_id[i]
    star <- paste0(if (id %in% experimental_ids) "*" else "",
                   if (isTRUE(hit$shared[i])) "†" else "")
    if (id %in% burns_ids) bquote(paste(.(gene), " (", bold(.(id)), ")", .(star)))
    else                   bquote(paste(.(gene), " (", .(id), ")", .(star)))
  }) |> as.expression()
}
split_pal <- c(vent.vent_only = "#b74a70", vent.appeared = "#e3a6bd", vent.absent = "white",
               nonvent.appeared = "#346D6E", nonvent.absent = "white")
split_labs <- c(vent.vent_only = "Vent: appeared, never in background",
                vent.appeared = "Vent: appeared, also in background",
                vent.absent = "Vent: not detected",
                nonvent.appeared = "Non-vent: appeared", nonvent.absent = "Non-vent: not detected")

plot_pa_appeared <- function(modes, min_taxa = 1, base_size = 6) {
  df <- taxon_pa_matrix |>
    select(cur_group, cur_L4, taxon, feature_id, vent, nonvent, all_samples) |>
    inner_join(panel_plot |> filter(category %in% modes) |> distinct(feature_id, category, subcategory),
               by = "feature_id", relationship = "many-to-many") |>
    left_join(select(panel_features, feature_id, feature_lab), by = "feature_id")
  kept <- df |> filter(all_samples == "appeared") |> distinct(feature_id, cur_L4) |>
    count(feature_id) |> filter(n >= min_taxa) |> pull(feature_id)
  df <- df |> filter(feature_id %in% kept)
  shown_taxa <- df |> filter(all_samples == "appeared") |> distinct(cur_L4) |> pull()
  feature_order <- df |> summarise(n = sum(all_samples == "appeared"), .by = feature_lab) |>
    arrange(n) |> pull(feature_lab)
  taxon_order <- df |> filter(cur_L4 %in% shown_taxa) |>
    summarise(n = sum(all_samples == "appeared"), .by = taxon) |> arrange(desc(n)) |> pull(taxon)
  df <- df |>
    filter(cur_L4 %in% shown_taxa) |>
    mutate(cur_group = factor(cur_group, levels = grp_levels),
           taxon = factor(taxon, levels = taxon_order),
           feature_lab = factor(feature_lab, levels = feature_order),
           mode = str_wrap(as.character(category), 12),
           subcategory = str_wrap(subcategory, 18)) |>
    mutate(px = dense_rank(as.integer(taxon)), .by = cur_group) |>
    mutate(py = dense_rank(as.integer(feature_lab)), .by = c(mode, subcategory))
  poly <- bind_rows(mutate(df, half = "vent", state = as.character(vent)),
                    mutate(df, half = "nonvent", state = as.character(nonvent))) |>
    mutate(tile_id = row_number(), key = paste(half, state, sep = ".")) |>
    cross_join(tibble(v = 1:3)) |>
    mutate(ox = if_else(half == "vent", c(-.5, -.5, .5)[v], c(-.5, .5, .5)[v]),
           oy = if_else(half == "vent", c(-.5, .5, .5)[v], c(-.5, -.5, .5)[v]),
           x = px + ox, y = py + oy)
  ggplot() +
    geom_tile(data = df, aes(taxon, feature_lab), fill = NA, colour = NA) +
    geom_polygon(data = poly, aes(x, y, group = tile_id, fill = key), color = "grey70", linewidth = 0.1) +
    scale_fill_manual(values = split_pal, labels = split_labs, drop = FALSE, name = NULL) +
    scale_y_discrete(labels = feature_label_fun) +
    facet_grid(mode + subcategory ~ cur_group, scales = "free", space = "free") +
    labs(x = NULL, y = NULL,
         title = glue("Appeared rule (>= 1 unit): vent (top left) | non-vent (bottom right); features in >= {min_taxa} taxa"),
         caption = "* protist phagotrophy experimental gene; bold KO id = Burns et al. 2018 family; † also in another trophic mode") +
    theme_minimal(base_size = base_size) +
    theme(panel.grid = element_blank(), legend.position = "bottom",
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, color = "black"),
          strip.text.x = element_text(angle = 90, hjust = 0, size = base_size - 1, color = "black"),
          strip.text.y = element_text(angle = 0, hjust = 0, size = base_size - 1, color = "black"))
}
# ALT of 06's fig_pa_heterotrophy_detected: three panels (vent | non-vent | all
# samples), heterotrophy/phagotrophy features that appeared in >= min_taxa L4 taxa
# (all samples). In 06 the same figure keeps features PRESENT (>= 6 of 19 units)
# in >= 2 taxa; here "present" is "appeared" (>= 1 unit).
pa3_pal <- list(vent        = c(vent_only = "#b74a70", appeared = "#e3a6bd", absent = "white"),
                nonvent     = c(appeared = "#346D6E", absent = "white"),
                all_samples = c(appeared = "grey20", absent = "white"))
pa3_lab <- list(vent        = c(vent_only = "Appeared, never in background",
                                appeared = "Appeared, also in background", absent = "Not detected"),
                nonvent     = c(appeared = "Appeared (>= 1 unit)", absent = "Not detected"),
                all_samples = c(appeared = "Appeared (>= 1 unit)", absent = "Not detected"))
pa3_title <- c(vent = glue("Vent ({n_units[['vent']]} units)"),
               nonvent = glue("Non-vent ({n_units[['nonvent']]} units)"),
               all_samples = glue("All samples ({sum(n_units)} units)"))

plot_pa_appeared_3panel <- function(modes, min_taxa = 2, base_size = 6) {
  df <- taxon_pa_matrix |>
    select(cur_group, cur_L4, taxon, feature_id, vent, nonvent, all_samples) |>
    inner_join(panel_plot |> filter(category %in% modes) |> distinct(feature_id, category, subcategory),
               by = "feature_id", relationship = "many-to-many") |>
    left_join(select(panel_features, feature_id, feature_lab), by = "feature_id")
  kept <- df |> filter(all_samples == "appeared") |> distinct(feature_id, cur_L4) |>
    count(feature_id) |> filter(n >= min_taxa) |> pull(feature_id)
  df <- df |> filter(feature_id %in% kept)
  shown_taxa <- df |> filter(all_samples == "appeared") |> distinct(cur_L4) |> pull()
  feature_order <- df |> summarise(n = sum(all_samples == "appeared"), .by = feature_lab) |>
    arrange(n) |> pull(feature_lab)
  taxon_order <- df |> filter(cur_L4 %in% shown_taxa) |>
    summarise(n = sum(all_samples == "appeared"), .by = taxon) |> arrange(desc(n)) |> pull(taxon)
  df <- df |>
    filter(cur_L4 %in% shown_taxa) |>
    mutate(cur_group = factor(cur_group, levels = grp_levels),
           taxon = factor(taxon, levels = taxon_order),
           feature_lab = factor(feature_lab, levels = feature_order),
           mode = str_wrap(as.character(category), 12),
           subcategory = str_wrap(subcategory, 18))
  one_panel <- function(which, show_y) {
    ggplot(df, aes(taxon, feature_lab, fill = .data[[which]])) +
      geom_tile(color = "grey70", linewidth = 0.1) +
      scale_fill_manual(values = pa3_pal[[which]], labels = pa3_lab[[which]], drop = FALSE,
                        name = pa3_title[[which]]) +
      scale_y_discrete(labels = feature_label_fun) +
      facet_grid(mode + subcategory ~ cur_group, scales = "free", space = "free") +
      labs(x = NULL, y = NULL, title = pa3_title[[which]]) +
      theme_minimal(base_size = base_size) +
      theme(panel.grid = element_blank(),
            legend.position = "bottom", legend.direction = "vertical",
            axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, color = "black"),
            axis.text.y = if (show_y) element_text() else element_blank(),
            strip.text.x = element_text(angle = 90, hjust = 0, size = base_size - 1, color = "black"),
            strip.text.y = element_text(angle = 0, hjust = 0, size = base_size - 1, color = "black"))
  }
  one_panel("vent", TRUE) + one_panel("nonvent", FALSE) + one_panel("all_samples", FALSE) +
    plot_layout(nrow = 1) +
    plot_annotation(title = glue("ALT (appeared rule, >= 1 unit): heterotrophy/phagotrophy features that appeared in >= {min_taxa} taxa"),
                    caption = "* protist phagotrophy experimental gene; bold KO id = Burns et al. 2018 family; \u2020 also in another trophic mode")
}
fig_pa_heterotrophy_detected_alt <- plot_pa_appeared_3panel("Heterotrophy/phagotrophy", min_taxa = 2)
ggsave(file.path(OUT_FIG, "ALT_06-panel-taxon-pa-heterotrophy-detected.svg"),
       fig_pa_heterotrophy_detected_alt, width = 30, height = 34, limitsize = FALSE)

ggsave(file.path(OUT_FIG, "ALT_06-pa-heterotrophy-appeared.svg"),
       plot_pa_appeared("Heterotrophy/phagotrophy", min_taxa = 3), width = 30, height = 22, limitsize = FALSE)
ggsave(file.path(OUT_FIG, "ALT_06-pa-osmo-sym-par-appeared.svg"),
       plot_pa_appeared(c("Osmotrophy", "Symbiosis", "Parasitism"), min_taxa = 1),
       width = 24, height = 12, limitsize = FALSE)

# --- 6. KEGG level B: habitat classes of ALL KOs, current vs appeared ----------
# Same as 05 sections 3 (composition heatmap) and "Alternative view" (enrichment),
# run once per rule and shown side by side.
brite_map <- read_brite_level_b()
ko_unit <- unit_expression(paired, "ko_id", MIN_TPM, MIN_PER_MILLION)
occ_units_all <- paired |> distinct(unit = sample_unit, vent_bin, field)
ko_class <- function(min_units) {
  habitat_occupancy(ko_unit, occ_units_all, "ko_id", min_units, VENTONLY_TOLERATED) |>
    transmute(ko_id, n_det_vent, n_det_nonvent, n_det_background,
              habitat_class = as.character(habitat_class))
}
ko_hab <- full_join(ko_class(CURRENT_MIN) |> rename(class_current = habitat_class),
                    ko_class(APPEAR_MIN) |> select(ko_id, class_appeared = habitat_class),
                    by = "ko_id")
ko_transitions <- count(ko_hab, class_current, class_appeared, name = "n_kos")
print(ko_transitions, n = 40)

kegg_classes <- c("vent_only", "vent_skewed", "shared", "nonvent_skewed", "nonvent_only")
class_kegg_for <- function(class_col) {
  kk <- ko_hab |>
    transmute(ko_id, habitat_class = .data[[class_col]]) |>
    filter(habitat_class %in% kegg_classes) |>
    left_join(brite_map |> select(ko_id, a_description, description, n_cat),
              by = "ko_id", relationship = "one-to-many")
  cov <- kk |> summarise(n_ko = n_distinct(ko_id), n_mapped = n_distinct(ko_id[!is.na(description)]),
                         .by = habitat_class)
  comp <- kk |>
    filter(!is.na(description)) |>
    summarise(ko_weight = sum(1 / n_cat), .by = c(habitat_class, a_description, description)) |>
    complete(habitat_class, nesting(a_description, description), fill = list(ko_weight = 0)) |>
    left_join(cov, by = "habitat_class") |>
    mutate(pct_of_mapped = 100 * ko_weight / n_mapped)

  group_map <- c(vent_only = "Vent-associated", vent_skewed = "Vent-associated", shared = "Shared",
                 nonvent_skewed = "Non-vent-associated", nonvent_only = "Non-vent-associated")
  ko_cat <- kk |>
    filter(!is.na(description)) |>
    mutate(class_group = factor(unname(group_map[habitat_class]),
                                levels = c("Vent-associated", "Shared", "Non-vent-associated"))) |>
    distinct(ko_id, class_group, a_description, description)
  group_n <- ko_cat |> distinct(ko_id, class_group) |> count(class_group, name = "n_group")
  N <- sum(group_n$n_group)
  enrich <- ko_cat |>
    count(class_group, a_description, description, name = "k") |>
    complete(class_group, nesting(a_description, description), fill = list(k = 0L)) |>
    left_join(group_n, by = "class_group") |>
    left_join(count(ko_cat, description, name = "n_cat_total"), by = "description") |>
    mutate(expected = n_group * n_cat_total / N,
           log2_enrich = log2((k + 0.5) / (expected + 0.5)),
           p_fisher = pmap_dbl(list(k, n_group, n_cat_total), \(k, n, K)
             fisher.test(matrix(c(k, n - k, K - k, N - n - (K - k)), nrow = 2))$p.value),
           q_bh = p.adjust(p_fisher, method = "BH"), sig = q_bh <= 0.05)
  list(comp = comp, cov = cov, enrich = enrich, group_n = group_n)
}
kegg_current  <- class_kegg_for("class_current")
kegg_appeared <- class_kegg_for("class_appeared")

# check: current rule reproduces 05_habitat_class_kegg.csv (if its columns match)
ref05 <- read_csv("output-tables/05_habitat_class_kegg.csv", show_col_types = FALSE)
if (all(c("habitat_class", "description", "pct_of_mapped") %in% names(ref05))) {
  d <- inner_join(ref05, kegg_current$comp, by = c("habitat_class", "description"))
  message("[ALT_06] max |diff| vs 05_habitat_class_kegg.csv: ",
          signif(max(abs(d$pct_of_mapped.x - d$pct_of_mapped.y)), 3))
}

comp_both <- bind_rows(current = kegg_current$comp, appeared = kegg_appeared$comp, .id = "rule")
row_order <- comp_both |> summarise(w = sum(ko_weight), .by = description) |> arrange(w) |> pull(description)
cov_both <- bind_rows(current = kegg_current$cov, appeared = kegg_appeared$cov, .id = "rule") |>
  mutate(col = glue("{str_replace(habitat_class, '_', '-')}\nn = {n_ko}\n({n_mapped} mapped)"))

heat_comp <- function(r) {
  lab <- cov_both |> filter(rule == r) |> select(habitat_class, col) |> deframe()
  # a class can be empty under a rule (with >= 1 unit on both sides, a KO seen in
  # both habitats is always "shared", so the two skewed classes empty out)
  empty <- setdiff(kegg_classes, names(lab))
  lab[empty] <- paste0(str_replace(empty, "_", "-"), "\n(empty under\nthis rule)")
  comp_both |>
    filter(rule == r) |>
    mutate(habitat_class = factor(habitat_class, levels = kegg_classes),
           description = factor(description, levels = row_order),
           a_description = str_wrap(a_description, 14)) |>
    ggplot(aes(habitat_class, description, fill = pct_of_mapped)) +
    geom_tile(color = "grey10", linewidth = 0.3) +
    geom_text(aes(label = if_else(pct_of_mapped >= 1, sprintf("%.0f", pct_of_mapped), "")),
              size = 2.6, colour = "grey5") +
    scale_fill_gradient(low = "#eedac3", high = "#711518", limits = c(0, max(comp_both$pct_of_mapped)),
                        name = "% of mapped\nKOs in class") +
    scale_x_discrete(labels = lab, position = "top", drop = FALSE) +
    facet_grid(a_description ~ ., scales = "free_y", space = "free_y", switch = "y") +
    labs(x = NULL, y = NULL, title = RULE_LAB[[r]]) +
    theme_minimal(base_size = 8) +
    theme(panel.grid = element_blank(), strip.placement = "outside",
          strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1),
          axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = 0.5, size = 6.5))
}
fig_comp <- (heat_comp("current") + heat_comp("appeared") +
               theme(strip.text.y.left = element_blank(), axis.text.y = element_blank())) +
  plot_layout(nrow = 1, guides = "collect") +
  plot_annotation(title = "KEGG level-B composition of each KO habitat class",
                  subtitle = "Same KOs, two occupancy rules; % of the class's mapped KOs (a KO in n categories counts 1/n)")
ggsave(file.path(OUT_FIG, "ALT_06-levelB-composition-side-by-side.svg"), fig_comp, width = 13, height = 8.5)

enrich_both <- bind_rows(current = kegg_current$enrich, appeared = kegg_appeared$enrich, .id = "rule")
enrich_order <- kegg_current$enrich |> filter(class_group == "Vent-associated") |>
  arrange(log2_enrich) |> pull(description)
heat_enrich <- function(r) {
  gl <- (if (r == "current") kegg_current else kegg_appeared)$group_n |>
    mutate(lab = glue("{class_group}\nn = {n_group} mapped KOs")) |> select(class_group, lab) |> deframe()
  enrich_both |>
    filter(rule == r) |>
    mutate(description = factor(description, levels = enrich_order),
           a_description = str_wrap(a_description, 14)) |>
    ggplot(aes(class_group, description)) +
    geom_tile(aes(fill = log2_enrich), color = "grey10", linewidth = 0.3) +
    geom_point(data = \(d) filter(d, sig), shape = 16, size = 1.4) +
    scale_fill_gradient2(low = "#542788", mid = "white", high = "#E08214", midpoint = 0,
                         limits = c(-2, 2), oob = scales::squish, name = "log2 enrichment") +
    scale_x_discrete(labels = gl, position = "top") +
    facet_grid(a_description ~ ., scales = "free_y", space = "free_y", switch = "y") +
    labs(x = NULL, y = NULL, title = RULE_LAB[[r]]) +
    theme_minimal(base_size = 8) +
    theme(panel.grid = element_blank(), strip.placement = "outside",
          strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1),
          axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0, size = 6.5))
}
fig_enrich <- (heat_enrich("current") + heat_enrich("appeared") +
                 theme(strip.text.y.left = element_blank(), axis.text.y = element_blank())) +
  plot_layout(nrow = 1, guides = "collect") +
  plot_annotation(title = "KEGG level-B over/under-representation by habitat group",
                  subtitle = "log2(observed / expected KOs); dot = BH q <= 0.05 (Fisher); exploratory")
ggsave(file.path(OUT_FIG, "ALT_06-levelB-enrichment-side-by-side.svg"), fig_enrich, width = 11, height = 8.5)

# --- 7. Write tables -------------------------------------------------------------
write_csv(panel_habitat,          file.path(OUT_TAB, "ALT_06_panel_habitat_current_vs_appeared.csv"))
write_csv(class_transitions,      file.path(OUT_TAB, "ALT_06_panel_class_transitions.csv"))
write_csv(habitat_mode,           file.path(OUT_TAB, "ALT_06_panel_habitat_mode.csv"))
write_csv(taxon_presence,         file.path(OUT_TAB, "ALT_06_panel_taxon_presence.csv"))
write_csv(split_counts,           file.path(OUT_TAB, "ALT_06_presence_split_panel_vs_background.csv"))
write_csv(taxon_mode_summary,     file.path(OUT_TAB, "ALT_06_panel_taxon_mode_summary_appeared.csv"))
write_csv(taxon_pa_matrix,        file.path(OUT_TAB, "ALT_06_panel_taxon_pa_matrix_appeared.csv"))
write_csv(feature_taxon_breadth,  file.path(OUT_TAB, "ALT_06_panel_feature_taxon_breadth_appeared.csv"))
write_csv(ko_hab,                 file.path(OUT_TAB, "ALT_06_ko_habitat_class_current_vs_appeared.csv"))
write_csv(ko_transitions,         file.path(OUT_TAB, "ALT_06_ko_class_transitions.csv"))
write_csv(comp_both,              file.path(OUT_TAB, "ALT_06_levelB_composition_both_rules.csv"))
write_csv(enrich_both,            file.path(OUT_TAB, "ALT_06_levelB_enrichment_both_rules.csv"))
message("[ALT_06] done: tables in ", OUT_TAB, ", figures in ", OUT_FIG)
