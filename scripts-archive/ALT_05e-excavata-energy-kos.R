# Excavata x Energy metabolism KOs: relative TPM per lineage and per sample unit
# (Sarah, 2026-12-02). Read-only extract; not part of the repo pipeline.
# Relative TPM = KO x lineage TPM / total protistan KO-mapped TPM in the unit
# (same basis as the 05c relative-TPM bubbles; KO TPM split 1/n_cat as in 05).
# KO set and class = group-level habitat class used by the 05b fig-group-levelb
# Fisher tile (ALT rule: >= 1 unit; vent-only = never in background, plume allowed).
# Run from the project root: Rscript scripts/ALT_05e-excavata-energy-kos.R
source("scripts/_setup.R"); source("scripts/ALT_params.R")

gene_origin <- function(gene) {   # same flag as 05d
  g <- coalesce(gene, "")
  case_when(
    str_detect(g, "\\b(sox[A-Z]|dsr[A-Z]|apr[AB]|nif[HDK]|nap[A-Z]|nar[GHIJ]|nir[KSBD]|nor[BC]|nosZ|amo[ABC]|hao|pmo[ABC]|mcr[ABG]|cco[NOPQ]|cyd[AB]|ppk2|sqr|srl[A-Z]|pts[A-Z]|dap[ABDEF]|flg[A-Z]|fli[A-Z])\\b") ~ "prokaryote-only marker",
    str_detect(g, "\\b(por|PFOR|hydA)\\b|E1\\.12\\.7\\.2") ~ "anaerobic-eukaryote hallmark",
    str_detect(g, "\\b(rpl[A-Z]|rps[A-Z]|rpm[A-Z]|atp[A-H]|psa[A-Z]|psb[A-Z]|pet[A-Z])\\b") &
      !str_detect(g, "\\b(RP-[LS][0-9A-Z]*e|ATPe|ATP5|UQCR|CYC1)") ~ "bacterial-type, may be organellar",
    TRUE ~ "")
}

paired <- load_paired(fields = c("Gorda Ridge", "Von Damm", "Piccard"), depth = 4)
units <- paired |> distinct(unit = sample_unit, vent_bin, field, n_reps)
brite <- read_brite_level_b()
MIN_UNITS <- c(vent = params$vent_min_units, nonvent = params$nonvent_min_units)

# group-level KO habitat class (as 05b group_hab)
grp_unit <- unit_expression(paired, c("cur_group", "ko_id"),
                            min_tpm = params$detect_min_tpm,
                            min_per_million = params$detect_min_per_million)
grp_hab <- habitat_occupancy(grp_unit, units, c("cur_group", "ko_id"),
                             MIN_UNITS, params$ventonly_tolerated_tokens)
energy_kos <- brite |> filter(description == "Energy metabolism") |> distinct(ko_id, ko_name)
exc <- grp_hab |>
  filter(cur_group == "Excavata", habitat_class != "below_filter") |>
  inner_join(energy_kos, by = "ko_id") |>
  select(ko_id, ko_name, group_class = habitat_class)
message("Excavata energy KOs: ", nrow(exc), "; vent-only: ", sum(exc$group_class == "vent_only"))

# relative TPM per unit x lineage x KO
unit_mapped <- paired |> filter(ko_id %in% brite$ko_id) |>
  summarise(mapped = sum(scaledTPM) / first(n_reps), .by = sample_unit)
ncat <- distinct(brite, ko_id, n_cat)
rel <- paired |>
  filter(cur_group == "Excavata", ko_id %in% exc$ko_id) |>
  left_join(ncat, by = "ko_id") |>
  summarise(tpm = sum(scaledTPM / n_cat) / first(n_reps),
            .by = c(sample_unit, cur_L4, ko_id)) |>
  left_join(unit_mapped, by = "sample_unit") |>
  mutate(rel_tpm = tpm / mapped)

pair_class <- read_csv("output-tables/ALT/ALT_05b_taxon_ko_habitat.csv", show_col_types = FALSE) |>
  select(cur_L4, ko_id, pair_class = habitat_class)

unit_label <- units |>
  mutate(habitat = case_when(vent_bin == "Vent" ~ "Vent",
                             str_detect(unit, "Plume") ~ "Plume", .default = "Background"),
         site = str_remove(unit, "^[^_]+_[^_]+_"),
         col = glue("{habitat} | {field} | {site}"),
         ord = match(habitat, c("Vent", "Plume", "Background"))) |>
  arrange(ord, field, site)

long <- rel |>
  left_join(unit_label |> select(sample_unit = unit, col), by = "sample_unit") |>
  mutate(lineage = str_remove(cur_L4, "^.*; "))
wide <- long |>
  select(ko_id, cur_L4, lineage, col, rel_tpm) |>
  pivot_wider(names_from = col, values_from = rel_tpm, values_fill = 0) |>
  select(ko_id, cur_L4, lineage, any_of(unit_label$col))
vcols <- grep("^Vent \\|", names(wide), value = TRUE)
pcols <- grep("^Plume \\|", names(wide), value = TRUE)
bcols <- grep("^Background \\|", names(wide), value = TRUE)

out <- exc |>
  inner_join(wide, by = "ko_id") |>
  left_join(pair_class, by = c("cur_L4", "ko_id")) |>
  mutate(gene = str_extract(ko_name, "^[^;]+"),
         origin_flag = gene_origin(ko_name),
         mean_vent = rowMeans(pick(all_of(vcols))),
         mean_plume = rowMeans(pick(all_of(pcols))),
         mean_background = rowMeans(pick(all_of(bcols))),
         n_vent_sites = rowSums(pick(all_of(vcols)) > 0)) |>
  select(ko_id, gene, ko_name, origin_flag, group_class, lineage, pair_class,
         mean_vent, mean_plume, mean_background, n_vent_sites,
         all_of(c(vcols, pcols, bcols)), cur_L4) |>
  arrange(desc(group_class == "vent_only"), desc(mean_vent))

dir <- "output-tables/ALT"
write_csv(out, file.path(dir, "ALT_05e_excavata_energy_ko_relTPM_by_site.csv"))
if (requireNamespace("writexl", quietly = TRUE))
  writexl::write_xlsx(list(by_site = out), file.path(dir, "ALT_05e_excavata_energy_ko_relTPM_by_site.xlsx"))

# --- Plot ----------------------------------------------------------------------
# Rows = lineage x KO (gene); columns = individual sample units (vent, plume,
# background); bubble size = relative TPM (share of all protistan KO-mapped TPM
# in the unit), log scale. Rows with max relative TPM < MIN_SHOW are dropped.
MIN_SHOW <- 1e-4   # 0.01% of protist expression in at least one unit
FLOOR    <- 1e-5

tab <- out
site_cols <- grep(" \\| ", names(tab), value = TRUE)

long <- tab |>
  pivot_longer(all_of(site_cols), names_to = "col", values_to = "rel") |>
  separate_wider_delim(col, " | ", names = c("habitat", "field", "site"), cols_remove = FALSE) |>
  mutate(habitat = factor(habitat, levels = c("Vent", "Plume", "Background")))

keep <- long |> summarise(mx = max(rel), .by = c(ko_id, lineage)) |> filter(mx >= MIN_SHOW)
class_lab <- c(vent_only = "Vent-only", shared = "Shared", nonvent_only = "Non-vent-only")
plot_df <- long |>
  semi_join(keep, by = c("ko_id", "lineage")) |>
  mutate(gene = str_trunc(str_remove(gene, ",.*$"), 14),
         flag = if_else(coalesce(origin_flag, "") == "prokaryote-only marker", "[prok] ", ""),
         prok = if_else(flag != "", "Prokaryote-type gene (likely bacterial contig)", "Protist-type gene"),
         row = glue("{flag}{gene} ({ko_id})"),
         class = factor(class_lab[as.character(group_class)], levels = class_lab),
         lineage = fct_infreq(lineage),
         col = factor(col, levels = site_cols))
# order rows within lineage by mean vent value
row_ord <- plot_df |> summarise(m = mean(rel[habitat == "Vent"]), .by = c(lineage, row)) |>
  arrange(lineage, m) |> mutate(key = paste(lineage, row))
plot_df <- plot_df |> mutate(key = factor(paste(lineage, row), levels = row_ord$key))

row_lab <- setNames(as.character(row_ord$row), row_ord$key)
site_lab <- setNames(str_remove(site_cols, "^[^|]+\\| "), site_cols)
hab_col <- c(Vent = color_bin[["Vent"]], Plume = "#8E7BA8", Background = color_bin[["Non-vent"]])

p <- ggplot(filter(plot_df, rel > 0), aes(col, key)) +
  geom_point(aes(size = pmax(rel, FLOOR), color = habitat, shape = prok), stroke = 0.9) +
  scale_shape_manual(values = c("Protist-type gene" = 16, "Prokaryote-type gene (likely bacterial contig)" = 1), name = NULL) +
  facet_grid(class + lineage ~ ., scales = "free_y", space = "free_y", switch = "y",
             labeller = labeller(lineage = label_wrap_gen(14))) +
  scale_y_discrete(labels = row_lab) +
  scale_x_discrete(labels = site_lab, position = "top") +
  scale_size(trans = "log10", range = c(0.3, 6), limits = c(FLOOR, NA),
             breaks = c(1e-5, 1e-4, 1e-3, 1e-2),
             labels = scales::label_percent(accuracy = 0.001, drop0trailing = TRUE),
             name = "Relative TPM\n(log scale)") +
  scale_color_manual(values = hab_col, name = NULL) +
  labs(x = NULL, y = NULL,
       title = "Excavata energy-metabolism KOs by sample site",
       caption = "Open circles, [prok] = prokaryote-only marker gene (sox, sqr, ppk2, cco, nap); best eggNOG hits are Campylobacterota,
likely carried over from shrimp episymbionts, not protist function. Relative TPM = share of all protistan KO-mapped TPM in the unit.\nRows shown if >= 0.01% in at least one unit. Class = Excavata group-level habitat class\n(ALT >= 1 unit; vent-only = never detected in background, plume allowed).") +
  guides(color = guide_legend(override.aes = list(size = 4), order = 1),
         shape = guide_legend(override.aes = list(size = 4), order = 2)) +
  theme_minimal(base_size = 9) +
  theme(axis.text = element_text(color = "black"),
        axis.text.x.top = element_text(angle = 50, hjust = 0, vjust = 0),
        axis.text.y = element_text(size = 7),
        strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold", color = "black"),
        panel.spacing.y = unit(2, "pt"),
        panel.border = element_rect(fill = NA, color = "grey85"),
        plot.caption = element_text(hjust = 0, size = 7))
n_rows <- n_distinct(plot_df$key)
ggsave("figures/ALT/ALT_05e-excavata-energy-ko-by-site.svg", p, width = 9.5, height = 2 + n_rows * 0.13, limitsize = FALSE, bg = "white")
ggsave("figures/ALT/ALT_05e-excavata-energy-ko-by-site.png", p, width = 9.5, height = 2 + n_rows * 0.13, dpi = 200, limitsize = FALSE, bg = "white")
message("rows plotted: ", n_rows)

# --- Metamonada + Anaeramoeba only (Sarah, 2026-12-02) -------------------------
ANAEROBES <- c("Metamonada (unres.)", "Anaeramoeba")
anaer_df <- filter(plot_df, lineage %in% ANAEROBES) |> mutate(key = fct_drop(key))
p_anaer <- p %+% filter(anaer_df, rel > 0) +
  labs(title = "Metamonada and Anaeramoeba energy-metabolism KOs by sample site")
n_rows_anaer <- n_distinct(anaer_df$key)
ggsave("figures/ALT/ALT_05e-anaerobes-energy-ko-by-site.svg", p_anaer, width = 9.5,
       height = 3 + n_rows_anaer * 0.16, limitsize = FALSE, bg = "white")
ggsave("figures/ALT/ALT_05e-anaerobes-energy-ko-by-site.png", p_anaer, width = 9.5,
       height = 3 + n_rows_anaer * 0.16, dpi = 200, limitsize = FALSE, bg = "white")
message("anaerobe rows plotted: ", n_rows_anaer)
