# =============================================================================
# 04b-coupling-talk-figure.R
# Talk figures: are protistan taxonomy and expressed function coupled?
#
# Author:  Sarah Hu (draft written with Claude, 2026-11-27)
# Status:  DRAFT. Standalone script; does not modify or depend on rendering 04.
# Intended location: scripts/04b-coupling-talk-figure.R
#
# -----------------------------------------------------------------------------
# WHAT THIS MAKES
#   Fig A  "Tether" plot (Procrustes superimposition).
#          Each of the 19 sample units appears twice: its position in the
#          taxonomy PCoA (circle) and its position in the function PCoA after
#          Procrustes rotation onto taxonomy (triangle). A line joins the two.
#          Short lines = the unit sits in the same place in both ordinations.
#          Statistic: Procrustes r and permutation p (vegan::protest), k = 2.
#          Two build-up slides precede it on the same canvas: taxonomy
#          symbols only, then function symbols only.
#          This reproduces the k = 2 row of output-tables/04_procrustes.csv
#          (r = 0.63, p = 1e-4 as of 2026-11-27).
#
#   Fig B  Distance-vs-distance scatter (Mantel).
#          Each point is one pair of sample units (19 choose 2 = 171 pairs).
#          x = taxonomic distance, y = functional distance (robust Aitchison).
#          Points are colored by the habitats of the two units in the pair.
#          Statistics: Mantel r (Spearman) and a partial Mantel r controlling
#          for habitat (same vs. different vent_bin), both by permutation.
#          NEW: these Mantel values are not computed anywhere else in the repo.
#
# WHY TWO STATISTICS
#   Procrustes compares ordination configurations and is generally more
#   powerful than Mantel (Peres-Neto & Jackson 2001, Oecologia 129:169).
#   Mantel works on the raw distances, so it does not depend on the number of
#   PCoA axes kept. Showing both answers "does it depend on k?" in a talk.
#
# CAVEATS (for the speaker notes)
#   1. Both matrices are built from the SAME transcripts (each transcript has a
#      lineage and a KO), so some shared structure is built in. Treat r as an
#      upper bound on biological coupling (same caveat as 04).
#   2. The leading PCoA axes carry the vent/non-vent split, so part of the
#      coupling can come from habitat alone. The partial Mantel and the
#      "habitat removed" Procrustes in 04 (04_procrustes_habitat_check.csv)
#      address this. Slides are kept clean; the numbers are written to the
#      stats table below for the notes.
#   3. The 171 pairs in Fig B are not independent; do not fit or report a
#      regression p-value on them. Only the permutation p is valid.
#
# INPUTS (identical to 04, so matrices match exactly)
#   - load_long_annot() via scripts/_setup.R
#   - prep_paired(depth = 4) -> prevalence_filter(taxon, 4) ->
#     prevalence_filter(ko_id, 4) -> build_matrix(aggregate = "mean",
#     unit_col = "sample_unit", transform = params$transform)
#   - R/color_order.R : color_bin (Vent / Non-vent), order_field
#
# OUTPUTS
#   figures/talk/04b_tether_1_taxonomy_only.svg / .png  (build-up slide 1)
#   figures/talk/04b_tether_2_function_only.svg / .png  (build-up slide 2)
#   figures/talk/04b_tether_procrustes.svg / .png   (16:9, 10 x 5.6 in; final)
#   figures/talk/04b_mantel_distances.svg / .png    (16:9, 10 x 5.6 in)
#   output-tables/04b_coupling_talk_stats.csv       (all r and p values)
#
# DEFAULTS CHOSEN (change in the SETTINGS block)
#   - Points colored by habitat (vent_bin: Vent / Non-vent), shape = field.
#   - Clean slides: statistic in the subtitle only, no insets.
#   - Full 16:9 slide, SVG (for editing) + PNG at 300 dpi (for PowerPoint).
#   - Base font 20 pt for projection.
#
# RUN
#   From the project root, in a terminal:
#     Rscript scripts/04b-coupling-talk-figure.R
#   or source() it in RStudio with the project open. Runtime is dominated by
#   load_long_annot() and the 9,999-permutation tests (~1-2 min).
# =============================================================================


# --- 0. Setup -----------------------------------------------------------------
# _setup.R finds the project root, loads tidyverse + vegan + patchwork, reads
# config/params.yml into `params`, and sources every helper in R/ (including
# color_order.R, prep_paired(), prevalence_filter(), build_matrix()).
source(if (file.exists("_setup.R")) "_setup.R" else "scripts/_setup.R")


# --- 1. Settings --------------------------------------------------------------
TAXON_GRAIN <- 4L                 # taxonomic rank; fixed by 02/03 (same as 04)
MIN_PREV    <- 4L                 # taxa/KOs must be in >= 4 of 21 libraries
K_AXES      <- 2L                 # PCoA axes for Procrustes (plot needs 2)
N_PERM      <- params$permutations   # 9999
SEED        <- params$seed           # 20260730

BASE_SIZE   <- 20                 # slide font size (pt)
FIG_W       <- 10                 # inches; 10 x 5.6 = 16:9
FIG_H       <- 5.6
PNG_DPI     <- 300

OUT_FIG_DIR <- "figures/talk"
OUT_TABLE   <- "output-tables/04b_coupling_talk_stats.csv"
dir.create(OUT_FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# Habitat colors come from R/color_order.R so slides match the manuscript.
# color_bin = c(Vent = "#b74a70", `Non-vent` = "#346D6E")
PAIR_COLORS <- c(
  "Vent-Vent"         = color_bin[["Vent"]],
  "Non-vent-Non-vent" = color_bin[["Non-vent"]],
  "Vent-Non-vent"     = "grey60"
)
FIELD_SHAPES <- c(`Von Damm` = 21, Piccard = 22, `Gorda Ridge` = 24)


# --- 2. Build the same taxonomy and function matrices as 04 -------------------
long <- load_long_annot()

# Shared prep: 3 fields, transcripts with both a lineage and a KO, multi-KO
# split, Opisthokonta dropped except choanoflagellates. Then the prevalence
# floor on both feature types, so a row that fails either leaves both matrices.
paired <- prep_paired(long, depth = TAXON_GRAIN) |>
  prevalence_filter("taxon", min_samples = MIN_PREV) |>
  prevalence_filter("ko_id", min_samples = MIN_PREV)

# One row per sample unit (replicate libraries are averaged to their unit)
meta <- paired |>
  distinct(sample_unit, field, vent_bin, n_reps) |>
  arrange(sample_unit) |>
  mutate(vent_bin = factor(vent_bin, levels = order_bin),
         field    = factor(field, levels = order_field))
stopifnot(n_distinct(meta$sample_unit) == nrow(meta))

# Robust Aitchison distance (rclr + Euclidean) on unit-averaged scaledTPM
tax <- build_matrix(paired, "taxon", min_tpm = 0, transform = params$transform,
                    aggregate = "mean", unit_col = "sample_unit")
fxn <- build_matrix(paired, "ko_id", min_tpm = 0, transform = params$transform,
                    aggregate = "mean", unit_col = "sample_unit")

# Same units, same order in both matrices and in meta
stopifnot(identical(labels(tax$dist), labels(fxn$dist)),
          setequal(labels(tax$dist), meta$sample_unit))
unit_ids <- labels(tax$dist)


# --- 3. Fig A: Procrustes tether plot -----------------------------------------
# PCoA of each matrix, then rotate function onto taxonomy. protest() scales
# both configurations to unit sum of squares, so the axes are unitless and
# shared; that is what lets both point sets go on one panel.
set.seed(SEED)
pcoa_tax <- stats::cmdscale(tax$dist, k = K_AXES)
pcoa_fxn <- stats::cmdscale(fxn$dist, k = K_AXES)
pt <- vegan::protest(pcoa_tax, pcoa_fxn, permutations = N_PERM)

# Long table: one row per unit x ordination
tether_pts <- bind_rows(
  as_tibble(pt$X,    .name_repair = ~ c("ax1", "ax2")) |>
    mutate(sample_unit = unit_ids, ordination = "Taxonomy"),
  as_tibble(pt$Yrot, .name_repair = ~ c("ax1", "ax2")) |>
    mutate(sample_unit = unit_ids, ordination = "Function (rotated)")
) |>
  left_join(meta, by = "sample_unit") |>
  mutate(ordination = factor(ordination,
                             levels = c("Taxonomy", "Function (rotated)")))

# Wide table: one row per unit, for the tether segments
tether_lines <- tether_pts |>
  select(sample_unit, vent_bin, ordination, ax1, ax2) |>
  pivot_wider(names_from = ordination, values_from = c(ax1, ax2)) |>
  rename(x_tax = `ax1_Taxonomy`, y_tax = `ax2_Taxonomy`,
         x_fxn = `ax1_Function (rotated)`, y_fxn = `ax2_Function (rotated)`)

# tether_slide(): one function draws every slide in the build-up sequence.
#   show  = which point sets are visible ("Taxonomy", "Function (rotated)")
#   lines = draw the tethers?
#   units = which sample units are visible (for one-at-a-time frames)
# Hidden elements are still drawn, with alpha = 0. That keeps axes, limits,
# aspect ratio and legend identical on every slide, so when you advance from
# one slide to the next in PowerPoint/Keynote nothing shifts; points just appear.
tether_slide <- function(show  = c("Taxonomy", "Function (rotated)"),
                         lines = TRUE,
                         units = unit_ids,
                         title = "Samples sit in the same place by taxonomy and by function",
                         subtitle = glue(
                           "Procrustes r = {round(pt$t0, 2)}, ",
                           "p = {format.pval(pt$signif, digits = 1, eps = 1e-4)} ",
                           "({nrow(meta)} sample units, {K_AXES} PCoA axes)")) {
  pts <- tether_pts |>
    mutate(a = as.numeric(ordination %in% show & sample_unit %in% units))
  seg <- tether_lines |>
    mutate(a = 0.7 * as.numeric(lines & sample_unit %in% units))

  ggplot() +
    geom_segment(data = seg,
                 aes(x = x_tax, y = y_tax, xend = x_fxn, yend = y_fxn,
                     color = vent_bin, alpha = a),
                 linewidth = 1, show.legend = FALSE) +
    # Taxonomy = filled circle; Function = open triangle (shape carries the
    # ordination; color carries habitat)
    geom_point(data = pts,
               aes(ax1, ax2, color = vent_bin, fill = vent_bin,
                   shape = ordination, alpha = a),
               size = 4.5, stroke = 1.3) +
    scale_alpha_identity() +
    scale_color_manual(values = color_bin, name = NULL) +
    scale_fill_manual(values = color_bin, guide = "none") +
    scale_shape_manual(values = c(Taxonomy = 21, `Function (rotated)` = 2),
                       name = NULL) +
    # legend keys stay fully visible even when that point set is hidden
    guides(color = guide_legend(override.aes = list(alpha = 1, shape = 15, size = 6)),
           shape = guide_legend(override.aes = list(alpha = 1, color = "grey20",
                                                    fill = "grey20"))) +
    coord_equal() +
    labs(title = title, subtitle = subtitle,
         x = "Procrustes axis 1", y = "Procrustes axis 2") +
    theme_classic(base_size = BASE_SIZE) +
    theme(legend.position     = "right",
          plot.title.position = "plot",
          plot.subtitle       = element_text(color = "grey30"),
          axis.text           = element_blank(),  # axes are unitless after scaling
          axis.ticks          = element_blank())
}

# Build-up sequence for the talk (same canvas on all three slides):
#   slide 1: taxonomy positions only
#   slide 2: function positions only (already rotated onto taxonomy)
#   slide 3: both, joined by tethers  = fig_tether, the final slide
# The function-only slide shows ROTATED positions, so it is not the raw
# function PCoA. That is deliberate: it lets slide 2 overlay slide 1 exactly.
fig_tether_tax <- tether_slide(
  show = "Taxonomy", lines = FALSE,
  title    = "Where each sample sits by taxonomy",
  subtitle = glue("{nrow(meta)} sample units, PCoA of taxa (robust Aitchison)"))

fig_tether_fxn <- tether_slide(
  show = "Function (rotated)", lines = FALSE,
  title    = "Where each sample sits by function",
  subtitle = glue("{nrow(meta)} sample units, PCoA of KOs, rotated onto taxonomy"))

fig_tether <- tether_slide()

fig_tether_tax
fig_tether_fxn
fig_tether


# --- 4. Fig B: Mantel distance-vs-distance scatter ----------------------------
# Habitat design matrix: 0 = same vent_bin, 1 = different. Used for the partial
# Mantel (does coupling hold after removing the shared habitat split?).
hab <- meta$vent_bin[match(unit_ids, meta$sample_unit)]
hab_dist <- stats::dist(as.numeric(hab))   # |1-1| = 0, |1-2| = 1
attr(hab_dist, "Labels") <- unit_ids

set.seed(SEED)
mt <- vegan::mantel(tax$dist, fxn$dist, method = "spearman",
                    permutations = N_PERM)
set.seed(SEED)
mt_partial <- vegan::mantel.partial(tax$dist, fxn$dist, hab_dist,
                                    method = "spearman", permutations = N_PERM)

# One row per unit pair (lower triangle only, so each pair appears once)
pair_tbl <- function(d, value_name) {
  m <- as.matrix(d)
  m[upper.tri(m, diag = TRUE)] <- NA
  as_tibble(m, rownames = "unit_a") |>
    pivot_longer(-unit_a, names_to = "unit_b", values_to = value_name) |>
    filter(!is.na(.data[[value_name]]))
}

pairs <- pair_tbl(tax$dist, "d_tax") |>
  inner_join(pair_tbl(fxn$dist, "d_fxn"), by = c("unit_a", "unit_b")) |>
  left_join(select(meta, unit_a = sample_unit, hab_a = vent_bin), by = "unit_a") |>
  left_join(select(meta, unit_b = sample_unit, hab_b = vent_bin), by = "unit_b") |>
  mutate(pair_type = case_when(
           hab_a == "Vent"     & hab_b == "Vent"     ~ "Vent-Vent",
           hab_a == "Non-vent" & hab_b == "Non-vent" ~ "Non-vent-Non-vent",
           TRUE                                      ~ "Vent-Non-vent"),
         pair_type = factor(pair_type, levels = names(PAIR_COLORS)))
stopifnot(nrow(pairs) == choose(nrow(meta), 2))

fig_mantel <- ggplot(pairs, aes(d_tax, d_fxn, fill = pair_type)) +
  geom_point(shape = 21, size = 3.5, color = "white", stroke = 0.4,
             alpha = 0.9) +
  scale_fill_manual(values = PAIR_COLORS, name = "Pair of samples") +
  labs(
    title    = "Samples that differ in taxonomy also differ in function",
    subtitle = glue("Mantel r = {round(mt$statistic, 2)}, ",
                    "p = {format.pval(mt$signif, digits = 1, eps = 1e-4)}; ",
                    "habitat held constant: r = {round(mt_partial$statistic, 2)}, ",
                    "p = {format.pval(mt_partial$signif, digits = 1, eps = 1e-4)}"),
    x = "Taxonomic distance (robust Aitchison)",
    y = "Functional distance\n(robust Aitchison)"
  ) +
  theme_classic(base_size = BASE_SIZE) +
  theme(legend.position     = "right",
        plot.title.position = "plot",
        plot.subtitle       = element_text(color = "grey30", size = BASE_SIZE * 0.75)) +
  guides(fill = guide_legend(override.aes = list(size = 5)))

fig_mantel


 # --- 5. Save figures ----------------------------------------------------------
save_slide <- function(p, stem) {
  ggsave(file.path(OUT_FIG_DIR, paste0(stem, ".svg")), p,
         width = FIG_W, height = FIG_H, device = "svg")
  ggsave(file.path(OUT_FIG_DIR, paste0(stem, ".png")), p,
         width = FIG_W, height = FIG_H, dpi = PNG_DPI, bg = "white")
}
save_slide(fig_tether_tax, "04b_tether_1_taxonomy_only")
save_slide(fig_tether_fxn, "04b_tether_2_function_only")
save_slide(fig_tether,     "04b_tether_procrustes")
save_slide(fig_mantel, "04b_mantel_distances")


# --- 6. Write statistics ------------------------------------------------------
# Every number shown on the slides, plus the partial Mantel, in one table.
coupling_talk_stats <- tribble(
  ~figure,  ~test,                                ~statistic,               ~p,                 ~n_units,
  "A",      glue("Procrustes r (k = {K_AXES})"),  pt$t0,                    pt$signif,          nrow(meta),
  "B",      "Mantel r (Spearman)",                mt$statistic,             mt$signif,          nrow(meta),
  "B",      "Partial Mantel r | habitat",         mt_partial$statistic,     mt_partial$signif,  nrow(meta)
) |>
  mutate(permutations = N_PERM, seed = SEED)

write_csv(coupling_talk_stats, OUT_TABLE)
coupling_talk_stats

# Check: Fig A's r should equal the k = 2 row of 04_procrustes.csv.
# A mismatch means the inputs to 04 changed and 04 needs a re-render.
if (file.exists("output-tables/04_procrustes.csv")) {
  r04 <- read_csv("output-tables/04_procrustes.csv", show_col_types = FALSE) |>
    filter(k_axes == K_AXES) |>
    pull(procrustes_r)
  if (length(r04) == 1 && abs(r04 - pt$t0) > 1e-6) {
    warning(glue("Procrustes r here ({round(pt$t0, 4)}) differs from ",
                 "04_procrustes.csv ({round(r04, 4)}). Re-render 04."))
  }
}

sessionInfo()
