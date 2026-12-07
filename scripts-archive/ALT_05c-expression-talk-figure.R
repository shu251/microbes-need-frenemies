# ALT version generated 2026-11-28 from 05c-expression-talk-figure.R: every occupancy threshold lowered to >= 1 unit
# (scripts/ALT_params.R); inputs/outputs under output-tables/ALT and figures/ALT. Logic unchanged.
# =============================================================================
# 05c-expression-talk-figure.R
# Talk figures: the vent environment selects for expression, not (necessarily)
# for new lineages.
#
# Author:  Sarah Hu (draft written with Claude, 2026-11-27)
# Status:  Working collection of misc talk plots being tried out (Options 1-7).
#          Standalone script; reads finished output tables from 05 and 05b, so
#          it does not re-run either one and takes a few seconds. Add new trial
#          plots as further numbered options below.
# Intended location: scripts/05c-expression-talk-figure.R
#
# -----------------------------------------------------------------------------
# THE MESSAGE
#   Vent and non-vent water hold mostly the same protistan lineages ("same
#   cast"), but those lineages put their expression into different functions
#   at vents ("different script"). Translation is the clearest case: it is the
#   category that separates vent from non-vent expression in Fig 3.
#
# WHAT THIS MAKES (all options, so you can pick one for the talk)
#   Option 1  "Same cast, different script" (two panels on one slide)
#     1A  Membership. Two stacked bars over the same lineage habitat classes
#         (05 rule, 2026-11-23: vent-associated = detected in >= 3 of 13 vent
#         units; non-vent-associated = >= 3 of 6 non-vent units; vent-only =
#         vent-associated and never detected in background water, plume
#         detections allowed).
#           bar 1: number of lineages in each class
#           bar 2: share of mean vent protistan expression in each class
#         Colors: found in both (dark grey), vent-only (rose), all other
#         classes (light grey: vent-skewed, non-vent-skewed, non-vent-only).
#         Lineages below the occupancy bar in both habitats (below_filter, 64)
#         are left out of bar 1; their expression is in bar 2's light grey so
#         bar 2 sums to 100%. Full class breakdown is in the numbers table.
#     1B  Dumbbell. Translation share of each leading lineage's own mapped
#         expression, non-vent (teal) vs vent (rose). Lineages = the 05
#         "leaders" (top 10 by mean share in each habitat) that are in the
#         shared class and detected in >= 2 units of each habitat; the top
#         N_DUMBBELL by combined mean share are drawn.
#     Saved as one slide (1A + 1B) and as each panel alone. A variant of 1B
#     with ALL qualifying leaders is also saved, so you can check that the
#     top-8 cut does not hide lineages that go the other way.
#
#   Option 2  Simple fallback: the Fig 3 translation contrast as two bars
#     (mean share of community mapped expression in translation, vent vs
#     non-vent), with a "same lineages" callout taken from bar 2 of 1A.
#
#   Option 3  Reference: who carries vent-only KO expression (Fig 4B summary)
#     Share of vent-only lineage-resolved KO expression carried by lineages
#     found in both habitats, set next to the base rate: the share of ALL vent
#     protistan expression carried by those same lineages.
#
#   Option 4  Core metabolism bubble grid (added 2026-11-28)
#     Rows = 15 leading lineages + "All protists"; columns = KEGG level-B
#     Metabolism categories + Translation (shaded reference). Paired bubbles
#     per cell: non-vent (left) vs vent (right), size = share of the lineage's
#     mapped expression in that category.
#
#   Options 5-7  Anaerobe stories (added 2026-11-28): one lineage per figure,
#     a few key KOs, vent vs non-vent, as % of all protistan expression.
#     5 Parablepharismea (bacterial-type RPs, dap, srl, pfp); 6 Anaeramoeba
#     (ccoN, napA, ppk2); 7 Metamonada (soxA, sqr, PFO + community PFO).
#     Values come from the 05d draft; see section 6c.
#
# CAVEATS (for the speaker notes)
#   1. Option 3: 96.8% of vent-only KO expression sits on shared lineages, but
#      shared lineages carry 98.4% of all vent expression (mock review,
#      2026-11-27). The 96.8% is therefore what you expect by chance: it says
#      vent-only genes are NOT concentrated in vent-only lineages, not that
#      they are concentrated in shared ones. Option 3 draws both bars so the
#      slide cannot be read as "enriched on shared lineages". Prefer Option 1.
#   2. Option 1A bar 1 vs bar 2: by count, 75% of classified lineages are
#      shared; by expression, 98.4% of vent expression is from shared
#      lineages. The expression bar is the "same cast" argument; the count bar
#      shows the rare lineages exist but contribute little.
#   3. Option 1B / 2: translation shares are of KO-mapped expression only
#      (KEGG BRITE level B; a KO in n categories counts 1/n in each), averaged
#      over the units where the lineage is detected. Higher translation share
#      is consistent with faster growth (ribosome content scales with growth
#      rate), but it is a share, so it can also rise because other categories
#      fall. Say "shift toward translation", not "more translation".
#   4. The 13 vent units are not independent of field (Von Damm has 8), and
#      the dumbbells carry no test. 05 holds the statistics; use these as
#      pictures of the 05 result, not as new results.
#
# INPUTS (written by 05; re-render 05 first if params.yml changed)
#   output-tables/05_taxon_habitat.csv        lineage habitat classes + shares
#   output-tables/05_leader_kegg_profiles.csv per-lineage KEGG level-B shares
#   output-tables/05_kegg_by_habitat.csv      community KEGG level-B shares
#   output-tables/05b_carrier_summary.csv     carriers of vent-only KOs (05b)
#   R/color_order.R                           color_bin (Vent / Non-vent)
#
# OUTPUTS (ggsave SVG to figures/)
#   figures/05c-opt1-cast-and-script.svg       Option 1, both panels
#   figures/05c-opt1a-membership.svg           Option 1A alone
#   figures/05c-opt1b-dumbbell.svg             Option 1B alone (top N)
#   figures/05c-opt1b-dumbbell-all.svg         Option 1B, all leaders
#   figures/05c-opt2-translation-bars.svg      Option 2
#   figures/05c-opt3-carriers-vs-base.svg      Option 3
#   figures/05c-opt4-core-metabolism-bubbles.svg  Option 4
#   figures/05c-opt5-story-parablepharismea.svg  Option 5 (anaerobe story 1)
#   figures/05c-opt6-story-anaeramoeba.svg       Option 6 (anaerobe story 2)
#   figures/05c-opt7-story-metamonada.svg        Option 7 (anaerobe story 3)
#   output-tables/05c_expression_talk_numbers.csv    every number on a slide
#
# RUN
#   From the project root:  Rscript scripts/05c-expression-talk-figure.R
#   or source() it in RStudio with the project open.
# =============================================================================


# --- 0. Setup -----------------------------------------------------------------
# Same entry point as 04b. _setup.R finds the project root, loads tidyverse and
# glue, and sources R/ (color_order.R). Fallback lets the draft run outside the
# repo for previews.
setup_path <- c("_setup.R", "scripts/_setup.R")
setup_path <- setup_path[file.exists(setup_path)][1]
if (!is.na(setup_path)) {
  source(setup_path)
  source(if (file.exists("ALT_params.R")) "ALT_params.R" else "scripts/ALT_params.R")  # ALT: >= 1 unit thresholds
} else {
  suppressPackageStartupMessages({ library(tidyverse); library(glue); library(patchwork) })
  source("R/color_order.R")
}


# --- 1. Settings --------------------------------------------------------------
N_DUMBBELL  <- 8L                 # lineages in the Option 1B dumbbell
MIN_UNITS_EACH <- 1L              # lineage detected in >= this many units per habitat
FOCUS_CAT   <- "Translation"      # KEGG level-B category on the slides

BASE_SIZE   <- 20                 # slide font size (pt); nothing below 18 pt
FONT        <- Sys.getenv("TALK_FONT", "Arial")   # house style: Arial
HEADER_COL  <- "#304F6E"          # Ocean Storm HEADER (slate) for titles
INK_COL     <- "#474140"          # Ocean Storm INK for body text
OUT_TABLE   <- "output-tables/ALT/ALT_05c_expression_talk_numbers.csv"

# Habitat colors from R/color_order.R (same as 04b and the manuscript):
# color_bin = c(Vent = "#b74a70", `Non-vent` = "#346D6E")

# Lineage habitat classes, in stacking order. Shared is the "same cast".
CLASS_LABELS <- c(
  shared         = "Found in both habitats",
  vent_skewed    = "Vent-skewed",
  vent_only      = "Vent-only",
  nonvent_skewed = "Non-vent-skewed",
  nonvent_only   = "Non-vent-only",
  below_filter   = "Too rare to classify"
)
# For the slide, the five minor classes collapse to two colors so the bar reads
# at a glance: vent-only (rose) and everything else (light grey). The full
# breakdown is in the numbers table (section 8).
SLIDE_CLASS <- c(shared = "Found in both habitats", vent_only = "Vent-only")
SLIDE_COLORS <- c("Found in both habitats" = "grey45",
                  "Vent-only"              = color_bin[["Vent"]],
                  "Other classes"          = "grey85")

theme_talk <- function(...) {
  theme_classic(base_size = BASE_SIZE, base_family = FONT) +
    theme(plot.title.position = "plot",
          plot.title    = element_text(color = HEADER_COL, face = "bold"),
          plot.subtitle = element_text(color = INK_COL, size = BASE_SIZE * 0.9),
          axis.text     = element_text(color = INK_COL, size = BASE_SIZE * 0.9),
          axis.title    = element_text(color = INK_COL),
          legend.text   = element_text(color = INK_COL, size = BASE_SIZE * 0.9),
          plot.margin   = margin(10, 25, 10, 10),
          ...)
}
pct <- function(x, acc = 0.1) scales::percent(x, accuracy = acc)


# --- 2. Read 05 / 05b outputs -------------------------------------------------
tax_hab      <- read_csv("output-tables/ALT/ALT_05_taxon_habitat.csv", show_col_types = FALSE)
leader_kegg  <- read_csv("output-tables/ALT/ALT_05_leader_kegg_profiles.csv", show_col_types = FALSE)
kegg_hab     <- read_csv("output-tables/ALT/ALT_05_kegg_by_habitat.csv", show_col_types = FALSE)
carriers     <- read_csv("output-tables/ALT/ALT_05b_carrier_summary.csv", show_col_types = FALSE)

stopifnot(all(tax_hab$habitat_class %in% names(CLASS_LABELS)),
          FOCUS_CAT %in% kegg_hab$description)


# --- 3. Option 1A: membership (count and expression) --------------------------
# Bar 1 counts classified lineages; bar 2 sums each class's mean share of vent
# expression (mean_share_vent is a taxon's share of a vent unit's protistan
# expression, averaged over all 13 vent units, so the column sums to 1).
membership <- bind_rows(
  tax_hab |>
    filter(habitat_class != "below_filter") |>
    count(habitat_class, name = "value") |>
    mutate(bar = "Lineages", value = value / sum(value)),
  tax_hab |>
    summarise(value = sum(mean_share_vent), .by = habitat_class) |>
    mutate(bar = "Vent expression")
) |>
  select(bar, habitat_class, value) |>
  left_join(count(tax_hab, habitat_class, name = "n_lineages"), by = "habitat_class") |>
  mutate(class_label = coalesce(SLIDE_CLASS[habitat_class], "Other classes"),
         class_label = factor(class_label, levels = rev(names(SLIDE_COLORS))),
         bar = factor(bar, levels = c("Vent expression", "Lineages"))) |>
  summarise(value = sum(value), .by = c(bar, class_label))
stopifnot(all(abs(summarise(membership, s = sum(value), .by = bar)$s - 1) < 1e-6))

n_classified   <- sum(tax_hab$habitat_class != "below_filter")
n_below        <- sum(tax_hab$habitat_class == "below_filter")
n_shared       <- sum(tax_hab$habitat_class == "shared")
n_ventonly     <- sum(tax_hab$habitat_class == "vent_only")
shared_expr    <- sum(tax_hab$mean_share_vent[tax_hab$habitat_class == "shared"])
ventonly_expr  <- sum(tax_hab$mean_share_vent[tax_hab$habitat_class == "vent_only"])
ventonly_names <- tax_hab |> filter(habitat_class == "vent_only") |> pull(taxon)

# Text inside the grey "found in both" segment of each bar
bar_labels <- tibble(
  bar = factor(c("Lineages", "Vent expression"), levels = levels(membership$bar)),
  txt = c(glue("{n_shared} of {n_classified}"), pct(shared_expr)))

fig_membership <- ggplot(membership, aes(x = value, y = bar, fill = class_label)) +
  geom_col(width = 0.7, color = "white", linewidth = 0.4) +
  geom_text(data = bar_labels, aes(x = 0.03, y = bar, label = txt), inherit.aes = FALSE,
            hjust = 0, color = "white", family = FONT,
            size = BASE_SIZE * 0.9 / .pt, fontface = "bold") +
  scale_fill_manual(values = SLIDE_COLORS, name = NULL, breaks = names(SLIDE_COLORS)) +
  scale_x_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.03)),
                     breaks = c(0, 0.5, 1)) +
  labs(title = "Same cast",
       subtitle = glue("Vent-only lineages: {n_ventonly} of {n_classified},\n",
                       "{pct(ventonly_expr)} of vent expression"),
       x = NULL, y = NULL) +
  guides(fill = guide_legend(ncol = 1, override.aes = list(color = NA))) +
  theme_talk(legend.position = "bottom", legend.justification = "left",
             axis.line.y = element_blank(), axis.ticks.y = element_blank())

fig_membership


# --- 4. Option 1B: translation dumbbell ---------------------------------------
# leader_kegg: one row per habitat x lineage x level-B category; mean_taxon_share
# is the category's share of that lineage's mapped expression, averaged over
# the units where the lineage is detected (n_units).
focus <- leader_kegg |>
  filter(description == FOCUS_CAT) |>
  select(vent_bin, cur_L4, taxon, cur_group, mean_taxon_share, n_units) |>
  pivot_wider(names_from = vent_bin, values_from = c(mean_taxon_share, n_units)) |>
  rename(share_vent = mean_taxon_share_Vent, share_nonvent = `mean_taxon_share_Non-vent`,
         n_vent = n_units_Vent, n_nonvent = `n_units_Non-vent`) |>
  inner_join(select(tax_hab, cur_L4, habitat_class, mean_share_vent, mean_share_nonvent),
             by = "cur_L4") |>
  filter(habitat_class == "shared",
         n_vent >= MIN_UNITS_EACH, n_nonvent >= MIN_UNITS_EACH) |>
  mutate(combined = mean_share_vent + mean_share_nonvent,
         delta = share_vent - share_nonvent,
         direction = if_else(delta > 0, "Higher at vents", "Lower at vents"))

dumbbell_plot <- function(d, title, subtitle) {
  d <- d |> mutate(taxon = fct_reorder(taxon, delta))
  long <- d |>
    select(taxon, Vent = share_vent, `Non-vent` = share_nonvent) |>
    pivot_longer(-taxon, names_to = "vent_bin", values_to = "share") |>
    mutate(vent_bin = factor(vent_bin, levels = order_bin))
  ggplot(d, aes(y = taxon)) +
    geom_segment(aes(x = share_nonvent, xend = share_vent, yend = taxon),
                 color = "grey65", linewidth = 2) +
    geom_point(data = long, aes(x = share, color = vent_bin), size = 5) +
    scale_color_manual(values = color_bin, name = NULL) +
    scale_x_continuous(labels = scales::percent, limits = c(0, NA),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(title = title, subtitle = subtitle,
         x = glue("{FOCUS_CAT} share of expression"), y = NULL) +
    theme_talk(legend.position = "top",
               legend.justification = "left",
               panel.grid.major.y = element_line(color = "grey92"))
}

top_dumbbell <- focus |> slice_max(combined, n = N_DUMBBELL)
n_up_top     <- sum(top_dumbbell$delta > 0)
n_up_all     <- sum(focus$delta > 0)

fig_dumbbell <- dumbbell_plot(
  top_dumbbell,
  title    = "Different script",
  subtitle = glue("{n_up_top} of {nrow(top_dumbbell)} lineages shift toward translation at vents"))

fig_dumbbell_all <- dumbbell_plot(
  focus,
  title    = "The same lineages shift toward translation at vents",
  subtitle = glue("{n_up_all} of {nrow(focus)} leading lineages go up; all {nrow(focus)} are found in both habitats"))

fig_dumbbell
fig_dumbbell_all

# Option 1 slide: both panels, membership narrower
fig_opt1 <- (fig_membership + fig_dumbbell) +
  plot_layout(widths = c(0.8, 1.2))
fig_opt1


# --- 5. Option 2: Fig 3 translation bars (fallback) ---------------------------
transl <- kegg_hab |>
  filter(description == FOCUS_CAT) |>
  select(Vent = mean_share_Vent, `Non-vent` = `mean_share_Non-vent`) |>
  pivot_longer(everything(), names_to = "vent_bin", values_to = "share") |>
  mutate(vent_bin = factor(vent_bin, levels = rev(order_bin)))

fig_transl <- ggplot(transl, aes(x = vent_bin, y = share, fill = vent_bin)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = pct(share)), vjust = -0.4, family = FONT,
            size = BASE_SIZE / .pt, color = INK_COL, fontface = "bold") +
  annotate("label", x = 1.5, y = max(transl$share) * 1.32,
           label = glue("Same lineages:\n{pct(shared_expr)} of vent expression\n",
                        "is from lineages found in both habitats"),
           family = FONT, size = BASE_SIZE * 0.9 / .pt, color = INK_COL,
           fill = "grey96", label.size = 0, label.padding = unit(0.6, "lines"),
           lineheight = 1.05) +
  scale_fill_manual(values = color_bin, guide = "none") +
  scale_y_continuous(labels = scales::percent, limits = c(0, max(transl$share) * 1.55),
                     expand = expansion(mult = c(0, 0))) +
  labs(title = "Vent protists shift expression toward translation",
       subtitle = "Mean share of protistan KO-mapped expression in translation",
       x = NULL, y = NULL) +
  theme_talk()
fig_transl


# --- 6. Option 3: who carries vent-only KO expression (Fig 4B reference) ------
# 05b_carrier_summary: for vent-only lineage-resolved KOs (taxon x KO pairs),
# the share of their summed vent expression carried by lineages of each class.
# Base rate: the share of ALL vent protistan expression carried by the shared
# class (bar 2 of Option 1A). Equal bars = no concentration either way.
carrier_shared <- carriers |>
  filter(str_starts(panel, "Vent-only"), taxon_habitat == "shared") |>
  pull(share)
stopifnot(length(carrier_shared) == 1)

carrier_df <- tibble(
  what  = c("Vent-only genes", "All vent expression"),
  share = c(carrier_shared, shared_expr)
) |>
  mutate(what = factor(what, levels = c("All vent expression", "Vent-only genes")))

fig_carriers <- ggplot(carrier_df, aes(x = share, y = what)) +
  geom_col(width = 0.6, fill = "grey55") +
  geom_text(aes(label = pct(share)), hjust = 1.1, color = "white",
            family = FONT, size = BASE_SIZE / .pt, fontface = "bold") +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(title = "Vent-only genes are expressed by the usual lineages",
       subtitle = "% of vent expression carried by lineages found in both habitats",
       x = NULL, y = NULL) +
  theme_talk(axis.line.y = element_blank(), axis.ticks.y = element_blank())
fig_carriers


# --- 6b. Option 4: core metabolism bubble grid, relative TPM ------------------
# REVISED 2026-12-02 (Sarah): bubbles are now relative TPM abundance, not each
# lineage's own profile. Per unit, bubble = (lineage x category TPM) / (total
# protistan KO-mapped TPM in that unit), then averaged over ALL units in the
# habitat (units where the lineage is absent count as 0, so every unit weighs
# equally). With one shared denominator, bubbles compare across lineages and
# the lineage rows sum (with all other lineages) to the "All protists" row.
# Two versions:
#   fig_bubbles      Vent (13) vs Non-vent (6 = 3 plume + 3 background)
#   fig_bubbles_hab3 Vent (13) / Plume (3) / Background (3)
# Needs per-unit TPM, so this section loads the paired table (built by 02) and
# the KEGG level-B map, the same inputs ALT_05 uses for kegg_long.
# Rows = the same leading shared lineages as before (`focus`, section 4).
CORE_CATS <- c(
  "Carbohydrate metabolism"              = "Carbohydrate",
  "Amino acid metabolism"                = "Amino acid",
  "Energy metabolism"                    = "Energy",
  "Lipid metabolism"                     = "Lipid",
  "Nucleotide metabolism"                = "Nucleotide",
  "Metabolism of cofactors and vitamins" = "Cofactors",
  "Glycan biosynthesis and metabolism"   = "Glycan",
  "Metabolism of other amino acids"      = "Other amino acids",
  "Translation"                          = "Translation"
)
BUBBLE_SIZE_TRANS <- "log10"  # "log10" = log scaling (lineages readable); "sqrt" = area proportional to value
LOG_FLOOR <- 1e-4             # log scale: values below 0.01% drawn at the smallest size
order_hab3 <- c("Vent", "Plume", "Background")
color_hab3 <- c(Vent = color_bin[["Vent"]], Plume = "#8E7BA8",
                Background = color_bin[["Non-vent"]])

paired_tpm <- load_paired(fields = c("Gorda Ridge", "Von Damm", "Piccard"), depth = 4)
brite_map  <- read_brite_level_b()

# Same construction as kegg_long in ALT_05: a KO in n categories splits its TPM
# equally across them; per-unit TPM = sum / replicate count.
kegg_unit_tpm <- paired_tpm |>
  inner_join(select(brite_map, ko_id, description, n_cat), by = "ko_id",
             relationship = "many-to-many") |>
  summarise(tpm = sum(scaledTPM / n_cat) / first(n_reps),
            .by = c(sample_unit, vent_bin, cur_L4, description)) |>
  mutate(hab3 = case_when(vent_bin == "Vent"            ~ "Vent",
                          str_detect(sample_unit, "Plume") ~ "Plume",
                          .default                       = "Background"))
units_tpm <- distinct(kegg_unit_tpm, sample_unit, vent_bin, hab3)
stopifnot(nrow(units_tpm) == 19, sum(units_tpm$hab3 == "Plume") == 3,
          sum(units_tpm$hab3 == "Background") == 3)

# relative TPM per unit: denominator = all protistan KO-mapped TPM in the unit
rel_unit <- kegg_unit_tpm |>
  mutate(rel = tpm / sum(tpm), .by = sample_unit) |>
  filter(description %in% names(CORE_CATS))

# lineages (zero-filled over all 19 units) plus the community row
rel_lineage <- rel_unit |>
  filter(cur_L4 %in% focus$cur_L4) |>
  select(sample_unit, cur_L4, description, rel) |>
  complete(sample_unit = units_tpm$sample_unit, cur_L4, description,
           fill = list(rel = 0)) |>
  left_join(distinct(focus, cur_L4, taxon, cur_group), by = "cur_L4")
rel_all <- rel_unit |>
  summarise(rel = sum(rel), .by = c(sample_unit, description)) |>
  complete(sample_unit = units_tpm$sample_unit, description, fill = list(rel = 0)) |>
  mutate(cur_L4 = "All", taxon = "All protists", cur_group = "All")
rel_cells <- bind_rows(rel_all, rel_lineage) |> left_join(units_tpm, by = "sample_unit")

bubble_means <- function(df, bin_col) {
  df |> summarise(share = mean(rel), n_units = n_distinct(sample_unit),
                  .by = all_of(c(bin_col, "cur_group", "taxon", "description"))) |>
    rename(bin = all_of(bin_col))
}
bubble_2 <- bubble_means(rel_cells, "vent_bin")
bubble_3 <- bubble_means(rel_cells, "hab3")

# check: community row reproduces ALT_05 kegg_by_habitat (same mapped denominator)
chk <- bubble_2 |> filter(taxon == "All protists") |>
  inner_join(kegg_hab |> select(description, Vent = mean_share_Vent,
                                `Non-vent` = `mean_share_Non-vent`) |>
               pivot_longer(-description, names_to = "bin", values_to = "ref"),
             by = c("bin", "description"))
stopifnot(nrow(chk) > 0, max(abs(chk$share - chk$ref)) < 1e-6)

row_order <- focus |>
  distinct(cur_group, taxon) |>
  mutate(cur_group = factor(cur_group, levels = SUPERGROUP_0_ordering)) |>
  arrange(cur_group, taxon) |>
  pull(taxon)

# Group layer (Sarah, 2026-12-02): rows grouped by curated group, labelled on
# the left (e.g. Ciliates). Labels follow SUPERGROUP_0_ordering.
GROUP_LABELS <- c(
  "All"                   = " ",
  "Alveolata-Dinophyta"   = "Dinoflagellates",
  "Alveolata-Myzozoa"     = "Myzozoa",
  "Alveolata-Syndiniales" = "Syndiniales",
  "Alveolata-Ciliophora"  = "Ciliates",
  "Stramenopiles"         = "Stramenopiles",
  "Rhizaria"              = "Rhizaria",
  "Excavata"              = "Excavates",
  "Hacrobia"              = "Hacrobia",
  "Amoebozoa"             = "Amoebozoa",
  "Archaeplastida"        = "Archaeplastida"
)

bubble_plot <- function(df, bins, colors, title) {
  k <- length(bins)
  offs <- setNames(seq(-0.22, 0.22, length.out = k), bins)
  grp_levels <- c("All", intersect(SUPERGROUP_0_ordering, unique(df$cur_group)))
  stopifnot(all(grp_levels %in% names(GROUP_LABELS)))
  df <- df |>
    mutate(cat = factor(CORE_CATS[description], levels = CORE_CATS),
           taxon = factor(taxon, levels = rev(c("All protists", row_order))),
           group = factor(GROUP_LABELS[cur_group], levels = GROUP_LABELS[grp_levels]),
           bin = factor(bin, levels = bins),
           x = as.numeric(cat) + offs[as.character(bin)])
  stopifnot(!anyNA(df$cat), !anyNA(df$taxon), !anyNA(df$bin), !anyNA(df$group))
  n_cols <- length(CORE_CATS)
  size_scale <- if (BUBBLE_SIZE_TRANS == "log10") {
    scale_size(range = c(0.3, 8.5), trans = "log10", limits = c(LOG_FLOOR, NA),
               breaks = c(1e-4, 1e-3, 1e-2, 1e-1),
               labels = scales::label_percent(accuracy = 0.01, drop0trailing = TRUE),
               name = "Relative TPM\n(log scale)")
  } else {
    scale_size_area(max_size = 11, breaks = c(0.001, 0.01, 0.05, 0.1),
                    labels = scales::percent, name = "Relative TPM")
  }
  df <- filter(df, share > 0)
  if (BUBBLE_SIZE_TRANS == "log10") df <- mutate(df, share = pmax(share, LOG_FLOOR))
  ggplot(df, aes(x = x, y = taxon)) +
    scale_y_discrete(drop = TRUE) +
    annotate("rect", xmin = n_cols - 0.5, xmax = n_cols + 0.5, ymin = -Inf, ymax = Inf,
             fill = "grey94") +
    geom_point(aes(size = share, fill = bin), shape = 21, color = "white", stroke = 0.3) +
    facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y") +
    size_scale +
    scale_fill_manual(values = colors, name = NULL, breaks = bins) +
    scale_x_continuous(breaks = seq_len(n_cols), labels = CORE_CATS,
                       limits = c(0.5, n_cols + 0.5), expand = expansion(0), position = "top") +
    labs(title = title, x = NULL, y = NULL) +
    guides(fill = guide_legend(override.aes = list(size = 7), order = 1),
           size = guide_legend(override.aes = list(fill = "grey55"), order = 2)) +
    theme_talk(legend.title = element_text(color = INK_COL, size = BASE_SIZE * 0.9),
               axis.line = element_blank(), axis.ticks = element_blank(),
               axis.text.x.top = element_text(size = BASE_SIZE * 0.9, angle = 40,
                                              hjust = 0, vjust = 0),
               axis.text.y = element_text(size = BASE_SIZE * 0.8),
               panel.grid.major.y = element_line(color = "grey92"),
               panel.spacing.y = unit(4, "pt"),
               strip.placement = "outside",
               strip.background = element_blank(),
               strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold",
                                                color = "black", size = BASE_SIZE * 0.75),
               legend.position = "right")
}

bubble_df <- bubble_2   # kept under the old name for section 8
fig_bubbles <- bubble_plot(bubble_2, rev(order_bin), color_bin[rev(order_bin)],
                           "Share of protistan expression: vent vs non-vent")
fig_bubbles_hab3 <- bubble_plot(bubble_3, rev(order_hab3), color_hab3[rev(order_hab3)],
                                "Share of protistan expression: vent, plume, background")
fig_bubbles
fig_bubbles_hab3


# --- 6c. Options 5-7: anaerobe stories, one lineage per figure (2026-11-28) ---
# Each figure: a few key KOs in ONE lineage, vent (rose) vs non-vent (teal).
# Value = that lineage's expression of the KO as % of ALL protistan KO-mapped
# expression, averaged over every unit in the habitat (zeros included). This is
# 05d's share_of_community (a KO in n level-B categories counts 1/n), so bars
# from different lineages and the "All protists" bar are on the same scale.
#
# Source: 05d-core-breakdown draft (output-tables/05d/05d_lineage_ko.csv and
# 05d_ko_community.csv). 05d is not in scripts/ yet, so the values used here
# are embedded below as a snapshot (run of 2026-11-28). If the 05d tables are
# present, they are read instead and checked against the snapshot.
#
# CAVEAT (speaker notes; a short version is printed on each figure):
# sox/sqr/dap/srl/cco/nap/ppk2 and bacterial-type ribosomal proteins were
# flagged as prokaryote-type by gene identity (KEGG KO) only, not by
# phylogeny. Their lineage label comes from the protist taxonomic assignment
# of the transcript; symbionts, organelles or misassigned bacterial contigs
# are all possible.
#
# Notes on gene choice (checked against the 05d tables):
#   - Story 7: soxY is left out. At vents it is mostly Selenidium (62%), not
#     Metamonada, so it does not belong on a Metamonada figure.
#   - Story 7: PFO (por/nifJ) INSIDE Metamonada goes UP at vents (0.0001% ->
#     0.009% of protistan expression) but stays ~20x below soxA. The fall in
#     PFO is community-wide (0.09% -> 0.03%), so the figure adds an
#     "All protists" PFO bar to show it.

ko_snapshot <- tribble(
  ~story, ~taxon, ~ko_id, ~gene, ~role, ~share_nonvent, ~share_vent,
  5L, "Parablepharismea", "K02864", "rplJ", "Ribosomal protein L10 (bacterial type)", 1.525953e-05, 1.944161e-02,
  5L, "Parablepharismea", "K02996", "rpsI", "Ribosomal protein S9 (bacterial type)", 4.896872e-06, 1.742424e-03,
  5L, "Parablepharismea", "K01714", "dapA", "Lysine synthesis (DAP pathway)", 9.203236e-05, 9.901190e-03,
  5L, "Parablepharismea", "K00215", "dapB", "Lysine synthesis (DAP pathway)", 5.161958e-05, 5.451426e-03,
  5L, "Parablepharismea", "K00674", "dapD", "Lysine synthesis (DAP pathway)", 1.515896e-05, 2.659545e-03,
  5L, "Parablepharismea", "K02783", "srlA", "Sorbitol PTS transporter", 7.079743e-08, 2.895200e-03,
  5L, "Parablepharismea", "K02782", "srlE", "Sorbitol PTS transporter", 7.079743e-08, 2.895200e-03,
  5L, "Parablepharismea", "K21071", "pfp", "PPi-phosphofructokinase", 1.100890e-07, 1.508138e-03,
  6L, "Anaeramoeba", "K00404", "ccoN", "cbb3 oxidase (low-O2 respiration)", 6.363918e-07, 8.315160e-04,
  6L, "Anaeramoeba", "K02567", "napA", "Periplasmic nitrate reductase", 2.809112e-07, 7.757266e-04,
  6L, "Anaeramoeba", "K22468", "ppk2", "Polyphosphate kinase 2", 7.236412e-07, 1.621412e-03,
  7L, "Metamonada (unres.)", "K17222", "soxA", "Thiosulfate oxidation (Sox)", 1.303652e-06, 1.772854e-03,
  7L, "Metamonada (unres.)", "K17218", "sqr", "Sulfide:quinone oxidoreductase", 0.000000e+00, 6.913892e-04,
  7L, "Metamonada (unres.)", "K03737", "por/nifJ", "PFO (fermentation hallmark)", 1.351830e-06, 9.350220e-05
)
# Community-wide PFO (all protists), from 05d_ko_community.csv
pfo_community <- tibble(story = 7L, taxon = "All protists", ko_id = "K03737",
                        gene = "por/nifJ", role = "PFO, all protists",
                        share_nonvent = 8.984417e-04, share_vent = 2.779108e-04)

lineage_ko_path <- "output-tables/05d/05d_lineage_ko.csv"
if (file.exists(lineage_ko_path)) {
  live <- read_csv(lineage_ko_path, show_col_types = FALSE) |>
    semi_join(ko_snapshot, by = c("taxon", "ko_id")) |>
    select(taxon, ko_id, share_nonvent = share_of_community_nonvent,
           share_vent = share_of_community_vent)
  chk <- inner_join(select(ko_snapshot, taxon, ko_id, share_vent), live,
                    by = c("taxon", "ko_id"), suffix = c("_snap", "_live"))
  if (nrow(chk) != nrow(ko_snapshot) ||
      any(abs(chk$share_vent_snap - chk$share_vent_live) > 1e-6)) {
    warning("05d tables differ from the 2026-11-28 snapshot; using the live 05d values.")
  }
  ko_snapshot <- ko_snapshot |>
    select(-share_nonvent, -share_vent) |>
    left_join(live, by = c("taxon", "ko_id"))
}

story_df <- bind_rows(ko_snapshot, pfo_community) |>
  mutate(label = if_else(taxon == "All protists", "PFO, all protists",
                         as.character(glue("{gene}: {role}"))))

CAVEAT_TXT <- "Genes flagged as bacterial-type by gene identity only (KEGG), not phylogeny."

story_plot <- function(story_id, title) {
  d <- story_df |> filter(story == story_id)
  lineage <- d$taxon[d$taxon != "All protists"][1]
  long <- d |>
    mutate(label = fct_rev(fct_inorder(label))) |>
    select(label, Vent = share_vent, `Non-vent` = share_nonvent) |>
    pivot_longer(-label, names_to = "vent_bin", values_to = "share") |>
    mutate(vent_bin = factor(vent_bin, levels = order_bin))
  ggplot(long, aes(x = share, y = label, fill = vent_bin)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7) +
    scale_fill_manual(values = color_bin, name = NULL, breaks = order_bin) +
    scale_x_continuous(labels = \(x) scales::percent(x, accuracy = 0.01),
                       breaks = scales::breaks_pretty(3),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(title = title, subtitle = lineage,
         x = "% of all protistan expression", y = NULL,
         caption = CAVEAT_TXT) +
    theme_talk(legend.position = "top", legend.justification = "left",
               axis.line.y = element_blank(), axis.ticks.y = element_blank(),
               plot.caption = element_text(color = INK_COL, size = 18,
                                           face = "italic", hjust = 0),
               plot.caption.position = "plot")
}

fig_story_ciliate   <- story_plot(5L, "Vent ciliates bring their own bacteria")
fig_story_amoeba    <- story_plot(6L, "Some amoebae breathe through partners")
fig_story_metamonad <- story_plot(7L, "Not fermenting, oxidizing sulfur")
fig_story_ciliate
fig_story_amoeba
fig_story_metamonad


# --- 7. Save figures (SVG, figures/) -----------------------------------------
ggsave("figures/ALT/ALT_05c-opt1-cast-and-script.svg",      fig_opt1,         width = 13.33, height = 7.5)
ggsave("figures/ALT/ALT_05c-opt1a-membership.svg",          fig_membership,   width = 10, height = 5.6)
ggsave("figures/ALT/ALT_05c-opt1b-dumbbell.svg",            fig_dumbbell,     width = 10, height = 5.6)
ggsave("figures/ALT/ALT_05c-opt1b-dumbbell-all.svg",        fig_dumbbell_all, width = 10, height = 5.6)
ggsave("figures/ALT/ALT_05c-opt2-translation-bars.svg",     fig_transl,       width = 10, height = 5.6)
ggsave("figures/ALT/ALT_05c-opt3-carriers-vs-base.svg",     fig_carriers,     width = 10, height = 5.6)
ggsave("figures/ALT/ALT_05c-opt4-core-metabolism-bubbles.svg", fig_bubbles,   width = 13.33, height = 7.5)
ggsave("figures/ALT/ALT_05c-opt4-core-metabolism-bubbles-3hab.svg", fig_bubbles_hab3, width = 13.33, height = 7.5)
ggsave("figures/ALT/ALT_05c-opt5-story-parablepharismea.svg", fig_story_ciliate,   width = 12, height = 7.5)
ggsave("figures/ALT/ALT_05c-opt6-story-anaeramoeba.svg",      fig_story_amoeba,    width = 12, height = 5.6)
ggsave("figures/ALT/ALT_05c-opt7-story-metamonada.svg",       fig_story_metamonad, width = 12, height = 6)


# --- 8. Write every number shown on a slide -----------------------------------
talk_numbers <- bind_rows(
  tibble(option = "1A", item = "classified lineages",              value = n_classified),
  tibble(option = "1A", item = "lineages below filter (not shown)", value = n_below),
  tibble(option = "1A", item = "shared lineages",                  value = n_shared),
  tibble(option = "1A", item = "vent-only lineages",               value = n_ventonly),
  tibble(option = "1A", item = "vent expression share, shared",    value = shared_expr),
  tax_hab |> count(habitat_class) |>
    transmute(option = "1A", item = glue("lineages, class {habitat_class}"), value = n),
  tax_hab |> summarise(value = sum(mean_share_vent), .by = habitat_class) |>
    transmute(option = "1A", item = glue("vent expression share, class {habitat_class}"), value),
  tibble(option = "1A", item = "vent expression share, vent-only", value = ventonly_expr),
  top_dumbbell |> transmute(option = "1B", item = glue("{taxon}: translation non-vent"), value = share_nonvent),
  top_dumbbell |> transmute(option = "1B", item = glue("{taxon}: translation vent"),     value = share_vent),
  tibble(option = "1B", item = "lineages higher at vents (top N)", value = n_up_top),
  tibble(option = "1B", item = "lineages higher at vents (all)",   value = n_up_all),
  tibble(option = "1B", item = "lineages in all-leaders variant",  value = nrow(focus)),
  transl |> transmute(option = "2", item = glue("translation share, {vent_bin}"), value = share),
  carrier_df |> transmute(option = "3", item = glue("shared-lineage share: {what}"), value = share),
  bubble_df |> transmute(option = "4", item = glue("{taxon} | {description} | {bin}"), value = share),
  bubble_3 |> transmute(option = "4-3hab", item = glue("{taxon} | {description} | {bin}"), value = share),
  story_df |> transmute(option = as.character(story), item = glue("{taxon} | {label} | non-vent"), value = share_nonvent),
  story_df |> transmute(option = as.character(story), item = glue("{taxon} | {label} | vent"),     value = share_vent)
) |>
  mutate(item = as.character(item))

write_csv(talk_numbers, OUT_TABLE)
print(talk_numbers, n = Inf)
message("Vent-only lineages: ", paste(ventonly_names, collapse = ", "))

sessionInfo()
