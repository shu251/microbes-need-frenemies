# Habitat-class schematic (05/05b rule of 2026-11-23): decision tree ending in one
# row of bubbles sized by count. Set show_level to "kos" or "pairs" below.
# Run from the project root: Rscript scripts/05_habitat_class_schematic.R
# Writes figures/05-habitat-class-schematic_<show_level>.svg.
# Previous dot-per-unit version: scripts/_to_delete/05_habitat_class_schematic_before_tree_2026-11-25.R
library(tidyverse)

# ---- toggle: which level the bubbles show -----------------------------------
# "kos"   = community-level KOs (05_ko_habitat_class.csv)
# "pairs" = lineage-resolved taxon x KO pairs (05b_taxon_ko_habitat.csv)
show_level <- "kos"

# Counts: output-tables/05_ko_habitat_class.csv (KOs) and 05b_taxon_ko_habitat.csv
# (taxon x KO pairs), written 2026-11-23 under the 3-of-13 / 3-of-6 rule.
class_n <- tribble(
  ~class,           ~label,            ~kos,  ~pairs,
  "vent_only",      "Vent-only",         84,    279,
  "vent_skewed",    "Vent-skewed",       45,    140,
  "shared",         "Shared",          1126,    820,
  "nonvent_skewed", "Non-vent-\nskewed", 1180, 1778,
  "nonvent_only",   "Non-vent-\nonly",  906,   2401,
  "below_filter",   "Below\nfilter",   4349,     NA)
class_pal <- c(vent_only = "#7A1F45", vent_skewed = "#D98AA8", shared = "grey75",
               nonvent_skewed = "#7FB3B4", nonvent_only = "#1F5556", below_filter = "grey90")

# tree layout: questions, leaf x positions, edges
q_nodes <- tribble(
  ~x,   ~y,  ~lab,
  5,    4,   "Detected in ≥3 of 13\nvent units?",
  2.5,  3,   "Detected in any\nbackground unit?",
  7.5,  3,   "Detected in ≥3 of 6\nnon-vent units?",
  3.5,  2,   "Detected in ≥3 of 6\nnon-vent units?",
  6.5,  2,   "Detected in any\nvent unit?")
leaf_x <- c(vent_only = 1, vent_skewed = 2.9, shared = 4.3,
            nonvent_skewed = 5.7, nonvent_only = 7.1, below_filter = 9)
leaf_y <- 1.25   # bottom of the tree = class name
edges <- tribble(
  ~x,  ~y, ~xend, ~yend,  ~ans,
  5,   4,  2.5,   3,      "yes",
  5,   4,  7.5,   3,      "no",
  2.5, 3,  1,     leaf_y, "no",
  2.5, 3,  3.5,   2,      "yes",
  3.5, 2,  2.9,   leaf_y, "no",
  3.5, 2,  4.3,   leaf_y, "yes",
  7.5, 3,  6.5,   2,      "yes",
  7.5, 3,  9,     leaf_y, "no",
  6.5, 2,  5.7,   leaf_y, "yes",
  6.5, 2,  7.1,   leaf_y, "no") %>%
  mutate(xm = (x + xend) / 2, ym = (y + yend) / 2)

level_lab <- c(kos = "Community-level\nKOs", pairs = "Lineage-resolved\ntaxon × KO\npairs")
leaves <- class_n %>%
  mutate(x = leaf_x[class], n = .data[[show_level]], y = 0.5)
bubbles <- filter(leaves, !is.na(n))

fig_class_tree <- ggplot() +
  geom_segment(data = edges, aes(x, y, xend = xend, yend = yend), colour = "grey55") +
  geom_label(data = edges, aes(xm, ym, label = ans), size = 2.8, label.size = 0,
             colour = "grey30") +
  geom_label(data = q_nodes, aes(x, y, label = lab), size = 3, lineheight = 0.9,
             label.padding = unit(0.3, "lines"), fill = "white") +
  geom_text(data = leaves, aes(x, leaf_y - 0.05, label = label), vjust = 1,
            size = 3.1, fontface = "bold", lineheight = 0.85) +
  geom_point(data = bubbles, aes(x, y, size = n, fill = class), shape = 21,
             colour = "grey30", stroke = 0.3, show.legend = FALSE) +
  geom_text(data = bubbles, aes(x + 0.13 + 0.42 * sqrt(n / max(n)), y, label = scales::comma(n)),
            hjust = 0, size = 2.8) +
  annotate("text", x = -0.9, y = 0.5, hjust = 0, size = 2.9, fontface = "bold",
           label = level_lab[[show_level]], lineheight = 0.85) +
  geom_text(data = filter(leaves, is.na(n)), aes(x, y, label = "not in\npairs table"),
            size = 2.6, colour = "grey50", lineheight = 0.85) +
  scale_fill_manual(values = class_pal) +
  scale_size_area(max_size = 22) +   # bubble AREA proportional to count
  scale_x_continuous(limits = c(-0.95, 9.8)) +
  scale_y_continuous(limits = c(0, 4.3)) +
  labs(caption = paste("Bubble area is proportional to count.",
                       "Plume units count toward non-vent but do not break vent-only.")) +
  theme_void(base_size = 11) +
  theme(plot.caption = element_text(hjust = 0, colour = "grey30", size = 8.5),
        plot.margin = margin(8, 8, 8, 8))

# stopifnot("Run from the project root" = dir.exists("figures"))
ggsave(str_glue("figures/05-habitat-class-schematic_{show_level}.svg"), fig_class_tree,
       width = 9.5, height = 4.9)
