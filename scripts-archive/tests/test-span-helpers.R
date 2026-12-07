# Unit tests for R/taxonomy_curated.R and R/span_helpers.R (added 2026-10-12).
# Run from the project root:  testthat::test_dir("tests/testthat")
root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
for (f in c("R/lineage_depth.R", "R/taxonomy_curated.R", "R/span_helpers.R")) source(file.path(root, f))
library(dplyr)

# --- curated lineage ----------------------------------------------------------
fc  <- c("Eukaryota; Alveolata; Dinophyta; Dinophyceae; Gymnodiniales; Gymnodinium",
         "Eukaryota; Alveolata; Dinophyta; Dinophyceae; Syndiniales; Amoebophryaceae",
         "Eukaryota; Alveolata; Dinophyta",
         "Eukaryota; Haptista; Haptophyta; Prymnesiophyceae")
sg0 <- c("Alveolata-Dinophyta", "Alveolata-Syndiniales", "Alveolata-Dinophyta", "Hacrobia")
sgp <- c("Alveolata-Dinophyta", "Alveolata-Syndiniales", "Alveolata-Dinophyta", "Hacrobia-Haptophyta")

test_that("curated lineage is nested and follows the 02 curation", {
  l2 <- curated_lineage(fc, sg0, sgp, 2)
  l3 <- curated_lineage(fc, sg0, sgp, 3)
  l4 <- curated_lineage(fc, sg0, sgp, 4)
  expect_equal(l2, c(rep("Eukaryota; Alveolata", 3), "Eukaryota; Hacrobia"))
  # Syndiniales split from Dinophyta at the phylum level
  expect_equal(l3[1:2], c("Eukaryota; Alveolata; Alveolata-Dinophyta",
                          "Eukaryota; Alveolata; Alveolata-Syndiniales"))
  # same raw class name, different curated phylum -> different grain-4 taxon
  expect_false(l4[1] == l4[2])
  expect_true(startsWith(l4[1], l3[1]))
  # lineage with only 3 real ranks is flagged unresolved at grain 4
  expect_equal(taxon_label(l4[3]), "Dinophyta (unres.)")
  # deeper ranks are appended below the curated grain 4
  expect_equal(taxon_label(curated_lineage(fc, sg0, sgp, 6)[1]), "Gymnodinium")
})

# --- habitat class --------------------------------------------------------------
test_that("habitat classes follow the occupancy rules", {
  cls <- classify_habitat(occ_vent = c(4/13, 4/13, 4/13, 0, 3/13, 0),
                          occ_nonvent = c(0, 1/6, 2/6, 2/6, 0, 1/6),
                          n_det_vent = c(4, 4, 4, 0, 3, 0),
                          n_det_nonvent = c(0, 1, 2, 2, 0, 1))
  expect_equal(as.character(cls), c("vent_only", "vent_skewed", "shared",
                                     "nonvent_only", "below_filter", "below_filter"))
})

# --- detection ------------------------------------------------------------------
test_that("detection needs both the TPM floor and the per-million floor", {
  df <- tibble(sample_unit = rep(c("shallow", "deep"), each = 2), n_reps = 1,
               vent_bin = "Vent", field = "F",
               ko_id = rep(c("K1", "K2"), 2),
               scaledTPM = c(0.5, 9999.5,        # shallow: K1 < 1 TPM
                             5, 1e6 - 5))         # deep: K1 = 5 per million
  ue <- unit_expression(df, "ko_id")
  expect_equal(ue$detected[ue$unit == "shallow" & ue$ko_id == "K1"], FALSE)
  expect_equal(ue$detected[ue$unit == "deep" & ue$ko_id == "K1"], FALSE)
  expect_true(all(ue$detected[ue$ko_id == "K2"]))
  expect_equal(sum(ue$share[ue$unit == "deep"]), 1)
})

# --- span -----------------------------------------------------------------------
car <- tibble(
  ko_id = c("Kc", "Kc", "Kp", "Kp", "Ku", "Kx", "Kx"),
  cur_L4 = c("E; A; A-D; C1", "E; A; A-D; C1", "E; A; A-D; C1", "E; A; A-D; C2",
             "E; A; A-D; D (unres.)", "E; A; A-D; C1", "E; B; B-P; C3"),
  cur_phylum = c(rep("E; A; A-D", 5), "E; A; A-D", "E; B; B-P"),
  cur_supergroup = c(rep("E; A", 6), "E; B"),
  resolved_L4 = c(TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, TRUE),
  pair_tpm = c(5, 5, 9, 1, 3, 1, 1)) |>
  summarise(pair_tpm = sum(pair_tpm), .by = c(ko_id, cur_L4, cur_phylum, cur_supergroup, resolved_L4))

test_that("conservative LCA", {
  s <- taxon_span(car, c("Kc", "Kp", "Ku", "Kx", "K0"))
  expect_equal(as.character(s$span_rank),
               c("class", "phylum", "phylum", "cross_supergroup", "no_carrier"))
  expect_equal(s$n_L4, c(1, 2, 1, 2, 0))
  expect_equal(s$dom_L4[s$ko_id == "Kp"], 0.9)
})

test_that("Delta+ is larger for carriers spread across supergroups", {
  d <- distinctness(car)
  expect_setequal(d$ko_id, c("Kp", "Kx"))
  expect_lt(d$dplus[d$ko_id == "Kp"], d$dplus[d$ko_id == "Kx"])
})
