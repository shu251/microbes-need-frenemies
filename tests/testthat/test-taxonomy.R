# Curated taxonomy (was the first part of test-span-helpers.R; unchanged).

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

