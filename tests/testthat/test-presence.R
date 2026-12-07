# Detection, habitat classes and the depth-thinned null (R/presence.R),
# plus the per-transcript floor in prep_paired() (R/data.R).

test_that("habitat3 splits plume from background water", {
  h <- habitat3(c("Von Damm_Vent_X18", "Piccard_Non-vent_Plume",
                  "Gorda Ridge_Non-vent_BSW", "Piccard_Non-vent_Background"),
                c("Vent", "Non-vent", "Non-vent", "Non-vent"))
  expect_equal(as.character(h), c("Vent", "Plume", "Background", "Background"))
})

test_that("detection needs both the TPM floor and the per-million floor", {
  df <- tibble(sample_unit = rep(c("shallow", "deep"), each = 2), n_reps = 1,
               vent_bin = "Vent", habitat3 = factor("Vent", levels = c("Vent", "Plume", "Background")),
               field = "F", ko_id = rep(c("K1", "K2"), 2),
               scaledTPM = c(0.5, 9999.5,     # shallow: K1 < 1 TPM
                             5, 1e6 - 5))     # deep: K1 = 5 per million
  ue <- unit_expression(df, "ko_id", min_tpm = 1, min_per_million = 10)
  expect_false(ue$detected[ue$unit == "shallow" & ue$ko_id == "K1"])
  expect_false(ue$detected[ue$unit == "deep" & ue$ko_id == "K1"])
  expect_true(all(ue$detected[ue$ko_id == "K2"]))
  expect_equal(sum(ue$share[ue$unit == "deep"]), 1)
})

test_that("classes follow the appeared rule, with plume-only as its own class", {
  cls <- classify_presence(n_vent       = c(1, 3, 0, 0, 2, 0, 0),
                           n_plume      = c(0, 0, 0, 0, 1, 2, 1),
                           n_background = c(0, 1, 2, 0, 0, 0, 1), min_units = 1)
  expect_equal(as.character(cls), c("vent_only", "shared", "background_only", "not_detected",
                                    "vent_only", "plume_only", "shared"))
  # min_units = 2: a single detection no longer counts
  cls2 <- classify_presence(c(1, 3, 0, 0), c(0, 0, 0, 2), c(0, 1, 2, 0), min_units = 2)
  expect_equal(as.character(cls2), c("not_detected", "vent_only", "background_only", "plume_only"))
})

# toy data: 2 fields, each with 2 vents, 1 plume, 1 background
lv <- c("Vent", "Plume", "Background")
toy_units <- tibble(
  sample_unit = c("A_Vent_v1", "A_Vent_v2", "A_Non-vent_Plume", "A_Non-vent_Background",
                  "B_Vent_v1", "B_Vent_v2", "B_Non-vent_Plume", "B_Non-vent_Background"),
  field = rep(c("A", "B"), each = 4),
  vent_bin = rep(c("Vent", "Vent", "Non-vent", "Non-vent"), 2)) |>
  mutate(habitat3 = habitat3(sample_unit, vent_bin))

# features: f_vent (vents only), f_plume (plume only), f_bg (background only),
# f_all (everywhere); a filler keeps every unit at the same depth
toy <- tidyr::expand_grid(toy_units, feature = c("f_vent", "f_plume", "f_bg", "f_all", "filler")) |>
  mutate(scaledTPM = case_when(
    feature == "f_vent"  & habitat3 == "Vent"       ~ 200,
    feature == "f_plume" & habitat3 == "Plume"      ~ 200,
    feature == "f_bg"    & habitat3 == "Background" ~ 200,
    feature == "f_all"                              ~ 200,
    TRUE ~ 0),
    n_reps = 1) |>
  filter(scaledTPM > 0 | feature == "filler")
toy <- toy |>
  mutate(scaledTPM = if_else(feature == "filler", 1000 - sum(scaledTPM), scaledTPM),
         .by = sample_unit)

test_that("habitat_presence counts habitats and gives plume-only its own class", {
  ue <- unit_expression(toy, "feature", min_tpm = 1, min_per_million = 10)
  hp <- habitat_presence(ue, unit_table(toy), "feature", min_units = 1,
                         vent_influenced = c("Vent", "Plume")) |>
    arrange(feature)
  got <- setNames(as.character(hp$class), hp$feature)
  expect_equal(got[["f_vent"]], "vent_only")
  expect_equal(got[["f_plume"]], "plume_only")
  expect_equal(got[["f_bg"]], "background_only")
  expect_equal(got[["f_all"]], "shared")
  expect_equal(hp$n_vent[hp$feature == "f_vent"], 4)
  expect_equal(hp$n_plume[hp$feature == "f_plume"], 2)
  expect_equal(hp$n_fields[hp$feature == "f_vent"], 2)
  expect_equal(hp$mean_share_vent[hp$feature == "f_vent"], 0.2)
})

test_that("presence_null enumerates within-field labelings and returns sane counts", {
  ue <- unit_expression(toy, "feature", min_tpm = 1, min_per_million = 10)
  nl <- presence_null(ue, unit_table(toy), "feature", min_units = 1,
                      vent_influenced = c("Vent", "Plume"), n_draws = 3, seed = 1)
  expect_equal(nl$n_labelings, 144)         # 4 x 3 (background, plume) choices per field, 2 fields
  expect_true(nl$enumerated)
  expect_equal(nl$depth, 1000)
  s <- setNames(nl$summary$observed, nl$summary$class)
  expect_equal(unname(s[c("vent_only", "plume_only", "shared", "background_only")]), c(1, 1, 2, 1))
  expect_equal(sum(nl$summary$observed), 5)  # every feature lands in one class
  expect_true(all(nl$summary$p_greater > 0 & nl$summary$p_greater <= 1))
  expect_equal(nrow(nl$features), 5)
  expect_equal(unname(rowSums(nl$features[, -1])), rep(1, 5))
})

test_that("prep_paired drops transcripts below the per-library floor before the KO split", {
  long <- tibble(
    field = "Von Damm",
    full_classification = "Eukaryota; Alveolata; Ciliophora; Spirotrichea; Euplotida",
    SUPERGROUP_0 = "Alveolata-Ciliophora", SUPERGROUP_PHYLUM = "Alveolata-Ciliophora",
    ko_id = c("K00001,K00002", "K00003", "K00004"),
    scaledTPM = c(8, 4.9, 5))
  out <- prep_paired(long, fields = "Von Damm", depth = 4L, transcript_min_tpm = 5)
  expect_setequal(out$ko_id, c("K00001", "K00002", "K00004"))
  expect_equal(out$scaledTPM[out$ko_id == "K00001"], 4)   # split after the floor: 8 / 2
  expect_equal(sum(out$scaledTPM), 13)
})

test_that("enrich_fisher counts features once per category", {
  x <- tibble(ko = c("a", "a", "b", "c", "d", "e"),
              cat = c("X", "Y", "X", "X", "Y", "Y"),
              in_set = c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE))
  e <- enrich_fisher(x, "ko", "cat", alpha = 0.05) |> arrange(cat)
  expect_equal(e$k, c(2, 1))
  expect_equal(e$K, c(3, 3))
  expect_equal(unique(e$N), 5)
  expect_equal(unique(e$n_set), 2)
})
