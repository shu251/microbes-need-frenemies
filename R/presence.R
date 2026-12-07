# presence.R -- detection in sample units, habitat classes of taxon-specific
# functions, and the depth-thinned null.
# Replaces: span_helpers.R (overhaul 2026-12). unit_expression() and
# complete_units() unchanged apart from carrying `habitat3`; habitat_occupancy(),
# classify_habitat() and ventonly_tolerated() are replaced by habitat_presence()
# and classify_presence(). field_span(), taxon_span() and distinctness() were
# unused by 00-04 and the ALT scripts; they move to ARCHIVE with span_helpers.R.
#
# Rules (params.yml):
#   detection  = unit total >= detect_min_tpm scaledTPM AND >= detect_min_per_million
#                of the unit's retained expression. scaledTPM carries library size
#                (Soneson, Love & Robinson 2015, F1000Research 4:1521).
#   habitat    = Vent / Plume / Background (habitat3); vent-influenced = Vent + Plume.
#   class      = "appeared" rule: in a habitat when detected in >= min_units of its units.


#' One row per sample unit with its design columns
unit_table <- function(df, unit_col = "sample_unit") {
  df |>
    dplyr::distinct(unit = .data[[unit_col]], vent_bin, habitat3, field) |>
    dplyr::arrange(habitat3, field, unit)
}


#' Per-unit expression of one or more feature columns, with detection
#'
#' Sums scaledTPM within unit x feature, divides by the unit's replicate count
#' (zero-aware mean over libraries), and expresses it as a share of the unit's
#' total retained expression. The unit total is taken over ALL rows of `df`, so
#' pass the full prepped table, not a feature-filtered subset.
#'
#' @param df Prepped long table (prep_paired()) with `scaledTPM`, `n_reps`,
#'   `vent_bin`, `field` and the unit column.
#' @param by Character vector of feature columns (e.g. "ko_id", or
#'   c("cur_L4", "ko_id") for taxon x KO pairs).
#' @param min_tpm,min_per_million Detection floors.
#' @param unit_col Biological-unit column.
#' @param totals Optional unit totals (`unit`, `vent_bin`, `field`, `unit_total`)
#'   computed from the full prepped table. Pass them when `df` is a subset (e.g.
#'   only panel rows, 06), so the per-million floor uses the same denominator as
#'   the full-table call. NULL (default) computes them from `df`.
#' @return Tibble: unit, vent_bin, habitat3, field, the `by` columns, tpm, unit_total,
#'   share, per_million, detected. Only non-zero unit x feature rows; use
#'   [complete_units()] before averaging over units.
#' @export
unit_expression <- function(df, by,
                            min_tpm = param_or("detect_min_tpm", 1),
                            min_per_million = param_or("detect_min_per_million", 10),
                            unit_col = "sample_unit", totals = NULL) {
  stopifnot(all(by %in% names(df)), unit_col %in% names(df))
  df <- dplyr::mutate(df, unit = .data[[unit_col]])
  if (is.null(totals)) {
    totals <- df |>
      dplyr::summarise(unit_total = sum(scaledTPM) / dplyr::first(n_reps),
                       .by = dplyr::any_of(c("unit", "vent_bin", "habitat3", "field")))
  }
  stopifnot(all(c("unit", "vent_bin", "field", "unit_total") %in% names(totals)),
            all(unique(df$unit) %in% totals$unit))
  design <- intersect(c("vent_bin", "habitat3", "field"), names(totals))
  df |>
    dplyr::summarise(tpm = sum(scaledTPM) / dplyr::first(n_reps),
                     .by = dplyr::all_of(c("unit", by))) |>
    dplyr::left_join(totals, by = "unit") |>
    dplyr::mutate(share       = tpm / unit_total,
                  per_million = share * 1e6,
                  detected    = tpm >= min_tpm & per_million >= min_per_million) |>
    dplyr::relocate(unit, dplyr::all_of(design))
}


#' Zero-fill a unit x feature table over every unit
#'
#' Means and medians across units must count units where a feature is absent.
#' @param ue Output of [unit_expression()].
#' @param units Output of [unit_table()].
#' @param by Feature columns.
#' @export
complete_units <- function(ue, units, by) {
  ue |>
    dplyr::select(dplyr::all_of(c("unit", by, "tpm", "share", "detected"))) |>
    tidyr::complete(unit = units$unit, tidyr::nesting(!!!rlang::syms(by)),
                    fill = list(tpm = 0, share = 0, detected = FALSE)) |>
    dplyr::left_join(units, by = "unit")
}


#' Detection counts per habitat and the habitat class of each feature
#'
#' Features are usually taxon-specific functions (`by = c("cur_L4", "ko_id")`);
#' the same function works for KOs or lineages alone.
#'
#' @param ue Output of [unit_expression()] on the full prepped table.
#' @param units Output of [unit_table()].
#' @param by Feature column(s).
#' @param min_units,vent_influenced Default to params.yml.
#' @return One row per feature: n_vent, n_plume, n_background,
#'   n_vent_influenced (= n_vent + n_plume), n_fields (fields with >= 1
#'   vent-influenced unit detected), mean_share_<habitat> (mean over ALL units
#'   of that habitat, absent = 0), and `class` ([classify_presence()]).
habitat_presence <- function(ue, units, by,
                             min_units = param_or("min_units", 1),
                             vent_influenced = param_or("vent_influenced", c("Vent", "Plume"))) {
  stopifnot(all(vent_influenced %in% levels(units$habitat3)))
  complete_units(ue, units, by) |>
    dplyr::mutate(vi = habitat3 %in% vent_influenced) |>
    dplyr::summarise(
      n_vent             = sum(detected & habitat3 == "Vent"),
      n_plume            = sum(detected & habitat3 == "Plume"),
      n_background       = sum(detected & !vi),
      n_vent_influenced  = sum(detected & vi),
      n_fields           = dplyr::n_distinct(field[detected & vi]),
      mean_share_vent       = mean(share[habitat3 == "Vent"]),
      mean_share_plume      = mean(share[habitat3 == "Plume"]),
      mean_share_background = mean(share[!vi]),
      .by = dplyr::all_of(by)) |>
    dplyr::mutate(class = classify_presence(n_vent, n_plume, n_background, min_units))
}


#' Habitat class from detection counts
#'
#' vent_only: detected in >= min_units vent units and in fewer than min_units
#' background units (plume detections allowed); plume_only: in >= min_units
#' plume units, fewer than min_units vent and background units; shared: in
#' vent or plume AND background; background_only: background only;
#' not_detected: none. With min_units = 1, "fewer than 1" = never.
#' (Sarah, 2026-12-07: plume-only functions get their own class.)
#' @param n_vent,n_plume,n_background Detection counts per feature.
#' @param min_units Units needed to count as present in a habitat.
#' @return Factor with the five levels in that order.
classify_presence <- function(n_vent, n_plume, n_background, min_units = param_or("min_units", 1)) {
  v <- n_vent >= min_units
  p <- n_plume >= min_units
  b <- n_background >= min_units
  factor(dplyr::case_when(v & !b       ~ "vent_only",
                          !v & p & !b  ~ "plume_only",
                          (v | p) & b  ~ "shared",
                          b            ~ "background_only",
                          TRUE         ~ "not_detected"),
         levels = CLASS_LEVELS)
}

#' Class levels, in plotting order
CLASS_LEVELS <- c("vent_only", "plume_only", "shared", "background_only", "not_detected")


#' Depth-thinned, field-blocked null for the habitat class counts
#'
#' Why: under the "appeared" rule a deep unit detects more features just by
#' depth, so raw class counts mix habitat with sequencing depth (Nov 29 pilot:
#' 5 vent-associated vs 8 expected by chance). This null asks whether the
#' observed counts differ from what the same units give when habitat labels are
#' shuffled.
#'
#' Steps:
#'   1. Unit x feature counts = floor(unit scaledTPM), units in `units` minus `drop_units`.
#'   2. Each unit is thinned (binomial) to the smallest unit total, `n_draws`
#'      times. A feature is present in a thinned unit when its count is > 0. At
#'      common depths below 100k the 10-per-million floor is below 1, so this
#'      matches the detection rule.
#'   3. Labelings: within each field, the number of vent, plume and background
#'      units is fixed and which unit carries which label is permuted (all labelings
#'      when there are <= `max_labelings`, otherwise a random sample).
#'   4. For every draw and labeling, features are classed with
#'      [classify_presence()]; counts are averaged over draws.
#'
#' @param ue Output of [unit_expression()].
#' @param units Output of [unit_table()].
#' @param by Feature column(s).
#' @param drop_units Units left out (e.g. a very shallow unit that would set a
#'   very low common depth).
#' @return A list: `summary` (one row per class: observed = mean count over
#'   draws with the true labels; null_median, null_q05, null_q95; p_greater =
#'   share of labelings with a count >= observed; p_less = <= observed),
#'   `null` (labeling x class counts), `features` (the `by` columns plus
#'   `p_class_<class>`, the share of draws in which the feature falls in each
#'   class under the true labels), `depth`, and `n_labelings`.
presence_null <- function(ue, units, by,
                          min_units = param_or("min_units", 1),
                          vent_influenced = param_or("vent_influenced", c("Vent", "Plume")),
                          n_draws = param_or("null_draws", 10),
                          drop_units = NULL,
                          max_labelings = 2000,
                          seed = param_or("seed", 20260730)) {
  set.seed(seed)
  units <- units |>
    dplyr::filter(!unit %in% drop_units) |>
    dplyr::arrange(field, unit)

  wide <- ue |>
    dplyr::filter(unit %in% units$unit) |>
    dplyr::mutate(n = floor(tpm)) |>
    dplyr::filter(n > 0) |>
    dplyr::select(dplyr::all_of(c(by, "unit", "n"))) |>
    tidyr::pivot_wider(names_from = unit, values_from = n, values_fill = 0)
  for (u in setdiff(units$unit, names(wide))) wide[[u]] <- 0
  C   <- as.matrix(wide[, units$unit])
  tot <- colSums(C)
  depth <- min(tot)

  # labelings: units x labelings, coded 1 = Vent, 2 = Plume, 3 = Background.
  # Within each field the number of units of each habitat is fixed and which
  # unit carries which label is permuted.
  code_obs <- match(as.character(units$habitat3), c("Vent", "Plume", "Background"))
  stopifnot(!anyNA(code_obs))
  idx    <- split(seq_len(nrow(units)), units$field)
  combos <- purrr::map(idx, \(ix) {
    lab <- code_obs[ix]
    n <- length(ix); kb <- sum(lab == 3); kp <- sum(lab == 2)
    out <- list()
    for (bg in utils::combn(n, kb, simplify = FALSE)) {
      rest <- setdiff(seq_len(n), bg)
      pl_sets <- if (kp == 0) list(integer(0)) else
        utils::combn(length(rest), kp, simplify = FALSE) |> purrr::map(\(j) rest[j])
      for (pl in pl_sets) {
        g <- rep(1L, n); g[pl] <- 2L; g[bg] <- 3L
        out[[length(out) + 1]] <- g
      }
    }
    out
  })
  n_all <- prod(lengths(combos))
  enumerated <- n_all <= max_labelings
  grid <- if (enumerated) {
    expand.grid(purrr::map(combos, seq_along))
  } else {
    as.data.frame(purrr::map(combos, \(cc) sample(length(cc), max_labelings, replace = TRUE)))
  }
  labs <- apply(grid, 1, \(r) {
    g <- integer(nrow(units))
    for (f in seq_along(combos)) g[idx[[f]]] <- combos[[f]][[r[[f]]]]
    g
  })
  labs <- matrix(labs, nrow = nrow(units))

  classes <- CLASS_LEVELS
  count_classes <- function(NV, NP, NB) {
    v <- NV >= min_units; p <- NP >= min_units; b <- NB >= min_units
    rbind(vent_only = colSums(v & !b), plume_only = colSums(!v & p & !b),
          shared = colSums((v | p) & b), background_only = colSums(!v & !p & b),
          not_detected = colSums(!v & !p & !b))
  }
  # labelings in chunks to keep the feature x labeling matrices small
  chunks <- split(seq_len(ncol(labs)), ceiling(seq_len(ncol(labs)) / 200))

  null_sum <- 0; obs_sum <- 0; feat_sum <- 0
  for (d in seq_len(n_draws)) {
    M <- C
    for (j in seq_len(ncol(C))) M[, j] <- stats::rbinom(nrow(C), C[, j], depth / tot[j])
    P  <- (M > 0) * 1
    null_d <- do.call(cbind, lapply(chunks, \(ch) {
      L_ch <- labs[, ch, drop = FALSE]
      count_classes(P %*% (L_ch == 1), P %*% (L_ch == 2), P %*% (L_ch == 3))
    }))
    null_sum <- null_sum + null_d
    nv_o <- drop(P %*% (code_obs == 1)); np_o <- drop(P %*% (code_obs == 2))
    nb_o <- drop(P %*% (code_obs == 3))
    obs_sum  <- obs_sum + count_classes(matrix(nv_o), matrix(np_o), matrix(nb_o))[, 1]
    feat_sum <- feat_sum + outer(as.integer(classify_presence(nv_o, np_o, nb_o, min_units)),
                                 seq_along(classes), `==`)
  }
  null_cnt <- null_sum / n_draws
  obs_mean <- obs_sum / n_draws
  L <- ncol(null_cnt)
  p_tail <- function(hits) if (enumerated) hits / L else (1 + hits) / (1 + L)

  summary <- tibble::tibble(
    class       = factor(classes, levels = classes),
    observed    = unname(obs_mean[classes]),
    null_median = apply(null_cnt[classes, , drop = FALSE], 1, stats::median),
    null_q05    = apply(null_cnt[classes, , drop = FALSE], 1, stats::quantile, 0.05),
    null_q95    = apply(null_cnt[classes, , drop = FALSE], 1, stats::quantile, 0.95),
    p_greater   = p_tail(rowSums(null_cnt[classes, , drop = FALSE] >= obs_mean[classes] - 1e-9)),
    p_less      = p_tail(rowSums(null_cnt[classes, , drop = FALSE] <= obs_mean[classes] + 1e-9)))

  features <- dplyr::bind_cols(
    dplyr::select(wide, dplyr::all_of(by)),
    tibble::as_tibble(feat_sum / n_draws, .name_repair = \(x) paste0("p_class_", classes)))

  list(summary = summary,
       null = tibble::as_tibble(t(null_cnt)) |>
         dplyr::mutate(labeling = dplyr::row_number(), .before = 1) |>
         tidyr::pivot_longer(-labeling, names_to = "class", values_to = "count"),
       features = features, depth = depth, n_labelings = L,
       units = units$unit, enumerated = enumerated)
}
