# stats.R -- community matrices and the statistics kept in the overhaul.
# Replaces: build_matrix.R, prevalence_filter.R, stats_helpers.R, cliffs_delta.R
# (function bodies unchanged), plus enrich_fisher() (new; was inline in ALT_05/06).
#
# Kept: PERMANOVA + PERMDISP, Procrustes, VIF pruning for dbRDA (04); Cliff's
# delta on level-B shares (03, Fig 3A); Fisher + BH enrichment (06, 07).
# contrast_ranks() is only used by the banked Cliff's delta ranking in extras/.
# fgsea is dropped.

#' Build a sample x feature matrix and its Aitchison distance
#'
#' Turns a long transcript table into an abundance matrix (summing `scaledTPM`
#' within feature), then applies the robust-CLR transform and Euclidean distance
#' = robust Aitchison distance. Using one builder for both the taxonomy and
#' function matrices guarantees Q1's two matrices are constructed identically —
#' the contrast is only meaningful if they are.
#'
#' **Replicate handling.** Rows are built at the level given by `id_col`
#' (default `sample_id`, i.e. one row per physical biological replicate). Set
#' `aggregate = "mean"` to collapse replicates to their biological unit
#' (`unit_col`, default `sample_unit`) *after* per-sample abundances are formed:
#' each unit's feature vector is the mean over its replicates, **counting
#' structural zeros** (a feature absent from one replicate contributes 0 to that
#' unit's mean, not a dropped row). The robust-CLR transform and distance are
#' then computed on whichever level was requested. Use `"none"` when the
#' statistic needs the replication (PERMANOVA, betadisper); use `"mean"` when it
#' wants one observation per unit (e.g. cross-dataset ordination concordance).
#'
#' Compositional handling follows Gloor et al. 2017 (Front. Microbiol. 8:2224):
#' metatranscriptome abundances are compositional, so a CLR-family transform is
#' not optional. `rclr` tolerates the zeros that plague sparse KO tables.
#'
#' @param long A long data frame: one row per feature x sample, with columns
#'   `id_col`, a feature column, `scaledTPM`, and (if `aggregate = "mean"`)
#'   `unit_col`.
#' @param feature_col Name of the feature column (e.g. "SUPERGROUP_PHYLUM" or "KO").
#' @param min_tpm Drop rows below this `scaledTPM` before aggregating.
#' @param transform `decostand` method; default "rclr".
#' @param id_col Physical-sample id column; default "sample_id".
#' @param aggregate One of "none" (rows = replicates) or "mean" (rows = averaged
#'   biological units). Default "none".
#' @param unit_col Biological-unit column used when `aggregate = "mean"`;
#'   default "sample_unit".
#'
#' @return A list with `mat` (RAW abundances, rows x features, rows ordered by
#'   id), `z` (the same matrix after `transform`, which `dist` is built from),
#'   `dist` (a `dist` object, robust Aitchison), and `level` ("sample" or
#'   "unit"). Align metadata to `rownames(mat)` before modelling. Use `z`, not
#'   `mat`, for anything computing per-feature statistics.
#' @examples
#'   \dontrun{
#'     tax     <- build_matrix(long_df, "SUPERGROUP_PHYLUM")                 # replicates
#'     tax_avg <- build_matrix(long_df, "SUPERGROUP_PHYLUM", aggregate = "mean") # units
#'   }
#' @seealso [run_permanova()], [resolve_sample_unit()]
#' @export
build_matrix <- function(long, feature_col, min_tpm = 1, transform = "rclr",
                         id_col = "sample_id",
                         aggregate = c("none", "mean"),
                         unit_col = "sample_unit") {
  aggregate <- match.arg(aggregate)
  requireNamespace("dplyr"); requireNamespace("tidyr"); requireNamespace("tibble")
  requireNamespace("vegan")
  stopifnot(id_col %in% names(long))
  if (aggregate == "mean" && !unit_col %in% names(long)) {
    stop("aggregate = 'mean' needs the '", unit_col,
         "' column in `long` (add it via resolve_sample_unit() / the 02 join).")
  }

  # per-physical-sample feature abundances (sum scaledTPM within sample x feature)
  per_sample <- long |>
    dplyr::filter(.data$scaledTPM >= min_tpm,
                  !is.na(.data[[feature_col]]), .data[[feature_col]] != "NA") |>
    dplyr::group_by(.id = .data[[id_col]], feature = .data[[feature_col]]) |>
    dplyr::summarise(tpm = sum(.data$scaledTPM), .groups = "drop") |>
    tidyr::pivot_wider(names_from = "feature", values_from = "tpm",
                       values_fill = 0)

  if (aggregate == "mean") {
    # map each physical sample to its biological unit, then take the mean feature
    # vector over that unit's replicates (structural zeros already filled above,
    # so the mean correctly divides by the number of replicates in the unit).
    id2unit <- long |>
      dplyr::distinct(.id = .data[[id_col]], .unit = .data[[unit_col]])
    per_sample <- per_sample |>
      dplyr::left_join(id2unit, by = ".id") |>
      dplyr::select(-".id") |>
      dplyr::group_by(.data$.unit) |>
      dplyr::summarise(dplyr::across(dplyr::where(is.numeric), mean),
                       .groups = "drop") |>
      dplyr::rename(.id = ".unit")
  }

  mat <- per_sample |>
    dplyr::arrange(.data$.id) |>
    tibble::column_to_rownames(".id") |>
    as.matrix()

  z <- if (identical(transform, "rclr")) rclr_transform(mat)
       else vegan::decostand(mat, method = transform)
  d <- vegan::vegdist(z, method = "euclidean")
  # `mat` is RAW abundance; `z` is the transformed matrix `dist` was built from.
  # Per-feature statistics want `z` (see 07), never `mat`.
  list(mat = mat, z = z, dist = d,
       level = if (aggregate == "mean") "unit" else "sample")
}


#' Robust CLR with zeros kept at zero (no imputation)
#'
#' For each sample (row): log of every non-zero value minus the mean log of
#' that row's non-zero values; zeros stay 0. Euclidean distance on the result
#' is the robust Aitchison distance (Gloor et al. 2017, Front. Microbiol.
#' 8:2224), and it keeps every dimension of the data.
#'
#' **Why this is written out instead of calling `vegan::decostand("rclr")`.**
#' vegan <= 2.6-4 computed exactly this. Newer vegan versions changed the
#' default to `impute = TRUE`, which fills the zeros by OptSpace matrix
#' completion at rank `ropt = 3` and returns the rank-3 reconstruction of the
#' WHOLE matrix (the RPCA approach of Martino et al. 2019, mSystems
#' 4:e00016-19). That silently turned every distance into a 3-axis
#' approximation (found 2026-09-23: Procrustes variance captured = 1.0 at
#' k = 3). Writing the transform here makes the result independent of the
#' installed vegan version. Same convention as the per-unit rclr in
#' `05_trophic-enrichment.qmd`.
#'
#' @param mat Numeric matrix, samples in rows, non-negative abundances.
#' @return Matrix of the same shape; rows sum to 0 over their non-zero entries.
#' @export
rclr_transform <- function(mat) {
  mat <- as.matrix(mat)
  if (any(mat < 0, na.rm = TRUE)) stop("rclr needs non-negative data.", call. = FALSE)
  out <- t(apply(mat, 1, function(row) {
    nz  <- row > 0
    res <- numeric(length(row))
    res[nz] <- log(row[nz]) - mean(log(row[nz]))
    res
  }))
  dimnames(out) <- dimnames(mat)
  out
}


#' Keep only features present in at least `min_samples` samples
#'
#' A prevalence floor for compositional matrices. At fine taxonomic (or
#' functional) grain most features are singletons — present in a single library —
#' and singleton-dominated robust-Aitchison distances inflate among-sample
#' separation, and with it PERMANOVA R2 (Gloor et al. 2017, Front. Microbiol.
#' 8:2224). Filtering to features seen in at least `min_samples` libraries tests
#' fine grains on shared signal rather than noise. Apply BEFORE [build_matrix()],
#' on the same feature column and id you will build on.
#'
#' @param long Long transcript table.
#' @param feature_col Feature column name (e.g. a truncated lineage or "ko_id").
#' @param min_samples Minimum distinct samples a feature must appear in (default 2).
#' @param id_col Sample-id column (default "sample_id").
#' @param min_tpm Count a feature as present in a sample only above this TPM
#'   (default 0, i.e. any non-zero expression).
#' @return `long` filtered to features meeting the prevalence floor.
#' @seealso [build_matrix()], [lineage_depth()]
#' @export
prevalence_filter <- function(long, feature_col, min_samples = 2,
                              id_col = "sample_id", min_tpm = 0) {
  keep <- long |>
    dplyr::filter(.data$scaledTPM > min_tpm, !is.na(.data[[feature_col]])) |>
    dplyr::distinct(.feat = .data[[feature_col]], .id = .data[[id_col]]) |>
    dplyr::count(.feat, name = "n_samp") |>
    dplyr::filter(.data$n_samp >= min_samples) |>
    dplyr::pull(.feat)
  long |> dplyr::filter(.data[[feature_col]] %in% keep)
}



## Marginal PERMANOVA on one distance matrix

#' @param d A `dist` object (robust Aitchison).
#' @param meta Sample metadata, rows aligned to the labels of `d`.
#' @param formula_rhs Right-hand side, default `~ vent_bin + field`.
#' @param by `adonis2` term test; default "margin" (order-independent).
#' @param permutations,seed Permutation count and RNG seed.
#' @return A tidy data frame of terms with `Df`, `R2`, `F`, `p`.
#' @export
run_permanova <- function(d, meta, 
                          formula_rhs = ~ vent_bin + field,
                          by = "margin", 
                          permutations = 9999,
                          seed = 20260730) {
  requireNamespace("vegan"); requireNamespace("tibble") # require
  set.seed(seed)
  f <- stats::as.formula(paste("d", paste(deparse(formula_rhs), collapse = "")))
  # adonis 2 runs the permutational mutlivariate analysis of variance from a distace matrix
  a <- vegan::adonis2(f, data = meta, by = by, permutations = permutations)
  as_tibble(as.data.frame(a), rownames = "term") |>
    rename(p = dplyr::any_of("Pr(>F)"))
}

#' Dispersion check (betadisper) — report alongside every PERMANOVA
#'
#' PERMANOVA confounds location with dispersion, and that confound is worst
#' under the unbalanced design here (Anderson & Walsh 2013, Ecol. Monogr.
#' 83:557). A significant term with heterogeneous dispersion is ambiguous —
#' so this is a main-text result, not a footnote.
#'
#' @param d A `dist` object.
#' @param group Grouping factor (e.g. `meta$field`).
#' @return One-row tibble: `dispersion_p` and an interpretation `note`.
#' @export
betadisper_check <- function(d, group, permutations = 9999, seed = 20260730) {
  requireNamespace("vegan"); requireNamespace("tibble")
  set.seed(seed)
  bd <- vegan::betadisper(d, group)
  p <- vegan::permutest(bd, permutations = permutations)$tab$`Pr(>F)`[1]
  tibble::tibble(
    dispersion_p = p,
    note = if (isTRUE(p < 0.05))
      "groups differ in dispersion — interpret PERMANOVA location effect with caution"
    else
      "dispersion homogeneous — PERMANOVA location effect is clean"
  )
}

#' Procrustes / co-structure test between two ordinations (Q1, Q4)
#'
#' The honest test of whether two matrices share structure. Preferred over the
#' Mantel test, which has low power and inflated type-I error for comparing
#' distance matrices (Legendre, Fortin & Borcard 2015, MEE 6:1239;
#' Peres-Neto & Jackson 2001, Oecologia 129:169).
#'
#' @param d1,d2 Two `dist` objects on the SAME samples (same label order).
#' @param k Number of PCoA axes to superimpose.
#' @return The `protest` object (report `$t0` correlation and `$signif`).
#' @export
procrustes_test <- function(d1, d2, k = 2, permutations = 9999, seed = 20260730) {
  requireNamespace("vegan")
  set.seed(seed)
  o1 <- stats::cmdscale(d1, k = k)
  o2 <- stats::cmdscale(d2, k = k)
  vegan::protest(o1, o2, permutations = permutations)
}

#' Prune collinear predictors by variance inflation factor (Q5 RDA)
#'
#' Drops predictors above `thresh` VIF one at a time. Use before forward
#' selection so the vent-only RDA (~13 samples, ~7 geochem predictors) is not
#' overfit or dominated by collinear terms (Blanchet, Legendre & Borcard 2008,
#' Ecology 89:2623).
#'
#' @param env Data frame of numeric environmental predictors.
#' @param thresh VIF cutoff (default 10; 5 is stricter).
#' @return Character vector of retained predictor names.
#' @export
vif_select <- function(env, thresh = 10) {
  env <- env[stats::complete.cases(env), , drop = FALSE]
  keep <- names(env)
  repeat {
    if (length(keep) < 2) break
    vifs <- vapply(keep, function(v) {
      f <- stats::as.formula(paste(v, "~", paste(setdiff(keep, v), collapse = "+")))
      r2 <- summary(stats::lm(f, data = env))$r.squared
      1 / (1 - r2)
    }, numeric(1))
    if (max(vifs) < thresh) break
    keep <- setdiff(keep, names(which.max(vifs)))
  }
  keep
}


#' Cliff's delta: a sign-safe nonparametric effect size for two-group contrasts
#'
#' Ranks features (KOs) by how different they are between two groups of sample
#' units, for use as the `stats` argument to `fgsea::fgsea()`.
#'
#' delta = (# pairs where focal > other - # pairs where focal < other) /
#' (n_focal * n_other), bounded [-1, 1]. Positive means the focal group ranks
#' higher; the magnitude is the net share of cross-group unit pairs that agree
#' on the direction (Cliff 1993, Psychol Bull 114:494-509; Vargha & Delaney
#' 2000, J Educ Behav Stat 25:101-132).
#'
#' Chosen over a Wilcoxon-derived rank-biserial r, to which it is algebraically
#' equivalent, because `wilcox.test()`'s internal U convention makes the sign of
#' the result depend on factor level order - a silent way to invert every
#' enrichment direction.
#'
#' Why an effect size and not a per-feature test: the KO-level permutation
#' differential was dropped from the paper (2026-09-25) because at 13 vent and 6
#' non-vent units no permutation p survives BH. fgsea never tests a KO on its
#' own - it asks whether a gene set sits toward one end of a ranked list - so it
#' needs a ranking that is directionally honest, not one filtered to
#' individually significant features (Subramanian et al. 2005, PNAS
#' 102:15545-15550).
#'
#' @param x_focal,x_other Numeric vectors, e.g. one KO's rclr values in each
#'   group. Non-finite values are dropped before comparison.
#' @return Single numeric delta, or NA when either side is empty after dropping
#'   non-finite values.
#' @examples
#'   cliffs_delta(c(3, 4, 5), c(1, 2))    #> 1
#'   cliffs_delta(c(1, 2), c(3, 4, 5))    #> -1
#' @seealso [contrast_ranks()], [rclr_transform()]
#' @export
cliffs_delta <- function(x_focal, x_other) {
  x_focal <- x_focal[is.finite(x_focal)]
  x_other <- x_other[is.finite(x_other)]
  if (length(x_focal) == 0 || length(x_other) == 0) return(NA_real_)
  mean(outer(x_focal, x_other, function(a, b) sign(a - b)))
}


#' Per-feature Cliff's delta, focal group versus everything else
#'
#' Applies [cliffs_delta()] column-wise to a units x features matrix, splitting
#' rows into `focal` versus all other rows. Returns one signed value per
#' feature, ready to hand to `fgsea(stats = ...)` after dropping non-finite
#' entries.
#'
#' Works for any one-versus-rest split of the units: vent vs. non-vent, or one
#' vent field vs. the remaining fields. Levels other than `focal` are pooled
#' into the comparison side, so a three-field design needs one call per field
#' rather than a reshaped matrix.
#'
#' @param z Numeric matrix, sample units in (named) rows, features in (named)
#'   columns. Pass transformed values - `rclr_transform(build_matrix(...)$mat)`,
#'   not `$mat`, which is raw abundance.
#' @param group Named vector or factor of group labels, named by the same unit
#'   ids as `rownames(z)`.
#' @param focal The group level treated as positive.
#' @return Named numeric vector over `colnames(z)`; NA where a feature has no
#'   finite value on one side of the split.
#' @seealso [cliffs_delta()], [build_matrix()], [rclr_transform()]
#' @export
contrast_ranks <- function(z, group, focal) {
  stopifnot(is.matrix(z), !is.null(rownames(z)), !is.null(colnames(z)))
  missing_units <- setdiff(rownames(z), names(group))
  if (length(missing_units) > 0) {
    stop("`group` has no label for ", length(missing_units), " unit(s) in `z`: ",
         paste(utils::head(missing_units, 3), collapse = ", "), call. = FALSE)
  }
  is_focal <- group[rownames(z)] == focal
  if (!any(is_focal) || all(is_focal)) {
    stop("`focal` must split `z`'s rows into two non-empty sides (focal = \"",
         focal, "\").", call. = FALSE)
  }
  purrr::set_names(
    purrr::map_dbl(seq_len(ncol(z)),
                   function(j) cliffs_delta(z[is_focal, j], z[!is_focal, j])),
    colnames(z)
  )
}


#' Over-representation of categories in a feature set (Fisher's exact + BH)
#'
#' For each category: of the N features in the universe, n are in the set and
#' K carry the category; k carry both. One-sided tests are not used, so a
#' small log2 ratio with a low q is UNDER-representation (see the Nov 24 note
#' on Transport and catabolism).
#'
#' @param x One row per feature x category (a feature can sit in several
#'   categories). Every feature in the universe must appear at least once.
#' @param feature Column(s) identifying a feature, e.g. c("cur_L4", "ko_id").
#' @param category Category column (e.g. KEGG level B).
#' @param in_set Logical column: feature is in the tested set (e.g.
#'   class == "vent_influenced_only"). Must be constant within a feature.
#' @param .by Optional grouping column(s); the test is run within each group
#'   (e.g. per lineage), with BH across all rows returned.
#' @param alpha BH threshold; defaults to params.yml.
#' @return One row per (group x) category: k, n_set, K, N, expected,
#'   log2_ratio (0.5 pseudocount), p, q, sig.
enrich_fisher <- function(x, feature, category, in_set = "in_set", .by = NULL,
                          alpha = param_or("fdr_alpha", 0.05)) {
  feats <- x |> dplyr::distinct(dplyr::across(dplyr::all_of(c(.by, feature, in_set))))
  if (anyDuplicated(dplyr::select(feats, dplyr::all_of(c(.by, feature))))) {
    stop("`", in_set, "` is not constant within a feature.", call. = FALSE)
  }
  totals <- feats |>
    dplyr::summarise(N = dplyr::n(), n_set = sum(.data[[in_set]]), .by = dplyr::all_of(.by))
  per_cat <- x |>
    dplyr::distinct(dplyr::across(dplyr::all_of(c(.by, category, feature, in_set)))) |>
    dplyr::summarise(K = dplyr::n(), k = sum(.data[[in_set]]),
                     .by = dplyr::all_of(c(.by, category)))
  joined <- if (is.null(.by)) dplyr::cross_join(per_cat, totals) else dplyr::left_join(per_cat, totals, by = .by)
  joined |>
    dplyr::mutate(
      expected   = n_set * K / N,
      log2_ratio = log2((k + 0.5) / (expected + 0.5)),
      p = purrr::pmap_dbl(list(k, n_set, K, N), \(k, n, K, N)
            stats::fisher.test(matrix(c(k, n - k, K - k, N - n - (K - k)), nrow = 2))$p.value),
      q   = stats::p.adjust(p, method = "BH"),
      sig = q <= alpha) |>
    dplyr::relocate(dplyr::all_of(c(.by, category)), k, n_set, K, N)
}
