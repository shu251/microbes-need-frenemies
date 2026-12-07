# ALT_params.R -- shared override for the ALT_ versions of scripts 05-07
# (Sarah, 2026-11-28): the >= 3-unit habitat filter leaves too many KOs
# "below filter" for heterogeneous samples, so every occupancy threshold is
# lowered to "appeared" = detected in >= 1 unit.
#
# Sourced by each ALT_ script right after _setup.R, so it overrides the values
# read from config/params.yml for that run only (params.yml is not changed).
# The per-unit detection rule is unchanged: tpm >= 1 and >= 10 per million.
# Vent-only keeps the 2026-11-23 meaning: never detected in background water
# (plume detections allowed).
#
# Consequence to keep in mind: with >= 1 unit on both sides, a feature seen in
# both habitats is always "shared", so vent_skewed and nonvent_skewed are empty.

params$vent_min_units     <- 1L    # was 3 of 13 vent units
params$nonvent_min_units  <- 1L    # was 3 of 6 non-vent units
params$pair_min_units     <- 1L    # was 2 units (taxon x KO pairs, 05b turnover)
params$occupancy_min_frac <- 0.01  # was 0.30; ceiling(0.01 * n) = 1 unit for 6, 13 or 19 units

ALT_TAG <- "ALT (>= 1 unit)"
dir.create("output-tables/ALT", showWarnings = FALSE, recursive = TRUE)
dir.create("figures/ALT",       showWarnings = FALSE, recursive = TRUE)
message("[ALT] thresholds lowered to >= 1 unit (vent, non-vent, pairs, all samples); ",
        "inputs and outputs under output-tables/ALT and figures/ALT")
