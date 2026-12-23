# _setup.R -- sourced at the top of every script:
#   source(if (file.exists("_setup.R")) "_setup.R" else "scripts/_setup.R")
# Finds the project root, loads packages, `params`, the helpers in R/, and
# `sample_meta`. Render with `quarto render` from the project root.

# --- project root ----------------------------------------------------------------
.find_proj_root <- function(start = getwd()) {
  d <- normalizePath(start, winslash = "/", mustWork = FALSE)
  repeat {
    if (file.exists(file.path(d, "config/params.yml"))) return(d)
    if (identical(dirname(d), d)) stop("Project root not found (no config/params.yml above '",
                                       start, "').", call. = FALSE)
    d <- dirname(d)
  }
}
PROJ_ROOT <- .find_proj_root()
setwd(PROJ_ROOT)
# knitr resets the wd after each chunk; keep chunks at the root
if (isTRUE(getOption("knitr.in.progress"))) knitr::opts_knit$set(root.dir = PROJ_ROOT)

# --- packages ---------------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(glue)
  library(patchwork)
})
# Step-specific packages (tximport in 01) stay in the script that needs them.

# --- params, helpers, sample metadata -----------------------------------------------
params <- yaml::read_yaml("config/params.yml")
set.seed(params$seed)

for (f in c("data", "taxonomy", "presence", "kegg", "stats", "seed_origin")) source(file.path("R", paste0(f, ".R")))

sample_meta <- readr::read_csv("config/sample_metadata.csv", show_col_types = FALSE) |>
  resolve_sample_unit()
