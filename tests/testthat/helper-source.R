# Source the project helpers once for every test file.
# Run from the project root:  testthat::test_dir("tests/testthat")
root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
for (f in c("data", "taxonomy", "presence", "stats")) source(file.path(root, "R", paste0(f, ".R")))
suppressPackageStartupMessages(library(dplyr))
