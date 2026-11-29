#!/usr/bin/env Rscript

# Exercise the same TreeSummarizedExperiment import path used by AntraDrishti. Loading
# packages alone does not reveal ANCOMBC's optional runtime dependencies.
suppressPackageStartupMessages({
  library(ANCOMBC)
  library(TreeSummarizedExperiment)
  library(mia)
  library(phyloseq)
  library(microbiome)
})

stopifnot("unifrac" %in% getNamespaceExports("rbiom"))

counts <- matrix(
  c(
    12, 9, 14, 11, 30, 28, 35, 32,
    20, 18, 22, 19, 8, 10, 7, 9,
    7, 6, 9, 8, 15, 17, 16, 18,
    25, 23, 27, 26, 24, 22, 25, 23,
    4, 5, 6, 5, 12, 11, 14, 13,
    16, 14, 17, 15, 6, 7, 5, 8
  ),
  nrow = 6,
  byrow = TRUE,
  dimnames = list(paste0("ASV", seq_len(6)), paste0("S", seq_len(8)))
)
metadata <- S4Vectors::DataFrame(
  group = factor(rep(c("control", "treated"), each = 4)),
  row.names = colnames(counts)
)
tse <- TreeSummarizedExperiment::TreeSummarizedExperiment(
  assays = list(counts = counts),
  colData = metadata
)

invisible(ANCOMBC::data_sanity_check(
  data = tse,
  assay_name = "counts",
  fix_formula = "group",
  group = "group",
  struc_zero = TRUE,
  global = FALSE,
  pairwise = FALSE,
  verbose = FALSE
))

cat("ANCOMBC=", as.character(packageVersion("ANCOMBC")), "\n", sep = "")
cat("MIA=", as.character(packageVersion("mia")), "\n", sep = "")
cat("PHYLOSEQ=", as.character(packageVersion("phyloseq")), "\n", sep = "")
cat("MICROBIOME=", as.character(packageVersion("microbiome")), "\n", sep = "")
cat("RBIOM=", as.character(packageVersion("rbiom")), "\n", sep = "")
cat("RBIOM_UNIFRAC_EXPORT=PASS\n")
cat("ANCOMBC_DATA_SANITY_CHECK=PASS\n")
