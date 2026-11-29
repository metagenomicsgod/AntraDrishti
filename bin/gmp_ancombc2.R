#!/usr/bin/env Rscript

# Execute ANCOM-BC2 only when the study design satisfies explicit eligibility gates.

parse_args <- function(values) {
  result <- list()
  index <- 1
  while (index <= length(values)) {
    key <- sub("^--", "", values[[index]])
    if (index == length(values) || startsWith(values[[index + 1]], "--")) {
      result[[key]] <- TRUE
      index <- index + 1
    } else {
      result[[key]] <- values[[index + 1]]
      index <- index + 2
    }
  }
  result
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
report_self_test <- isTRUE(args[["report-self-test"]])
required <- if (report_self_test) {
  c("output-dir")
} else {
  c("feature-table", "taxonomy", "metadata", "group-column", "output-dir")
}
missing <- required[!required %in% names(args)]
if (length(missing)) stop(paste("Missing arguments:", paste(missing, collapse = ", ")))

`%||%` <- function(value, fallback) if (is.null(value) || !length(value) || is.na(value) || value == "") fallback else value

output_dir <- args[["output-dir"]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
result_path <- file.path(output_dir, "ancombc2_results.tsv")
summary_path <- file.path(output_dir, "ancombc2_summary.json")
report_path <- file.path(output_dir, "ancombc2_report.html")

min_group_size <- as.integer(args[["min-group-size"]] %||% "5")
prevalence_cutoff <- as.numeric(args[["prevalence-cutoff"]] %||% "0.10")
alpha <- as.numeric(args[["alpha"]] %||% "0.05")
threads <- as.integer(args[["threads"]] %||% "1")
seed <- as.integer(args[["seed"]] %||% "17")
group_column <- args[["group-column"]] %||% "group"
reference_level <- args[["reference-level"]] %||% ""
contrasts_spec <- args[["contrasts"]] %||% ""

escape_html <- function(value) {
  value <- gsub("&", "&amp;", as.character(value), fixed = TRUE)
  value <- gsub("<", "&lt;", value, fixed = TRUE)
  value <- gsub(">", "&gt;", value, fixed = TRUE)
  gsub('"', "&quot;", value, fixed = TRUE)
}

write_outputs <- function(status, message, details = list(), results = data.frame()) {
  if (!ncol(results)) results <- data.frame(feature_id = character(), stringsAsFactors = FALSE)
  write.table(results, result_path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  summary <- c(list(
    status = status,
    method = "ANCOM-BC2",
    message = message,
    group_column = group_column,
    alpha = alpha,
    prevalence_cutoff = prevalence_cutoff,
    min_group_size = min_group_size
  ), details)
  jsonlite::write_json(summary, summary_path, pretty = TRUE, auto_unbox = TRUE, na = "null")
  status_class <- if (status == "PASS") "pass" else if (status %in% c("NOT_RUN", "PARTIAL")) "warn" else "fail"
  significant <- results
  robust_columns <- grep("^diff_robust", names(results), value = TRUE)
  significance_columns <- robust_columns[!grepl("Intercept", robust_columns, ignore.case = TRUE)]
  if (length(significance_columns) && nrow(results)) {
    selected <- apply(results[, significance_columns, drop = FALSE], 1, function(row) any(as.logical(row), na.rm = TRUE))
    significant <- results[selected, , drop = FALSE]
  } else {
    significant <- results[0, , drop = FALSE]
  }
  display_columns <- intersect(c("contrast", "feature_id", "taxonomy", grep("^(lfc|q|diff_robust)", names(results), value = TRUE)), names(results))
  display_columns <- head(display_columns, 8)
  header <- paste(sprintf("<th>%s</th>", escape_html(display_columns)), collapse = "")
  rows <- ""
  if (nrow(significant) && length(display_columns)) {
    top <- head(significant, 50)
    rows <- paste(apply(top[, display_columns, drop = FALSE], 1, function(row) {
      paste0("<tr>", paste(sprintf("<td>%s</td>", escape_html(row)), collapse = ""), "</tr>")
    }), collapse = "")
  }
  if (!nzchar(rows)) rows <- sprintf('<tr><td colspan="%d">No FDR-significant feature was reported.</td></tr>', max(1, length(display_columns)))
  # Literal percent signs in an sprintf format string must be doubled.
  document <- sprintf('<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>AntraDrishti ANCOM-BC2 report</title><style>body{font:14px/1.5 Arial,sans-serif;color:#172824;max-width:1180px;margin:2rem auto;padding:0 1rem}h1{font-family:Georgia,serif}.badge{display:inline-block;padding:.3rem .7rem;border-radius:1rem;font-weight:700}.pass{background:#dff4e8;color:#12603b}.warn{background:#fff0c7;color:#754300}.fail{background:#ffe0e0;color:#8b2424}.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(160px,1fr));gap:.8rem;margin:1.2rem 0}.card{border:1px solid #d8e1dd;padding:1rem;border-radius:8px}.card strong{display:block;font-size:1.35rem}table{border-collapse:collapse;width:100%%;font-size:.82rem}th,td{padding:.55rem;border:1px solid #d8e1dd;text-align:left}th{background:#edf4f0}.scroll{overflow:auto}</style></head><body><h1>ANCOM-BC2 differential abundance</h1><span class="badge %s">%s</span><p>%s</p><div class="cards"><div class="card">Samples<strong>%s</strong></div><div class="card">Features tested<strong>%s</strong></div><div class="card">Discoveries<strong>%s</strong></div><div class="card">Reference level<strong>%s</strong></div></div><h2>FDR-significant features</h2><div class="scroll"><table><thead><tr>%s</tr></thead><tbody>%s</tbody></table></div><p>ANCOM-BC2 sensitivity analysis was enabled. Interpret effect coefficients relative to the recorded reference level and review the complete TSV before reporting.</p></body></html>',
    status_class, escape_html(status), escape_html(message),
    escape_html(details$samples %||% "-"), escape_html(details$features_tested %||% "-"),
    escape_html(details$significant_results %||% 0), escape_html(details$reference_level %||% "-"),
    header, rows)
  writeLines(document, report_path, useBytes = TRUE)
  invisible(summary)
}

if (!requireNamespace("jsonlite", quietly = TRUE)) stop("The pinned ANCOM-BC2 environment is missing jsonlite")

if (report_self_test) {
  self_test_results <- data.frame(
    contrast = "treated vs control",
    feature_id = "ASV1",
    taxonomy = "Bacteria; Test organism",
    lfc_group_treated = 1.25,
    q_group_treated = 0.01,
    diff_robust_group_treated = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  write_outputs(
    "PASS",
    "ANCOM-BC2 report renderer self-test.",
    list(samples = 10, features_tested = 1, significant_results = 1, reference_level = "control"),
    self_test_results
  )
  rendered <- paste(readLines(report_path, warn = FALSE), collapse = "\n")
  if (!grepl("width:100%", rendered, fixed = TRUE)) stop("ANCOM-BC2 report CSS was not rendered correctly")
  if (!grepl("Test organism", rendered, fixed = TRUE)) stop("ANCOM-BC2 report table was not rendered correctly")
  quit(status = 0)
}

if (!requireNamespace("ANCOMBC", quietly = TRUE)) stop("The pinned ANCOM-BC2 environment is missing ANCOMBC")
if (!requireNamespace("TreeSummarizedExperiment", quietly = TRUE)) stop("The pinned ANCOM-BC2 environment is missing TreeSummarizedExperiment")
if (!requireNamespace("mia", quietly = TRUE)) stop("The pinned ANCOM-BC2 environment is missing mia")
if (!requireNamespace("phyloseq", quietly = TRUE)) stop("The pinned ANCOM-BC2 environment is missing phyloseq")
if (!requireNamespace("microbiome", quietly = TRUE)) stop("The pinned ANCOM-BC2 environment is missing microbiome")
if (!requireNamespace("rbiom", quietly = TRUE)) stop("The pinned ANCOM-BC2 environment is missing rbiom")
if (!("unifrac" %in% getNamespaceExports("rbiom"))) {
  stop("The installed rbiom is incompatible with mia: rbiom::unifrac is not exported")
}
if (!requireNamespace("S4Vectors", quietly = TRUE)) stop("The pinned ANCOM-BC2 environment is missing S4Vectors")

read_feature_table <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- lines[!grepl("^# Constructed", lines)]
  connection <- textConnection(paste(lines, collapse = "\n"))
  on.exit(close(connection))
  read.delim(connection, check.names = FALSE, comment.char = "", quote = "", stringsAsFactors = FALSE)
}

feature_table <- read_feature_table(args[["feature-table"]])
metadata <- read.csv(args[["metadata"]], check.names = FALSE, stringsAsFactors = FALSE)
taxonomy <- read.delim(args[["taxonomy"]], check.names = FALSE, stringsAsFactors = FALSE, comment.char = "", quote = "")

if (ncol(feature_table) < 2) stop("Feature table has no sample columns")
names(feature_table)[1] <- "feature_id"
if (!"sample_id" %in% names(metadata)) stop("Metadata must contain sample_id")
if (!group_column %in% names(metadata)) stop(paste("Metadata does not contain group column", group_column))

sample_columns <- intersect(names(feature_table)[-1], metadata$sample_id)
metadata <- metadata[match(sample_columns, metadata$sample_id), , drop = FALSE]
valid <- !is.na(metadata[[group_column]]) & nzchar(trimws(metadata[[group_column]]))
metadata <- metadata[valid, , drop = FALSE]
sample_columns <- sample_columns[valid]
metadata[[group_column]] <- trimws(as.character(metadata[[group_column]]))

eligibility_details <- list(
  version = as.character(utils::packageVersion("ANCOMBC")),
  samples = length(sample_columns),
  features_input = nrow(feature_table),
  group_sizes = as.list(table(metadata[[group_column]])),
  requested_contrasts = contrasts_spec
)

counts_all <- as.matrix(feature_table[, sample_columns, drop = FALSE])
suppressWarnings(storage.mode(counts_all) <- "numeric")
if (any(!is.finite(counts_all)) || any(counts_all < 0)) stop("Feature table contains invalid or negative counts")
if (any(abs(counts_all - round(counts_all)) > 1e-8)) {
  write_outputs("NOT_RUN", "ANCOM-BC2 requires raw integer counts; the supplied table contains non-integer abundance values.", eligibility_details)
  quit(status = 0)
}
counts_all <- round(counts_all)
rownames(counts_all) <- make.unique(as.character(feature_table$feature_id))

parse_contrasts <- function(specification) {
  if (!nzchar(trimws(specification))) return(list())
  pairs <- list()
  for (item in strsplit(specification, ",", fixed = TRUE)[[1]]) {
    levels <- trimws(strsplit(item, ":", fixed = TRUE)[[1]])
    if (length(levels) != 2 || any(!nzchar(levels)) || levels[[1]] == levels[[2]]) {
      stop(sprintf("Invalid contrast '%s'; expected reference:comparison", item))
    }
    pairs[[length(pairs) + 1]] <- list(reference = levels[[1]], comparison = levels[[2]])
  }
  pairs
}

contrast_pairs <- parse_contrasts(contrasts_spec)
available_groups <- unique(metadata[[group_column]])
if (!length(contrast_pairs)) {
  if (length(available_groups) != 2) {
    write_outputs("NOT_RUN", "Provide exactly two populated groups or pre-specified reference:comparison pairs through ancombc2_contrasts.", eligibility_details)
    quit(status = 0)
  }
  selected_reference <- reference_level
  if (!nzchar(selected_reference)) selected_reference <- sort(available_groups)[[1]]
  if (!selected_reference %in% available_groups) stop("Configured ANCOM-BC2 reference level is absent from metadata")
  contrast_pairs <- list(list(
    reference = selected_reference,
    comparison = setdiff(available_groups, selected_reference)[[1]]
  ))
}

taxonomy_ids <- intersect(c("feature_id", "Feature ID", "Feature.ID"), names(taxonomy))
taxonomy_values <- intersect(c("consensus_taxonomy", "Taxon", "taxonomy"), names(taxonomy))
taxonomy_id <- if (length(taxonomy_ids)) taxonomy_ids[[1]] else NULL
taxonomy_value <- if (length(taxonomy_values)) taxonomy_values[[1]] else NULL

rbind_fill <- function(frames) {
  columns <- unique(unlist(lapply(frames, names), use.names = FALSE))
  prepared <- lapply(frames, function(frame) {
    missing_columns <- setdiff(columns, names(frame))
    for (column in missing_columns) frame[[column]] <- rep(NA, nrow(frame))
    frame[, columns, drop = FALSE]
  })
  do.call(rbind, prepared)
}

all_results <- list()
contrast_summaries <- list()
for (pair_index in seq_along(contrast_pairs)) {
  pair <- contrast_pairs[[pair_index]]
  contrast_label <- sprintf("%s vs %s", pair$comparison, pair$reference)
  absent <- setdiff(c(pair$reference, pair$comparison), available_groups)
  if (length(absent)) {
    contrast_summaries[[pair_index]] <- list(
      contrast = contrast_label, status = "NOT_RUN",
      message = sprintf("Metadata does not contain: %s", paste(absent, collapse = ", "))
    )
    next
  }

  selected <- metadata[[group_column]] %in% c(pair$reference, pair$comparison)
  contrast_metadata <- metadata[selected, , drop = FALSE]
  contrast_columns <- contrast_metadata$sample_id
  group_sizes <- table(contrast_metadata[[group_column]])
  if (any(group_sizes < min_group_size)) {
    contrast_summaries[[pair_index]] <- list(
      contrast = contrast_label, status = "NOT_RUN", group_sizes = as.list(group_sizes),
      message = sprintf("Every group must contain at least %d samples.", min_group_size)
    )
    next
  }

  confounded_batch <- ""
  for (batch_column in intersect(c("extraction_batch", "library_batch", "sequencing_run"), names(contrast_metadata))) {
    batch_values <- trimws(as.character(contrast_metadata[[batch_column]]))
    populated <- nzchar(batch_values)
    if (sum(populated) && length(unique(batch_values[populated])) > 1) {
      design <- table(contrast_metadata[[group_column]][populated], batch_values[populated])
      if (all(colSums(design > 0) == 1)) confounded_batch <- batch_column
    }
  }
  if (nzchar(confounded_batch)) {
    contrast_summaries[[pair_index]] <- list(
      contrast = contrast_label, status = "NOT_RUN", group_sizes = as.list(group_sizes),
      confounded_batch = confounded_batch,
      message = sprintf("Group is completely confounded with %s.", confounded_batch)
    )
    next
  }

  contrast_metadata[[group_column]] <- factor(
    contrast_metadata[[group_column]], levels = c(pair$reference, pair$comparison)
  )
  rownames(contrast_metadata) <- contrast_metadata$sample_id
  contrast_counts <- counts_all[, contrast_columns, drop = FALSE]
  tse <- TreeSummarizedExperiment::TreeSummarizedExperiment(
    assays = list(counts = contrast_counts),
    colData = S4Vectors::DataFrame(contrast_metadata)
  )
  set.seed(seed + pair_index - 1L)
  fit <- ANCOMBC::ancombc2(
    data = tse,
    assay_name = "counts",
    fix_formula = group_column,
    group = group_column,
    p_adj_method = "BH",
    pseudo_sens = TRUE,
    prv_cut = prevalence_cutoff,
    lib_cut = 0,
    s0_perc = 0.05,
    struc_zero = TRUE,
    neg_lb = FALSE,
    alpha = alpha,
    n_cl = max(1L, threads),
    verbose = FALSE,
    global = FALSE,
    pairwise = FALSE
  )

  contrast_results <- as.data.frame(fit$res, check.names = FALSE)
  if (!"taxon" %in% names(contrast_results)) contrast_results$taxon <- rownames(contrast_results)
  names(contrast_results)[names(contrast_results) == "taxon"] <- "feature_id"
  if (!is.null(taxonomy_id) && !is.null(taxonomy_value)) {
    contrast_results$taxonomy <- taxonomy[[taxonomy_value]][match(contrast_results$feature_id, taxonomy[[taxonomy_id]])]
  }
  contrast_results$contrast <- contrast_label
  contrast_results$reference_level <- pair$reference
  contrast_results$comparison_level <- pair$comparison
  leading <- intersect(c("contrast", "reference_level", "comparison_level", "feature_id", "taxonomy"), names(contrast_results))
  contrast_results <- contrast_results[, c(leading, setdiff(names(contrast_results), leading)), drop = FALSE]
  robust_columns <- grep("^diff_robust", names(contrast_results), value = TRUE)
  robust_columns <- robust_columns[!grepl("Intercept", robust_columns, ignore.case = TRUE)]
  significant <- if (length(robust_columns) && nrow(contrast_results)) {
    sum(apply(contrast_results[, robust_columns, drop = FALSE], 1, function(row) any(as.logical(row), na.rm = TRUE)))
  } else 0
  contrast_summaries[[pair_index]] <- list(
    contrast = contrast_label,
    status = "PASS",
    reference_level = pair$reference,
    comparison_level = pair$comparison,
    samples = nrow(contrast_metadata),
    group_sizes = as.list(group_sizes),
    features_tested = nrow(contrast_results),
    significant_results = significant
  )
  all_results[[length(all_results) + 1]] <- contrast_results
}

if (!length(all_results)) {
  eligibility_details$contrast_results <- contrast_summaries
  write_outputs("NOT_RUN", "None of the pre-specified ANCOM-BC2 contrasts passed the eligibility gates.", eligibility_details)
  quit(status = 0)
}

results <- rbind_fill(all_results)
successful <- vapply(contrast_summaries, function(item) identical(item$status, "PASS"), logical(1))
status <- if (all(successful)) "PASS" else "PARTIAL"
significant_results <- sum(vapply(contrast_summaries[successful], function(item) item$significant_results, numeric(1)))
details <- c(eligibility_details, list(
  features_tested = length(unique(results$feature_id)),
  significant_results = significant_results,
  reference_level = if (length(contrast_pairs) == 1) contrast_pairs[[1]]$reference else "contrast-specific",
  contrasts_completed = sum(successful),
  contrasts_requested = length(contrast_pairs),
  contrast_results = contrast_summaries,
  sensitivity_analysis = TRUE,
  discovery_definition = "FDR-significant and sensitivity-robust (diff_robust)",
  p_adjustment = "Benjamini-Hochberg"
))
message <- if (status == "PASS") {
  "All pre-specified ANCOM-BC2 contrasts completed with sensitivity analysis enabled."
} else {
  "Some pre-specified contrasts were ineligible; completed contrasts are reported separately."
}
write_outputs(status, message, details, results)
