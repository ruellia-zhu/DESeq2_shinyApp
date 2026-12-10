# Run from the repository root: Rscript --vanilla tests/regression_v140.R
# Test artifacts are local and ignored by Git.
if (.Platform$OS.type == "windows" && dir.exists("E:/Rdata/library")) {
  .libPaths(c("E:/Rdata/library", .libPaths()))
}
options(mc.cores = 2)
Sys.setenv(SHINY_NO_BROWSER = "1")
suppressPackageStartupMessages(library(shiny))
suppressPackageStartupMessages(library(testthat))
root <- normalizePath(".", winslash = "/", mustWork = TRUE)
out <- file.path(root, "validation", "v1.4.0")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
app <- new.env(parent = globalenv())
app_object <- source(file.path(root, "DESeq2_shinyApp_v1.4.0.r"), local = app)$value
stopifnot(inherits(app_object, "shiny.appobj"), app$APP_VERSION == "1.4.0")

set.seed(1011)
counts <- data.frame(matrix(rnbinom(300 * 6, mu = 100, size = 8), nrow = 300))
names(counts) <- c("CK1", "CK2", "CK3", "T1", "T2", "T3")
rownames(counts) <- paste0("Gene", seq_len(nrow(counts)))
counts[1:50, 4:6] <- counts[1:50, 4:6] * 4
write_counts <- function(counts, name = "six_samples.csv") {
  file <- file.path(out, name)
  write.csv(cbind(Gene_ID = rownames(counts), counts), file, row.names = FALSE)
  file
}
write_counts(counts)
three <- counts[, 1:3]
names(three) <- c("X1", "X2", "X3")
write_counts(three, "three_samples.csv")
fractional <- counts
fractional[1, 1] <- 12.5
write_counts(fractional, "fractional_counts.csv")
upload <- function(name) data.frame(name = name, size = file.info(file.path(out, name))$size,
  type = "text/csv", datapath = file.path(out, name))
default_inputs <- list(fc_threshold = 2, pval_threshold = 0.05, pvalue_type = "padj",
  pca_top_genes = "2000", pca_theme = "minimal", pca_colors = "Set1", pca_width = 800, pca_height = 800,
  volcano_theme = "minimal", volcano_width = 1200, volcano_height = 800,
  up_color = "#e74c3c", down_color = "#3498db", ns_color = "#95a5a6",
  point_size = 1, show_threshold_labels = FALSE, show_labels = FALSE,
  show_custom_labels = FALSE, volcano_title = "Volcano", legend_title = "Regulation",
  legend_position = "bottom", top_genes = 10, filter_zero_genes = TRUE,
  filter_low_expression = FALSE, filter_by_total = FALSE, filter_by_mean = FALSE)
groups <- data.frame(Sample = names(counts), Group = rep(c("CK", "T"), each = 3))

test_that("legacy rnaseq-shiny-app folder is removed", {
  expect_false(dir.exists(file.path(root, "rnaseq-shiny-app")))
})

test_that("invalid CSVs fail without losing IDs or repairing duplicate headers", {
  parsed <- app$read_count_matrix(file.path(out, "six_samples.csv"))
  expect_equal(parsed$counts, counts)
  expect_equal(parsed$fractional_cells, 0)
  expect_equal(app$read_count_matrix(file.path(out, "fractional_counts.csv"))$fractional_cells, 1)
  cases <- c(empty = "", no_samples = "ID\ng1\n", no_rows = "ID,s1\n",
    duplicate_header = "ID,s1,s1\ng1,1,2\n", blank_header = "ID,,s2\ng1,1,2\n",
    duplicate_id = "ID,s1\ng1,1\ng1,2\n", missing_id = "ID,s1\n,1\n",
    negative = "ID,s1\ng1,-1\n", nonnumeric = "ID,s1\ng1,abc\n",
    na = "ID,s1\ng1,NA\n", inf = "ID,s1\ng1,Inf\n",
    missing_cell = "ID,s1\ng1,\n", malformed = "ID,s1\ng1,1,extra\n")
  for (name in names(cases)) {
    p <- file.path(out, paste0("invalid_", name, ".csv"))
    writeLines(cases[[name]], p, useBytes = TRUE)
    expect_error(app$read_count_matrix(p), info = name)
  }
  p <- file.path(out, "leading_zero_ids.csv")
  writeLines("ID,s1\n001,1\n002,2", p)
  expect_identical(rownames(app$read_count_matrix(p)$counts), c("001", "002"))
})

test_that("input preparation preserves sample alignment and explicitly rounds", {
  p <- app$prepare_deseq_input(fractional, groups[6:1, ])
  expect_identical(colnames(p$counts), rownames(p$col_data))
  expect_equal(p$counts, as.matrix(round(fractional[, 6:1])))
  expect_equal(p$rounded_cells, 1)
  expect_equal(fractional[1, 1], 12.5)
  expect_error(app$prepare_deseq_input(counts[0, ], groups), "没有基因")
  expect_error(app$prepare_deseq_input(counts, groups[c(1, 4), ]), "生物学重复")
  bad <- groups; bad$Sample[1] <- "missing"
  expect_error(app$prepare_deseq_input(counts, bad), "分组无效")
  bad_counts <- counts; bad_counts[, 1] <- 0.1
  expect_error(app$prepare_deseq_input(bad_counts, groups), "取整后")
  bad_counts[1, 1] <- -1
  expect_error(app$prepare_deseq_input(bad_counts, groups), "非法Counts")
})

test_that("PCA handles odd/even sample counts and TOP gene counts", {
  for (n in c(2, 3, 5, 6)) {
    p <- app$compute_pca(counts[, seq_len(n), drop = FALSE])
    expect_equal(nrow(p$scores), n)
    expect_length(p$variance, 2)
    expect_true(all(is.finite(as.matrix(p$scores[, c("PC1", "PC2")]))))
  }
  p_default <- app$compute_pca(counts)
  p_all <- app$compute_pca(counts, top_n = "all")
  expect_equal(p_default$scores, p_all$scores)
  expect_equal(p_default$genes, 300)
  p_100 <- app$compute_pca(counts, top_n = "100")
  expect_equal(p_100$genes, 100)
  expect_error(app$compute_pca(counts, top_n = 10), "不小于 50")
  expect_error(app$compute_pca(counts, top_n = "bad"), "不小于 50")
  expect_error(app$compute_pca(counts * 0), "非零基因")
  expect_error(app$compute_pca(counts[1:49, ]), "50")
  constants <- counts; constants[,] <- 10
  expect_error(app$compute_pca(constants), "变异基因")
})

test_that("classification handles boundaries, NA, zero LFC and P-value choice", {
  x <- data.frame(Gene_ID = paste0("g", 1:6), baseMean = 1, log2FoldChange = c(1, -1, 0, NA, 2, -2),
    lfcSE = 1, stat = 1, pvalue = c(.001, .001, .001, .001, .01, .01),
    padj = c(.01, .01, .001, NA, .05, .2))
  r <- app$classify_results(x, 2, .05, "padj")
  expect_identical(r$Regulation[match(x$Gene_ID, r$Gene_ID)], c("Up", "Down", "NS", "NS", "NS", "NS"))
  r <- app$classify_results(x, 1, .05, "pvalue")
  expect_identical(r$Regulation[match(x$Gene_ID, r$Gene_ID)], c("Up", "Down", "NS", "NS", "Up", "Down"))
  expect_error(app$classify_results(x, 0, .05, "padj"), "FC")
  expect_error(app$classify_results(x, 2, 0, "padj"), "P值")
})

# Historical baseline is optional and is never required by a fresh clone.
legacy_path <- Sys.getenv("DESEQ2_BASELINE", unset = file.path(root,
  "local_archive", "legacy_v1.3.0", "DESeq2_shinyApp_v1.3.0.r"))
has_baseline <- file.exists(legacy_path)
baseline <- baseline_pca <- NULL
if (has_baseline) {
  legacy <- new.env(parent = globalenv())
  source(legacy_path, local = legacy)
  testServer(legacy$server, {
    do.call(session$setInputs, default_inputs)
    session$setInputs(count_file = upload("six_samples.csv"), confirm_data = 1,
      ck_samples = names(counts)[1:3], t_samples = names(counts)[4:6], confirm_groups = 1)
    session$setInputs(run_deseq = 1)
    stopifnot(!is.null(values$raw_deseq_result))
    baseline <<- deseq_result()
    baseline_pca <<- values$pca_data
  })
} else message("No optional v1.3.0 baseline found; testing the current implementation only.")

test_that("actual DESeq2 runs, auto-imports, matches v1.3.0 numerically, and clears stale results", {
  testServer(app$server, {
    do.call(session$setInputs, default_inputs)
    session$setInputs(count_file = upload("six_samples.csv"))
    expect_identical(values$data_filename, "six_samples.csv")
    expect_s3_class(pca_plot_object(), "ggplot")
    session$setInputs(pca_colors = "viridis")
    expect_s3_class(pca_plot_object(), "ggplot")
    session$setInputs(pca_colors = "Set1")

    session$setInputs(ck_samples = names(counts)[1:3], t_samples = names(counts)[4:6], confirm_groups = 1)
    expect_s3_class(pca_plot_object(), "ggplot")
    session$setInputs(run_deseq = 1)
    expect_equal(nrow(deseq_result()), 300)
    current <- deseq_result()
    if (has_baseline) {
      expect_equal(current, baseline, tolerance = 1e-12)
      expect_equal(values$pca_data$scores, baseline_pca$scores, tolerance = 1e-12)
      expect_equal(values$pca_data$variance, baseline_pca$variance, tolerance = 1e-12)
    }
    raw <- values$raw_deseq_result
    metadata <- values$analysis_metadata
    expect_equal(metadata$rounded_cells, 0)
    expect_true(grepl("v1.4.0|1.4.0", output$deseq_summary))

    session$setInputs(pca_top_genes = "100")
    expect_equal(values$pca_data$genes, 100)
    session$setInputs(pca_top_genes = "2000")
    expect_equal(values$pca_data$genes, 300)

    session$setInputs(fc_threshold = 10, pvalue_type = "pvalue", pval_threshold = .001)
    expect_identical(values$raw_deseq_result, raw)
    expected <- app$classify_results(raw, 10, .001, "pvalue")
    expect_identical(deseq_result(), expected)
    expect_gt(sum(current$Regulation[match(expected$Gene_ID, current$Gene_ID)] != expected$Regulation), 0)
    expect_match(output$deseq_summary, "FC ≥ 10", fixed = TRUE)
    expect_identical(volcano_plot_object()$data$Regulation, expected$Regulation[is.finite(expected$pvalue) & is.finite(expected$log2FoldChange)])
    write_csv(deseq_result(), file.path(out, "threshold_updated_results.csv"))

    # Plot export uses its own reactive object after a volcano plot is rendered.
    ggplot2::set_last_plot(volcano_plot_object())
    expect_identical(pca_plot_object()$labels$title, "PCA分析")
    app$export_plot(pca_plot_object(), file.path(out, "pca.png"), 800, 800, "png")
    app$export_plot(pca_plot_object(), file.path(out, "pca.pdf"), 800, 800, "pdf")
    expect_true(file.info(file.path(out, "pca.pdf"))$size > 1000)
    for (device in c("png", "tiff", "pdf")) {
      app$export_plot(volcano_plot_object(), file.path(out, paste0("volcano.", device)), 1200, 800, device)
    }
    png_con <- file(file.path(out, "pca.png"), "rb")
    seek(png_con, 16)
    expect_equal(readBin(png_con, integer(), n = 2, size = 4, endian = "big"), c(800L, 800L))
    close(png_con)

    restore_result <- function() {
      values$analysis_metadata <- metadata
      values$raw_deseq_result <- raw
      values$selected_genes_for_label <- "Gene1"
    }
    session$setInputs(ck_samples = c("CK1", "CK2"), t_samples = c("T1", "T2"), confirm_groups = 2)
    expect_null(deseq_result()); expect_null(values$analysis_metadata)
    expect_length(values$selected_genes_for_label, 0)
    restore_result()
    session$setInputs(filter_by_mean = TRUE, min_mean_expression = 1e9, apply_filtering = 1)
    expect_equal(nrow(values$count_data), 0); expect_null(deseq_result()); expect_null(values$pca_data)
    expect_identical(output$deseq_done, "false")
    restore_result()
    session$setInputs(reset_filtering = 1)
    expect_equal(values$count_data, counts); expect_null(deseq_result())
    restore_result()
    session$setInputs(count_file = upload("three_samples.csv"))
    expect_equal(nrow(values$pca_data$scores), 3)
    expect_null(values$sample_groups); expect_null(deseq_result())
    expect_identical(values$data_filename, "three_samples.csv")
    restore_result()
    confirmed <- values$count_data
    session$setInputs(count_file = upload("invalid_negative.csv"))
    expect_identical(values$count_data, confirmed)
    expect_identical(values$data_filename, "three_samples.csv")
    expect_identical(values$raw_deseq_result, raw)
    session$setInputs(reset_groups = 1)
    expect_null(deseq_result()); expect_null(values$sample_groups)
    session$setInputs(count_file = upload("fractional_counts.csv"))
    expect_identical(values$count_data, fractional)
    expect_null(deseq_result())
    session$setInputs(ck_samples = "CK1", t_samples = "T1", confirm_groups = 3)
    restore_result()
    session$setInputs(run_deseq = 2)
    expect_null(deseq_result()); expect_null(values$analysis_metadata)
    expect_identical(output$deseq_done, "false")
  })
})

test_that("both supported entry points return the current v1.4.0 app", {
  app_from_root <- source("app.R", local = new.env(parent = globalenv()))$value
  expect_s3_class(app_from_root, "shiny.appobj")
  direct_env <- new.env(parent = globalenv())
  app_from_file <- source("DESeq2_shinyApp_v1.4.0.r", local = direct_env)$value
  expect_s3_class(app_from_file, "shiny.appobj")
  expect_identical(direct_env$APP_VERSION, "1.4.0")
})

writeLines(c("PASS: legacy folder removed, auto-import, input validation, fractional counts, odd/even & TOP-N PCA, classification boundaries",
  if (has_baseline) "PASS: real DESeq2 and PCA match v1.3.0 in the same package environment" else
    "NOT RUN: optional v1.3.0 baseline comparison; current-version DESeq2 regression passed",
  "PASS: state invalidation, rejected imports, failed analysis, PNG/TIFF/PDF exports for PCA and Volcano, both entry points",
  paste("R:", R.version.string), paste("DESeq2:", packageVersion("DESeq2"))), file.path(out, "server_test_summary.txt"))
cat("ALL_V140_SERVER_TESTS_PASS\n")
