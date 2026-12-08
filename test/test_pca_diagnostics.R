#!/usr/bin/env Rscript
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(dirname(normalizePath(this_file)))
source(file.path(root, "src/visualize/pca_2d.R"))
expect_error <- function(expr, pattern) {
  error <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(error, "error"), grepl(pattern, conditionMessage(error)))
}
make_diagnostics <- function(x) {
  projection <- compute_pca_projection(lapply(seq_len(nrow(x)), function(i) x[i, ]), colnames(x), seq_len(nrow(x)))
  metadata <- lapply(seq_len(nrow(x)), function(i) list(dataset = paste0("dataset", i), accession = paste0("acc", i), short_name = paste0("sample", i)))
  compute_pca_diagnostics(projection, colnames(x), paste0("/run", seq_len(nrow(x)), "/duplicate.tsv"), metadata, seq_len(nrow(x)))
}
# Orthogonal centered features: correlation eigenvalues exactly 1 and 1.
x <- cbind(z = c(-1, -1, 1, 1), a = c(-1, 1, -1, 1))
d <- make_diagnostics(x)
stopifnot(max(abs(d$variance$eigenvalue - c(1, 1))) < 1e-14,
          abs(sum(d$variance$explained_variance_percent) - 100) < 1e-12,
          identical(d$loadings$feature, c("z", "a")),
          identical(d$scores$sample_index, 1:4),
          length(unique(d$scores$input_path)) == 4,
          identical(basename(d$scores$input_path), rep("duplicate.tsv", 4)),
          max(abs(rowSums(d$sample_metrics[, c("PC1_cos_squared", "PC2_cos_squared")]) - 1)) < 1e-14,
          max(abs(colSums(d$sample_metrics[, c("PC1_contribution_percent", "PC2_contribution_percent")]) - 100)) < 1e-12,
          max(abs(d$sample_metrics$squared_distance - rowSums(scale(x)^2))) < 1e-12)
# Correlated features give known eigenvalues 1.5 and .5 after standardization.
y <- c(-1, 1, -1, 1)
e <- make_diagnostics(cbind(x = x[, 1], y = .5 * x[, 1] + sqrt(.75) * y))
stopifnot(max(abs(e$variance$eigenvalue - c(1.5, .5))) < 1e-14)
# Three nonzero PCs distinguish full-space cos-squared from a PC1/PC2 denominator.
x3 <- cbind(a = rep(c(-1, 1), each = 4), b = rep(c(-1, -1, 1, 1), 2), c = rep(c(-1, 1), 4))
d3 <- make_diagnostics(x3)
full_distance <- rowSums(scale(x3)^2)
scores3 <- as.matrix(d3$scores[, c("PC1", "PC2", "PC3")])
cos3 <- as.matrix(d3$sample_metrics[, c("PC1_cos_squared", "PC2_cos_squared", "PC3_cos_squared")])
nonzero_pc3 <- abs(scores3[, "PC3"]) > 1e-10
stopifnot(d3$settings$effective_rank == 3, any(nonzero_pc3),
          max(abs(cos3 - sweep(scores3^2, 1, full_distance, "/"))) < 1e-14,
          max(abs(d3$sample_metrics$squared_distance - full_distance)) < 1e-14,
          max(abs(d3$sample_metrics$PC1_PC2_cos_squared - rowSums(cos3[, 1:2]))) < 1e-14,
          all(d3$sample_metrics$PC1_PC2_cos_squared[nonzero_pc3] < 1 - 1e-10))
# p > n, constant channel, two samples, and all retained PCs including zero.
f <- make_diagnostics(rbind(c(a = 1, b = 2, constant = 8), c(a = 3, b = 5, constant = 8)))
stopifnot(nrow(f$variance) == 2, f$settings$effective_rank == 1,
          f$variance$numerical_zero[2], all(is.na(f$sample_metrics$PC2_contribution_percent)),
          f$loadings$PC1[f$loadings$feature == "constant"] == 0,
          f$settings$preprocessing$scale[3] == 1)
g <- make_diagnostics(cbind(a = c(-1, 0, 1), b = c(-2, 0, 2)))
stopifnot(g$sample_metrics$squared_distance[2] == 0,
          all(is.na(g$sample_metrics[2, c("PC1_cos_squared", "PC2_cos_squared", "PC1_PC2_cos_squared")])))
expect_error(make_diagnostics(matrix(1, 3, 2)), "zero variance")
expect_error(make_diagnostics(rbind(c(1, 2), c(Inf, 4))), "nonfinite")
expect_error(make_diagnostics(rbind(c(1, 2), c(NA, 4))), "nonfinite")
# Full-precision export is source-safe and preserves identity and all-PC order.
work <- tempfile("pca-diagnostics-", tmpdir = file.path(root, "tmp/codex"))
dir.create(work)
write_pca_diagnostics(list(logratio = e, observed = f), work)
stopifnot(length(list.files(work)) == 9)
roundtrip <- readr::read_csv(file.path(work, "pca_scores_logratio.csv"), show_col_types = FALSE)
stopifnot(max(abs(as.matrix(roundtrip[, c("PC1", "PC2")]) - as.matrix(e$scores[, c("PC1", "PC2")]))) < 1e-14)
settings <- jsonlite::fromJSON(file.path(work, "pca_diagnostics_settings.json"))
stopifnot(settings$variants$observed$n_samples == 2, settings$variants$observed$n_features == 3,
          settings$variants$logratio$components_for_percent$percent_80 == 2)
# Direct orchestration keeps old filenames and exactly the original PCA coordinates.
metadata <- lapply(1:4, function(i) list(dataset = paste0("d", i), accession = "acc", short_name = letters[i],
  date = "20261119", genus = "Genus", species = letters[i], classifications = list()))
plot_metrics <- function(...) invisible(NULL)
plot_pca_scatter <- function(...) invisible(NULL)
result <- run_pca_for_indices(lapply(1:4, function(i) x[i, ]), colnames(x), 1:4, "direct",
  character(), metadata, paste0("/run", 1:4, "/duplicate.tsv"), character(), letters[1:4],
  2, 42, work, "none")
stopifnot(!dir.exists(file.path(work, "diagnostics")),
          identical(sort(list.files(work, pattern = "direct")),
                    c("clustering_results_direct.csv", "pc_loadings_direct.txt")),
          identical(result$projection$pca$x, prcomp(scale(x), center = FALSE, scale. = FALSE)$x))
unlink(work, recursive = TRUE)
cat("All PCA diagnostics tests passed.\n")
