# Full-component numeric diagnostics. These functions never recompute the PCA.

compute_pca_diagnostics <- function(projection, feature_order, files, metadata_records, indices) {
  pca <- projection$pca
  scores <- pca$x
  eigenvalues <- pca$sdev^2
  n_samples <- nrow(scores)
  n_features <- nrow(pca$rotation)
  total_variance <- sum(eigenvalues)
  if (any(!is.finite(eigenvalues)) || !is.finite(total_variance)) {
    stop("PCA diagnostics contain nonfinite eigenvalues.")
  }
  if (total_variance <= 0) stop("PCA diagnostics have globally zero variance.")
  threshold <- max(eigenvalues) * max(n_samples, n_features) * .Machine$double.eps
  numerical_zero <- eigenvalues <= threshold
  explained <- 100 * eigenvalues / total_variance
  cumulative <- cumsum(explained)
  pcs <- colnames(scores)
  identity <- data.frame(
    sample_index = indices, input_path = files[indices],
    dataset = vapply(metadata_records[indices], function(rec) rec$dataset %||% NA_character_, character(1)),
    accession = vapply(metadata_records[indices], function(rec) rec$accession %||% NA_character_, character(1)),
    short_name = vapply(metadata_records[indices], function(rec) rec$short_name %||% NA_character_, character(1)),
    stringsAsFactors = FALSE
  )
  squared_scores <- scores^2
  squared_distance <- rowSums(squared_scores)
  cos_squared <- sweep(squared_scores, 1, squared_distance, "/")
  cos_squared[squared_distance == 0, ] <- NA_real_
  contributions <- 100 * sweep(squared_scores, 2, colSums(squared_scores), "/")
  contributions[, numerical_zero] <- NA_real_
  colnames(cos_squared) <- paste0(pcs, "_cos_squared")
  colnames(contributions) <- paste0(pcs, "_contribution_percent")
  sample_metrics <- cbind(identity, squared_distance = squared_distance,
                          as.data.frame(cos_squared), as.data.frame(contributions),
                          PC1_PC2_cos_squared = rowSums(cos_squared[, seq_len(min(2, ncol(scores))), drop = FALSE]))
  list(
    variance = data.frame(component = pcs, eigenvalue = eigenvalues,
                          explained_variance_percent = explained,
                          cumulative_variance_percent = cumulative, numerical_zero = numerical_zero),
    loadings = data.frame(feature = feature_order, pca$rotation, check.names = FALSE),
    scores = cbind(identity, as.data.frame(scores)),
    sample_metrics = sample_metrics,
    settings = list(
      n_samples = n_samples, n_features = n_features, retained_components = length(eigenvalues),
      effective_rank = sum(!numerical_zero), total_variance = total_variance,
      numerical_zero_threshold = threshold,
      components_for_percent = setNames(lapply(c(80, 90, 95), function(percent) which(cumulative >= percent)[1]),
                                       c("percent_80", "percent_90", "percent_95")),
      preprocessing = c(list(centered = TRUE, scaled = TRUE, constant_feature_scale = 1,
                              feature_order = feature_order,
                              prcomp_center = FALSE, prcomp_scale = FALSE), projection$preprocessing)
    )
  )
}

write_pca_diagnostics <- function(diagnostics, output_dir, provenance = NULL) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  generated <- character()
  for (variant in names(diagnostics)) {
    for (table in c("variance", "loadings", "scores", "sample_metrics")) {
      filename <- sprintf("pca_%s_%s.csv", table, variant)
      # readr writes round-trip precision, independent of R's display digits.
      readr::write_csv(diagnostics[[variant]][[table]], file.path(output_dir, filename), na = "NA")
      generated <- c(generated, filename)
    }
  }
  settings_name <- "pca_diagnostics_settings.json"
  settings <- list(
    schema_version = 1,
    formulas = list(
      eigenvalue = "sdev^2",
      explained_variance_percent = "100 * eigenvalue / sum(eigenvalues)",
      cumulative_variance_percent = "cumsum(explained_variance_percent)",
      squared_distance = "sum(score^2) across ALL retained PCs; squared distance from center in standardized space",
      cos_squared = "score^2 / squared_distance; NA for zero-distance samples",
      contribution_percent = "100 * score^2 / sum(score^2) across samples for each PC; NA for numerically zero PCs",
      PC1_PC2_cos_squared = "PC1_cos_squared + PC2_cos_squared",
      numerical_zero_threshold = "max(eigenvalues) * max(n_samples, n_features) * .Machine$double.eps",
      numerical_zero = "eigenvalue <= numerical_zero_threshold",
      loadings = "prcomp rotation coefficients (not feature-PC correlations)"
    ),
    variants = lapply(diagnostics, function(diagnostic) diagnostic$settings),
    generated_files = c(generated, settings_name), provenance = provenance
  )
  jsonlite::write_json(settings, file.path(output_dir, settings_name),
                       auto_unbox = TRUE, pretty = TRUE, null = "null", digits = NA)
  invisible(settings)
}
