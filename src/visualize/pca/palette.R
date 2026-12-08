# Historical hue palettes, assigned in category encounter order.

PCA_PALETTE_VERSION <- "pca-hue-encounter-v1"
PCA_POINT_ALPHA <- 0.85

build_classification_palette <- function(labels, label_name) {
  labels <- unique(as.character(labels))
  setNames(scales::hue_pal()(length(labels)), labels)
}

pca_palette_record <- function(palette) {
  list(colors = as.list(palette))
}
