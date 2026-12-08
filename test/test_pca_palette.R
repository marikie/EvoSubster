#!/usr/bin/env Rscript
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(dirname(normalizePath(this_file)))
pca <- new.env(parent = globalenv())
source(file.path(root, "src", "visualize", "pca_2d.R"), local = pca)

phylum <- c("Apicomplexa", "Arthropoda", "Cnidaria", "Basidiomycota", "Mucoromycota",
            "Ascomycota", "Oomycota", "Unknown", "Porifera")
historical_colors <- c("#F8766D", "#D39200", "#93AA00", "#00BA38", "#00C19F",
                       "#00B9E3", "#619CFF", "#DB72FB", "#FF61C3")
set.seed(735)
before_seed <- .Random.seed
for (level in c("phylum", "class", "order", "family", "genus", "cluster")) {
  palette <- pca$build_classification_palette(rep(phylum, each = 2), level)
  stopifnot(identical(names(palette), phylum), identical(unname(palette), historical_colors))
}
stopifnot(identical(before_seed, .Random.seed),
          !exists("resolve_pca_palette", envir = pca, inherits = FALSE),
          !exists("pca_palette_context", envir = pca, inherits = FALSE))

# Encounter order, including factors and Unknown, is the historical rule.
labels <- factor(c("Beta", "Alpha", "Beta", "Unknown", "Alpha"))
expected <- c(Beta = "#F8766D", Alpha = "#00BA38", Unknown = "#619CFF")
stopifnot(identical(pca$build_classification_palette(labels, "phylum"), expected))
reversed <- pca$build_classification_palette(rev(phylum), "phylum")
stopifnot(identical(names(reversed), rev(phylum)),
          identical(unname(reversed), historical_colors),
          reversed[["Apicomplexa"]] != historical_colors[1])
stopifnot(identical(pca$build_classification_palette(rep("Only", 3), "genus"), c(Only = "#F8766D")))
record <- pca$pca_palette_record(expected)
stopifnot(identical(record$colors, as.list(expected)))

# Compare actual ggplot colors with historical hue colors and preserve geometry.
real_save <- ggplot2::ggsave
pca$ggsave <- function(filename, plot, ...) plot
coords <- matrix(c(0, 0, 2, 0, 0, 2, 10, 10, 12, 10, 10, 12), ncol = 2, byrow = TRUE)
color_labels <- rep(c("Unknown", "Basidiomycota"), each = 3)
plot <- pca$plot_pca_scatter("unused.png", coords, letters[1:6], color_labels,
                            rep(1:2, each = 3), "phylum", "test", show_labels = FALSE)
built <- ggplot2::ggplot_build(plot)
stopifnot(identical(built$data[[1]]$colour, rep(c("#F8766D", "#00BFC4"), each = 3)),
          all(built$data[[1]]$shape == 19), all(built$data[[1]]$size == 3),
          all(built$data[[1]]$alpha == .85))
explicit <- c(Unknown = "#123456", Basidiomycota = "#654321")
custom <- pca$plot_pca_scatter("unused.png", coords, letters[1:6], color_labels,
                              rep(1:2, each = 3), "phylum", "test", show_labels = FALSE,
                              palette = explicit)
stopifnot(identical(ggplot2::ggplot_build(custom)$data[[1]]$colour, unname(explicit[color_labels])))
missing <- try(pca$plot_pca_scatter("unused.png", coords, letters[1:6], color_labels,
                                   rep(1:2, each = 3), "phylum", "test", palette = explicit[1]), silent = TRUE)
stopifnot(inherits(missing, "try-error"))

# Render with the caller's normal library paths, without an extra PCA dependency.
render_test <- function() {
  work <- tempfile("pca-hue-render-", tmpdir = file.path(root, "tmp", "codex"))
  dir.create(work)
  real_save(file.path(work, "hue.png"), plot, width = 4, height = 3, dpi = 72, bg = "transparent")
  stopifnot(file.info(file.path(work, "hue.png"))$size > 0)
  unlink(file.path(work, "hue.png"))
  unlink(work)
}
render_test()
cat("All PCA historical hue-palette tests passed.\n")
