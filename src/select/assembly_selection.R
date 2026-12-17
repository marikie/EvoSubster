# Pure Stage-0 assembly screening and ranking helpers.
# This module intentionally uses base R only so quality rules can be tested
# without loading phylogeny packages or contacting NCBI.

STAGE0_ASSEMBLY_LEVEL_RANK <- c(
  "Complete Genome" = 1,
  "Chromosome" = 2,
  "Scaffold" = 3,
  "Contig" = 4
)

STAGE0_METADATA_COLUMNS <- c(
  "source_database", "paired_accession", "assembly_status", "is_atypical",
  "atypical_warnings", "ani_check_status",
  "assembly_type", "refseq_category", "assembly_level", "contig_n50",
  "total_sequence_length", "total_ungapped_length", "number_of_contigs",
  "number_of_scaffolds", "scaffold_n50", "checkm_completeness",
  "checkm_contamination", "busco_lineage", "busco_version", "busco_complete",
  "busco_fragmented", "busco_missing", "has_annotation", "release_date"
)

stage0_add_missing_columns <- function(df, columns, value = NA) {
  for (column in setdiff(columns, names(df))) df[[column]] <- value
  df
}

stage0_numeric <- function(x) suppressWarnings(as.numeric(x))

stage0_true <- function(x) tolower(trimws(as.character(x))) %in% c("true", "1", "yes")

stage0_nonempty <- function(x) !is.na(x) & nzchar(trimws(as.character(x)))

stage0_level_rank <- function(level) {
  rank <- unname(STAGE0_ASSEMBLY_LEVEL_RANK[as.character(level)])
  rank[is.na(rank)] <- length(STAGE0_ASSEMBLY_LEVEL_RANK) + 1L
  as.integer(rank)
}

stage0_primary_type_rank <- function(assembly_type) {
  type <- tolower(trimws(as.character(assembly_type)))
  rank <- rep(2L, length(type))
  rank[type %in% c("haploid", "primary", "primary assembly")] <- 1L
  rank[!nzchar(type) | is.na(type)] <- 3L
  rank
}

# Normalize NCBI metadata and record which candidates pass Stage 0 filters.
stage0_prepare_candidates <- function(meta, min_rel_contig_n50 = 0) {
  if (!all(c("accession", "species") %in% names(meta))) {
    stop("Assembly metadata must contain accession and species columns.", call. = FALSE)
  }
  if (!is.finite(min_rel_contig_n50) || min_rel_contig_n50 < 0 ||
      min_rel_contig_n50 > 1) {
    stop("min_rel_contig_n50 must be in [0, 1].", call. = FALSE)
  }

  meta <- stage0_add_missing_columns(meta, STAGE0_METADATA_COLUMNS)

  numeric_columns <- c(
    "contig_n50", "total_sequence_length", "total_ungapped_length",
    "number_of_contigs", "number_of_scaffolds", "scaffold_n50",
    "checkm_completeness", "checkm_contamination", "busco_complete",
    "busco_fragmented", "busco_missing"
  )
  for (column in numeric_columns) {
    meta[[column]] <- stage0_numeric(meta[[column]])
  }
  meta$rel_contig_n50 <- ifelse(
    is.na(meta$total_ungapped_length) | meta$total_ungapped_length <= 0 |
      is.na(meta$contig_n50),
    0,
    meta$contig_n50 / meta$total_ungapped_length
  )
  meta$gap_fraction <- ifelse(
    is.na(meta$total_sequence_length) | meta$total_sequence_length <= 0 |
      is.na(meta$total_ungapped_length),
    NA_real_,
    pmax(0, 1 - meta$total_ungapped_length / meta$total_sequence_length)
  )
  meta$is_reference <- tolower(trimws(as.character(meta$refseq_category))) ==
    "reference genome"
  source_is_refseq <- toupper(trimws(as.character(meta$source_database))) ==
    "SOURCE_DATABASE_REFSEQ"
  source_is_refseq[is.na(source_is_refseq)] <- FALSE
  meta$is_refseq <- source_is_refseq | grepl("^GCF_", meta$accession)
  meta$assembly_level_rank <- stage0_level_rank(meta$assembly_level)
  meta$primary_type_rank <- stage0_primary_type_rank(meta$assembly_type)

  status_current <- tolower(trimws(as.character(meta$assembly_status))) == "current"
  atypical <- stage0_true(meta$is_atypical) | stage0_nonempty(meta$atypical_warnings)
  ani_failed <- toupper(trimws(as.character(meta$ani_check_status))) == "FAILED"
  type_text <- tolower(trimws(as.character(meta$assembly_type)))
  unsupported_type <- grepl(
    "hybrid|unresolved[ _-]*diploid|alternate[ _-]*haplotype",
    type_text
  )
  below_gate <- min_rel_contig_n50 > 0 & meta$rel_contig_n50 < min_rel_contig_n50

  meta$eligible <- TRUE
  meta$exclusion_reason <- ""
  set_reason <- function(mask, reason) {
    mask[is.na(mask)] <- FALSE
    targets <- meta$eligible & mask
    meta$eligible[targets] <<- FALSE
    meta$exclusion_reason[targets] <<- reason[targets]
  }
  set_reason(!status_current, rep("not_current", nrow(meta)))
  atypical_reason <- ifelse(
    stage0_nonempty(meta$atypical_warnings),
    paste0("atypical: ", meta$atypical_warnings),
    "atypical"
  )
  set_reason(atypical, atypical_reason)
  set_reason(ani_failed, rep("ani_failed", nrow(meta)))
  set_reason(
    unsupported_type,
    paste0("unsupported_assembly_type: ", meta$assembly_type)
  )
  set_reason(below_gate, rep("below_relative_contig_n50_gate", nrow(meta)))

  meta$selection_profile <- "eukaryote"
  for (species in unique(meta$species)) {
    rows <- meta$species == species
    has_prokaryote_metadata <- any(!is.na(meta$checkm_completeness[rows])) ||
      any(stage0_nonempty(meta$ani_check_status[rows]))
    if (has_prokaryote_metadata) meta$selection_profile[rows] <- "prokaryote"
  }

  meta
}

stage0_assembly_equivalence_key <- function(accession, paired_accession) {
  vapply(seq_along(accession), function(i) {
    accession_value <- trimws(as.character(accession[i]))
    paired_value <- trimws(as.character(paired_accession[i]))
    if (!stage0_nonempty(paired_value)) return(accession_value)
    paste(sort(c(accession_value, paired_value)), collapse = "|")
  }, character(1))
}

stage0_baseline_order <- function(df) {
  if (df$selection_profile[1] == "eukaryote") {
    annotated <- stage0_true(df$has_annotation)
    tier <- rep(5L, nrow(df))
    tier[annotated] <- 4L
    tier[annotated & df$is_refseq] <- 3L
    tier[df$is_reference] <- 2L
    tier[df$is_reference & annotated] <- 1L
    return(list(
      order = order(
        tier, df$assembly_level_rank, -df$contig_n50, df$gap_fraction,
        df$primary_type_rank, df$accession, na.last = TRUE
      ),
      basis = "reference_metadata_baseline"
    ))
  }

  stage0_final_order(df)
}

stage0_phase1_order <- function(df) {
  profile <- df$selection_profile[1]
  ani_ok <- toupper(trimws(as.character(df$ani_check_status))) == "OK"
  common <- list(
    -as.integer(df$is_reference),
    df$assembly_level_rank,
    -df$contig_n50,
    df$number_of_contigs,
    df$gap_fraction,
    df$accession
  )
  if (profile == "prokaryote") {
    return(order(
      -as.integer(df$is_reference), -as.integer(ani_ok),
      -df$checkm_completeness, df$checkm_contamination,
      df$assembly_level_rank, df$number_of_contigs, -df$contig_n50,
      df$accession, na.last = TRUE
    ))
  }
  do.call(order, c(common, list(na.last = TRUE)))
}

stage0_final_order <- function(df) {
  profile <- df$selection_profile[1]
  ani_ok <- toupper(trimws(as.character(df$ani_check_status))) == "OK"

  if (profile == "prokaryote") {
    return(list(
      order = order(
        -as.integer(ani_ok), -df$checkm_completeness, df$checkm_contamination,
        df$assembly_level_rank, df$number_of_contigs, -df$contig_n50,
        df$gap_fraction, -as.integer(df$is_reference), df$accession,
        na.last = TRUE
      ),
      basis = "ani_checkm_assembly_quality"
    ))
  }

  list(
    order = order(
      -as.integer(df$is_reference), df$assembly_level_rank,
      -df$contig_n50, df$number_of_contigs, df$gap_fraction,
      df$primary_type_rank, -as.integer(stage0_true(df$has_annotation)),
      df$accession, na.last = TRUE
    ),
    basis = "reference_metadata_general"
  )
}

# Choose one assembly per species and retain every candidate in the audit.
rank_assembly_candidates <- function(meta, min_rel_contig_n50 = 0) {
  candidates <- stage0_prepare_candidates(meta, min_rel_contig_n50)
  candidates$final_rank <- rep(NA_integer_, nrow(candidates))
  candidates$selected <- rep(FALSE, nrow(candidates))
  candidates$selection_basis <- rep("", nrow(candidates))
  candidates$assembly_equivalence_key <- stage0_assembly_equivalence_key(
    candidates$accession, candidates$paired_accession
  )

  for (species in unique(candidates$species)) {
    eligible_index <- which(candidates$species == species & candidates$eligible)
    if (!length(eligible_index)) next

    eligible <- candidates[eligible_index, , drop = FALSE]
    if (eligible$selection_profile[1] != "eukaryote") {
      # Preserve the default metadata prefilter for these profiles, which rank
      # eligible candidates differently in the two phases.
      eligible_index <- eligible_index[head(stage0_phase1_order(eligible), 3L)]
      eligible <- candidates[eligible_index, , drop = FALSE]
    }

    ranking <- stage0_baseline_order(eligible)
    final_index <- eligible_index[ranking$order]
    candidates$final_rank[final_index] <- seq_along(final_index)
    candidates$selection_basis[final_index] <- ranking$basis
    candidates$selected[final_index[1]] <- TRUE
  }

  best <- candidates[candidates$selected, , drop = FALSE]
  best <- best[order(best$species), , drop = FALSE]
  rownames(candidates) <- rownames(best) <- NULL
  list(audit = candidates, best = best)
}

select_best_assemblies <- function(meta, min_rel_contig_n50 = 0) {
  rank_assembly_candidates(meta, min_rel_contig_n50)$best
}
