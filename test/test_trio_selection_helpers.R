#!/usr/bin/env Rscript

# Unit tests for dependency-free trio-selection helpers. The package loader is
# temporarily suppressed so these parsing/path tests do not require ape or dplyr.

this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(dirname(normalizePath(this_file)))

real_library <- library
library <- function(...) invisible(TRUE)
source(file.path(root, "src", "select", "trio_selection.R"))
library <- real_library

fail <- 0L
check <- function(cond, msg) {
  if (isTRUE(cond)) {
    cat("ok:", msg, "\n")
  } else {
    cat("FAIL:", msg, "\n")
    fail <<- fail + 1L
  }
}

labels <- c(
  "Homo_sapiens",
  "Chaunax_sp._Z400",
  "'Chaunax_sp._Z400'",
  "Pseudoliparis_sp._2_HX-2024",
  "Gasterosteus_aculeatus_aculeatus",
  "Drosophila_melanogaster_strain_A"
)
check(
  identical(
    unname(species_from_label(labels)),
    c(
      "Homo sapiens",
      "Chaunax sp. Z400",
      "Chaunax sp. Z400",
      "Pseudoliparis sp. 2 HX-2024",
      "Gasterosteus aculeatus aculeatus",
      "Drosophila melanogaster strain A"
    )
  ),
  "species parser preserves every component of accession-free taxon labels"
)

check(
  identical(taxon_from_label("'Chaunax_sp._Z400'"), "Chaunax sp. Z400") &&
    is.na(taxon_from_label("Chaunax_sp._Z400_GCA_037577475")),
  "scalar taxon parser preserves accepted and rejected label behavior"
)

malformed <- species_from_label(c(
  "Homo",
  "_",
  "Homo sapiens",
  "Mus_musculus_GCF_000001635.27",
  "Mus_musculus_GCA_000001635",
  "GCA_000001405.40"
))
check(
  all(is.na(malformed)),
  "species parser rejects malformed, space-containing, and accession-suffixed labels"
)

check(
  identical(
    train_file_path(
      "/tmp/cache",
      "GCA_000000001.1",
      "GCF_000000002.2"
    ),
    "/tmp/cache/GCA_000000001.12GCF_000000002.2.train"
  ),
  "train cache filename is keyed by the complete accession pair"
)

help_text <- paste(capture.output(usage()), collapse = "\n")
check(
  grepl("accession-free complete taxon names", help_text, fixed = TRUE) &&
    grepl("strip_newick_accessions.py", help_text, fixed = TRUE),
  "tree help documents the canonical complete taxon labels and legacy converter"
)
check(
  grepl("--out-dir DIR[[:space:]]+Output directory", help_text),
  "--out-dir help does not imply that every cache must live there"
)
check(
  grepl("default: <out-dir>/train_cache", help_text, fixed = TRUE),
  "--train-cache-dir help states its default"
)
check(
  grepl("--keep-unused-species-data", help_text, fixed = TRUE),
  "CLI help documents the unused-species cleanup opt-out"
)

help_process <- suppressWarnings(system2(
  file.path(R.home("bin"), "Rscript"),
  c(file.path(root, "src", "select", "trio_selection.R"), "--help"),
  stdout = TRUE,
  stderr = TRUE
))
check(
  is.null(attr(help_process, "status")) && any(grepl("^Usage:", help_process)),
  "CLI help exits successfully without loading runtime packages"
)

# Retired flags must fail before attempting to load a tree.
for (flag in c("--assembly-qc", "--allow-qc-override", "--stage0-top-k")) {
  flag_error <- try(parse_args(c("--tree", "example.nwk", flag)), silent = TRUE)
  check(
    inherits(flag_error, "try-error") &&
      grepl(paste("Unknown option:", flag), flag_error, fixed = TRUE),
    paste("Stage 0 rejects", flag)
  )
}

legacy_tree_errors <- lapply(
  c(
    "Chaunax_sp._Z400_GCA_037577475.1",
    "Chaunax_sp._Z400_GCA_037577475"
  ),
  function(label) try(
    prune_to_best_assembly(
      list(tip.label = label),
      tempfile("trio-stage0-invalid-label-")
    ),
    silent = TRUE
  )
)
check(
  all(vapply(legacy_tree_errors, function(error) {
    inherits(error, "try-error") &&
      grepl("strip_newick_accessions.py", as.character(error), fixed = TRUE)
  }, logical(1))),
  "Stage 0 rejects versioned and versionless accession suffixes with converter guidance"
)

# Stub metadata fetching and exercise real Stage 0 selection and artifacts.
real_run <- run
run <- function(...) character()

stage0_metadata_row <- function(accession, reference = FALSE, annotated = FALSE,
                                contig_n50 = 1e6) {
  data.frame(
    accession = accession,
    current_accession = accession,
    organism_name = "Homo sapiens",
    organism_tax_id = "9606",
    species = "Homo sapiens",
    genus = "Homo",
    source_database = if (reference) "SOURCE_DATABASE_REFSEQ" else
      "SOURCE_DATABASE_GENBANK",
    refseq_category = if (reference) "reference genome" else "",
    assembly_level = "Chromosome",
    assembly_type = "haploid",
    release_date = "2025-01-01",
    sequencing_tech = "PacBio",
    assembly_method = "ExampleAssembler",
    is_atypical = "false",
    atypical_warnings = "",
    ani_check_status = "",
    checkm_completeness = NA_real_,
    checkm_contamination = NA_real_,
    busco_lineage = "",
    busco_version = "",
    busco_complete = NA_real_,
    busco_duplicated = NA_real_,
    busco_fragmented = NA_real_,
    busco_missing = NA_real_,
    total_sequence_length = 1e8,
    total_ungapped_length = 0.99e8,
    number_of_contigs = 10,
    contig_n50 = contig_n50,
    number_of_scaffolds = 10,
    scaffold_n50 = contig_n50,
    has_annotation = if (annotated) "true" else "false",
    annotation_provider = if (annotated) "NCBI RefSeq" else "",
    annotation_release_date = if (annotated) "2025-02-01" else "",
    assembly_status = "current",
    paired_accession = "",
    stringsAsFactors = FALSE
  )
}

write_stage0_fixture <- function(path, metadata) {
  dir.create(path, recursive = TRUE)
  write.table(
    metadata,
    file.path(path, "assembly_metadata.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
  )
}

suppressPackageStartupMessages({
  library(ape)
  library(dplyr)
})
duplicate_tip_out <- tempfile("trio-stage0-duplicate-tip-")
duplicate_tip_metadata <- rbind(
  transform(
    stage0_metadata_row("GCF_000000101.1", reference = TRUE, annotated = TRUE),
    organism_name = "Genus alpha",
    organism_tax_id = "101",
    species = "Genus alpha",
    genus = "Genus"
  ),
  transform(
    stage0_metadata_row("GCF_000000102.1", reference = TRUE, annotated = TRUE),
    organism_name = "Genus beta",
    organism_tax_id = "102",
    species = "Genus beta",
    genus = "Genus"
  )
)
write_stage0_fixture(duplicate_tip_out, duplicate_tip_metadata)
duplicate_tip_tree <- read.tree(text = "((Genus_alpha:1,Genus_alpha:1):1,Genus_beta:2);")
duplicate_tip_result <- prune_to_best_assembly(duplicate_tip_tree, duplicate_tip_out)
check(
  Ntip(duplicate_tip_result$tree) == 2L &&
    nrow(duplicate_tip_result$leaves) == 2L &&
    !anyDuplicated(duplicate_tip_result$leaves$species),
  "Stage 0 collapses duplicate taxon labels to one tree tip per species"
)

# Run the direct selector with local metadata and an accession-free Newick.
tree_file <- file.path(duplicate_tip_out, "input.nwk")
writeLines("(Genus_alpha:1,Genus_beta:1);", tree_file)
main(c("--tree", tree_file, "--out-dir", duplicate_tip_out, "--dry-run"))
audit <- read_tsv(file.path(duplicate_tip_out, "assembly_candidates_audit.tsv"))
selected <- read_tsv(file.path(duplicate_tip_out, "selected_assemblies.tsv"))
audit_columns <- c("exclusion_reason", "final_rank", "selection_basis")
stage0_files <- c("assembly_metadata.tsv", "pruned_tree.nwk", "pruned_tree.pdf")
check(
  identical(sort(selected$accession), sort(duplicate_tip_metadata$accession)) &&
    all(audit_columns %in% names(audit)),
  "Stage 0 writes the candidate audit and selected accessions"
)
check(
  all(file.exists(file.path(duplicate_tip_out, stage0_files))) &&
    !any(file.exists(file.path(
      duplicate_tip_out, c("assembly_shortlist.tsv", "assembly_review.tsv")
    ))),
  "Stage 0 writes the metadata and trees without retired TSVs"
)
run <- real_run

# An interrupted cache file must be removed and trained again instead of being
# parsed as NA forever. Stub only the external process boundary; exercise the
# real make_fetchers() cache logic.
cache_root <- tempfile("trio-cache-")
dir.create(cache_root, recursive = TRUE)
fake_fasta <- file.path(cache_root, "genome.fna")
writeLines(c(">seq", "ACGT"), fake_fasta)
acc_a <- "GCA_000000001.1"
acc_b <- "GCA_000000002.1"
cache_file <- train_file_path(cache_root, acc_a, acc_b)
writeLines(
  c(
    "# substitution percent identity: 91.0",
    "# count matrix (intermediate training iteration)",
    "# score matrix (query letters = columns, reference letters = rows):"
  ),
  cache_file
)

write_complete_train <- function(path, analytical_identity) {
  writeLines(
    c(
      paste("# substitution percent identity:", analytical_identity),
      "# count matrix (intermediate training iteration)",
      "# substitution percent identity: 99.0",
      "# ref letter %: 25.0 25.0 25.0 25.0",
      "# qry letter %: 25.0 25.0 25.0 25.0",
      "#last -t4.5",
      "#last -a 20",
      "#last -A 20",
      "#last -b 1",
      "#last -B 1",
      "#last -S 1",
      "# score matrix (query letters = columns, reference letters = rows):",
      "       A      C      G      T",
      "A      6    -10     -7    -11",
      "C    -10      6    -11     -7",
      "G     -7    -11      6    -10",
      "T    -11     -7    -10      6"
    ),
    path
  )
}

real_run <- run
run <- function(command, args, quiet_stderr = FALSE) {
  if (command == "python3" && any(grepl("last_options.py|run_manifest.py", args))) {
    return(real_run(command, args, quiet_stderr))
  }
  if (grepl("dwl_organism[.]sh", args[1])) {
    manifest_idx <- match("--artifact-manifest", args)
    if (!is.na(manifest_idx)) {
      manifest_path <- gsub("^'|'$", "", args[manifest_idx + 1])
      writeLines(
        c(
          "accession\tartifact_type\trelative_path",
          if (!file.exists(paste0(cache_file,".complete.json"))) paste(args[2], "file", basename(fake_fasta), sep = "\t") else character()
        ),
        manifest_path
      )
    }
    return(paste("Genus_species", fake_fasta, "", "", "", "", sep = "|"))
  }
  if (grepl("last_train[.]sh", args[1])) {
    stopifnot(tail(args, 1) == "--date-free-cache")
    cache_namespace <- gsub("^'|'$", "", args[7])
    cache_file <<- train_file_path(cache_namespace, acc_a, acc_b)
    dir.create(file.path(cache_namespace, paste0(acc_a, "db")))
    write_complete_train(cache_file, 88.5)
    real_run("python3", c(shQuote(file.path(SRC_DIR,"lib","run_manifest.py")), "seal-file", shQuote(cache_file)))
    return(character())
  }
  stop("Unexpected command in test stub: ", command, " ", paste(args, collapse = " "))
}

fetch <- make_fetchers(
  data.frame(),
  modifyList(
    defaults,
    list(
      out_dir = tempfile("trio-out-"),
      train_cache_dir = cache_root,
      genome_dir = cache_root,
      date = "20260723"
    )
  )
)
identity <- fetch$get_identity(acc_a, acc_b)
next_day <- make_fetchers(data.frame(), modifyList(defaults, list(
  train_cache_dir = cache_root, genome_dir = cache_root, date = "20260724"
)))
check(identical(next_day$get_identity(acc_b, acc_a), 88.5) &&
        identical(next_day$counters$trains, 0L) &&
        identical(next_day$counters$downloads, 2L) &&
        nrow(next_day$get_owned_artifacts()) == 0,
      "another run date reuses the complete pair cache without training or claiming ownership")
run <- real_run

check(
  identical(identity, 88.5),
  "invalid cached train output is replaced and reparsed"
)
check(
  identical(fetch$counters$trains, 1L),
  "invalid cached train output triggers exactly one fresh training run"
)
owned_after_replacement <- fetch$get_owned_artifacts()
check(
  any(
    owned_after_replacement$storage == "train_cache" &
      owned_after_replacement$artifact_type == "file" &
      endsWith(owned_after_replacement$relative_path, basename(cache_file))
  ),
  "a regenerated complete train cache is owned by the current run"
)
check(
  any(
    owned_after_replacement$storage == "train_cache" &
      owned_after_replacement$artifact_type == "directory_tree" &
      owned_after_replacement$accession_1 == acc_a &
      owned_after_replacement$accession_2 == "" &
      endsWith(owned_after_replacement$relative_path, paste0(acc_a, "db"))
  ),
  "a current-run LAST database directory is owned by its reference accession"
)
check(
  any(
    owned_after_replacement$storage == "genome" &
      owned_after_replacement$accession_1 == acc_a &
      owned_after_replacement$relative_path == basename(fake_fasta)
  ),
  "downloader manifest rows are aggregated by accession"
)

complete_file <- tempfile("complete-train-")
write_complete_train(complete_file, 87.25)
check(
  identical(parse_train_identity(complete_file), 87.25),
  "complete train parsing uses the penultimate identity instead of the final block"
)

out_of_range_file <- tempfile("out-of-range-train-")
write_complete_train(out_of_range_file, 101)
check(
  is.na(parse_train_identity(out_of_range_file)),
  "train parsing rejects a penultimate identity outside 0-100"
)

# Cleanup targets are synthetic current-run ownership records. Unlisted paths
# represent pre-existing data and must survive regardless of selection.
artifact_rows <- function(...) {
  rows <- list(...)
  do.call(rbind, lapply(rows, function(row) {
    data.frame(
      accession_1 = row[[1]], accession_2 = row[[2]], storage = row[[3]],
      artifact_type = row[[4]], relative_path = row[[5]],
      stringsAsFactors = FALSE
    )
  }))
}

cleanup_root <- tempfile("cleanup-root-")
genome_root <- file.path(cleanup_root, "genomes")
train_root <- file.path(cleanup_root, "train")
dir.create(genome_root, recursive = TRUE)
dir.create(train_root, recursive = TRUE)

dir.create(file.path(genome_root, "selected"))
writeLines("selected", file.path(genome_root, "selected", "genome.fna"))
dir.create(file.path(genome_root, "unused"))
writeLines("unused", file.path(genome_root, "unused", "genome.fna"))
writeLines("pre-existing", file.path(genome_root, "pre-existing.fna"))
writeLines("selected cache", file.path(train_root, "selected.train"))
writeLines("unused cache", file.path(train_root, "unused.train"))
dir.create(file.path(train_root, "unused-db"))
writeLines("index", file.path(train_root, "unused-db", "index.bck"))

owned <- artifact_rows(
  list("GCA_SELECTED_OUT.1", "", "genome", "directory_tree", "selected"),
  list("GCA_UNUSED.1", "", "genome", "directory_tree", "unused"),
  list("GCA_SELECTED_OUT.1", "GCA_SELECTED_IN1.1", "train_cache", "file", "selected.train"),
  list("GCA_SELECTED_OUT.1", "GCA_UNUSED.1", "train_cache", "file", "unused.train"),
  list("GCA_UNUSED.1", "", "train_cache", "directory_tree", "unused-db")
)
selected <- data.frame(
  out_acc = "GCA_SELECTED_OUT.1",
  in1_acc = "GCA_SELECTED_IN1.1",
  in2_acc = "GCA_SELECTED_IN2.1",
  stringsAsFactors = FALSE
)
cleanup_audit <- file.path(cleanup_root, "cleanup.tsv")
cleanup_owned_artifacts(owned, selected, genome_root, train_root, cleanup_audit)

check(
  dir.exists(file.path(genome_root, "selected")),
  "selected accession artifacts are retained"
)
check(
  !file.exists(file.path(genome_root, "unused")),
  "unused current-run genome artifacts are deleted"
)
check(
  file.exists(file.path(genome_root, "pre-existing.fna")),
  "untracked pre-existing genome data are retained"
)
check(
  file.exists(file.path(train_root, "selected.train")) &&
    !file.exists(file.path(train_root, "unused.train")) &&
    !dir.exists(file.path(train_root, "unused-db")),
  "generated train files and LAST databases are removed for unused accessions"
)
cleanup_log <- read.delim(cleanup_audit, sep = "\t", stringsAsFactors = FALSE)
check(
  identical(
    names(cleanup_log),
    c("accessions", "artifact_type", "path", "action", "reason")
  ) && setequal(cleanup_log$action, c("retained", "deleted")),
  "cleanup audit records accessions, artifact type, path, action, and reason"
)

zero_root <- tempfile("cleanup-zero-")
zero_genomes <- file.path(zero_root, "genomes")
zero_train <- file.path(zero_root, "train")
dir.create(file.path(zero_genomes, "candidate"), recursive = TRUE)
dir.create(zero_train, recursive = TRUE)
writeLines("candidate", file.path(zero_genomes, "candidate", "genome.fna"))
writeLines("cache", file.path(zero_train, "candidate.train"))
zero_owned <- artifact_rows(
  list("GCA_ZERO_A.1", "", "genome", "directory_tree", "candidate"),
  list("GCA_ZERO_A.1", "GCA_ZERO_B.1", "train_cache", "file", "candidate.train")
)
cleanup_owned_artifacts(
  zero_owned, data.frame(), zero_genomes, zero_train,
  file.path(zero_root, "cleanup.tsv")
)
check(
  !file.exists(file.path(zero_genomes, "candidate")) &&
    !file.exists(file.path(zero_train, "candidate.train")),
  "zero selected trios delete every current-run-owned artifact"
)

unsafe_root <- tempfile("cleanup-unsafe-")
unsafe_genomes <- file.path(unsafe_root, "genomes")
unsafe_train <- file.path(unsafe_root, "train")
dir.create(unsafe_genomes, recursive = TRUE)
dir.create(unsafe_train, recursive = TRUE)
outside_file <- file.path(unsafe_root, "outside.txt")
writeLines("must survive", outside_file)
unsafe_audit <- file.path(unsafe_root, "cleanup.tsv")
writeLines("stale-success", unsafe_audit)
unsafe_owned <- artifact_rows(
  list("GCA_UNSAFE.1", "", "genome", "file", "../outside.txt")
)
unsafe_error <- tryCatch(
  {
    cleanup_owned_artifacts(
      unsafe_owned, data.frame(), unsafe_genomes, unsafe_train,
      unsafe_audit
    )
    NULL
  },
  error = function(error) error
)
check(
  inherits(unsafe_error, "error") && file.exists(outside_file),
  "unsafe relative paths fail without deleting outside the configured root"
)
unsafe_log <- read.delim(unsafe_audit, sep = "\t", stringsAsFactors = FALSE)
check(
  identical(
    names(unsafe_log),
    c("accessions", "artifact_type", "path", "action", "reason")
  ) && nrow(unsafe_log) == 1L && unsafe_log$action == "failed" &&
    grepl("Unsafe cleanup path", unsafe_log$reason, fixed = TRUE),
  "preflight failures atomically replace stale cleanup audits with the current error"
)

selected_unsafe_audit <- file.path(unsafe_root, "selected-cleanup.tsv")
selected_unsafe_error <- tryCatch(
  {
    cleanup_owned_artifacts(
      unsafe_owned,
      data.frame(
        out_acc = "GCA_UNSAFE.1", in1_acc = "GCA_SELECTED_IN1.1",
        in2_acc = "GCA_SELECTED_IN2.1", stringsAsFactors = FALSE
      ),
      unsafe_genomes, unsafe_train, selected_unsafe_audit
    )
    NULL
  },
  error = function(error) error
)
selected_unsafe_log <- read.delim(
  selected_unsafe_audit, sep = "\t", stringsAsFactors = FALSE
)
check(
  inherits(selected_unsafe_error, "error") &&
    selected_unsafe_log$action == "failed" &&
    grepl("Unsafe cleanup path", selected_unsafe_log$reason, fixed = TRUE),
  "a selected artifact that fails preflight is recorded as failed, not retained"
)

symlink_root <- tempfile("cleanup-symlink-")
symlink_genomes <- file.path(symlink_root, "genomes")
symlink_train <- file.path(symlink_root, "train")
dir.create(symlink_genomes, recursive = TRUE)
dir.create(symlink_train, recursive = TRUE)
symlink_target <- file.path(symlink_root, "target.txt")
symlink_path <- file.path(symlink_genomes, "owned-link")
writeLines("target survives", symlink_target)
invisible(file.symlink(symlink_target, symlink_path))
symlink_owned <- artifact_rows(
  list("GCA_LINK.1", "", "genome", "symlink", "owned-link")
)
cleanup_owned_artifacts(
  symlink_owned, data.frame(), symlink_genomes, symlink_train,
  file.path(symlink_root, "cleanup.tsv")
)
remaining_link <- Sys.readlink(symlink_path)
check(
  (is.na(remaining_link) || !nzchar(remaining_link)) && file.exists(symlink_target),
  "owned symlinks are unlinked without following their targets"
)

failure_root <- tempfile("cleanup-failure-")
failure_genomes <- file.path(failure_root, "genomes")
failure_train <- file.path(failure_root, "train")
dir.create(file.path(failure_genomes, "nonempty"), recursive = TRUE)
dir.create(failure_train, recursive = TRUE)
writeLines("pre-existing child", file.path(failure_genomes, "nonempty", "child.txt"))
failure_owned <- artifact_rows(
  list("GCA_FAILURE.1", "", "genome", "directory", "nonempty")
)
cleanup_error <- tryCatch(
  {
    cleanup_owned_artifacts(
      failure_owned, data.frame(), failure_genomes, failure_train,
      file.path(failure_root, "cleanup.tsv")
    )
    NULL
  },
  error = function(error) error
)
check(
  inherits(cleanup_error, "error") && dir.exists(file.path(failure_genomes, "nonempty")),
  "incomplete deletion is fatal and preserves an unowned child"
)

if (fail > 0L) {
  cat("\n", fail, " test(s) FAILED\n", sep = "")
  quit(status = 1)
}

cat("\nAll trio-selection helper tests passed.\n")
