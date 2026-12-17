#!/usr/bin/env Rscript

# Behavior tests for the two-phase Stage 0 assembly selection:
#   1. hard quality exclusions and reference-anchored shortlisting;
#   2. prokaryote CheckM/ANI ranking or eukaryote reference-first baseline ranking.
# Runs entirely on synthetic metadata and never contacts NCBI.

this_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
root <- dirname(dirname(normalizePath(this_file)))
selection_module <- file.path(root, "src", "select", "assembly_selection.R")
if (!file.exists(selection_module)) {
  cat("FAIL: Stage 0 assembly-selection module does not exist\n")
  quit(status = 1)
}
source(selection_module)

fail <- 0L
check <- function(cond, msg) {
  if (isTRUE(cond)) cat("ok:", msg, "\n") else { cat("FAIL:", msg, "\n"); fail <<- fail + 1L }
}

row <- function(accession, species, reference = FALSE, level = "Chromosome",
                status = "current", atypical = FALSE, assembly_type = "haploid",
                atypical_warning = "",
                ani = "", checkm_complete = NA_real_, checkm_contam = NA_real_,
                ncbi_busco_complete = NA_real_, contigs = 10, contig_n50 = 1e6,
                total_length = 1e8, ungapped_length = 0.99e8,
                source_database = if (reference) "SOURCE_DATABASE_REFSEQ" else "SOURCE_DATABASE_GENBANK",
                annotated = reference, paired_accession = "") {
  data.frame(
    accession = accession,
    current_accession = accession,
    organism_name = species,
    organism_tax_id = if (grepl("^Prok", species)) "100" else "200",
    species = species,
    genus = sub(" .*", "", species),
    source_database = source_database,
    refseq_category = if (reference) "reference genome" else "",
    assembly_level = level,
    assembly_type = assembly_type,
    release_date = "2025-01-01",
    sequencing_tech = "PacBio",
    assembly_method = "ExampleAssembler",
    is_atypical = if (atypical) "true" else "false",
    atypical_warnings = if (nzchar(atypical_warning)) atypical_warning else
      if (atypical) "contaminated" else "",
    ani_check_status = ani,
    checkm_completeness = checkm_complete,
    checkm_contamination = checkm_contam,
    busco_lineage = if (is.na(ncbi_busco_complete)) "" else "euk_odb10",
    busco_version = if (is.na(ncbi_busco_complete)) "" else "5.7.1",
    busco_complete = ncbi_busco_complete,
    busco_duplicated = NA_real_,
    busco_fragmented = NA_real_,
    busco_missing = NA_real_,
    total_sequence_length = total_length,
    total_ungapped_length = ungapped_length,
    number_of_contigs = contigs,
    contig_n50 = contig_n50,
    number_of_scaffolds = contigs,
    scaffold_n50 = contig_n50,
    has_annotation = if (annotated) "true" else "false",
    annotation_provider = if (annotated) "NCBI RefSeq" else "",
    annotation_release_date = if (annotated) "2025-02-01" else "",
    paired_accession = paired_accession,
    assembly_status = status,
    stringsAsFactors = FALSE
  )
}

meta <- do.call(rbind, list(
  row("P_ref", "Prok alpha", reference = TRUE, level = "Complete Genome",
      ani = "OK", checkm_complete = 98.0, checkm_contam = 0.5, contigs = 1,
      contig_n50 = 4.8e6, total_length = 4.8e6, ungapped_length = 4.8e6),
  row("P_best", "Prok alpha", ani = "OK", checkm_complete = 99.5,
      checkm_contam = 0.1, contigs = 2, contig_n50 = 3e6,
      total_length = 4.9e6, ungapped_length = 4.9e6),
  row("P_ani_failed", "Prok alpha", ani = "Failed", checkm_complete = 100,
      checkm_contam = 0),
  row("P_atypical", "Prok alpha", atypical = TRUE, ani = "OK",
      checkm_complete = 100, checkm_contam = 0),
  row("P_single_cell", "Prok alpha", atypical_warning = "derived from single cell",
      ani = "OK", checkm_complete = 100, checkm_contam = 0),
  row("P_old", "Prok alpha", status = "suppressed", ani = "OK",
      checkm_complete = 100, checkm_contam = 0),
  row("GCA_900000101.1", "Prok delta", ani = "OK", checkm_complete = 99,
      checkm_contam = 0.1, contigs = 2, contig_n50 = 3e6),
  row("GCA_900000102.1", "Prok delta", ani = "OK", checkm_complete = 99,
      checkm_contam = 0.1, contigs = 2, contig_n50 = 3e6),
  row("GCF_900000201.1", "Euk beta", reference = TRUE, ncbi_busco_complete = 0.999,
      contig_n50 = 2e6),
  row("GCA_900000202.1", "Euk beta", ncbi_busco_complete = 0.90, contig_n50 = 5e6),
  row("E_unresolved", "Euk beta", assembly_type = "unresolved diploid",
      ncbi_busco_complete = 1.0, contig_n50 = 10e6),
  row("E2_ref", "Euk gamma", reference = TRUE, ncbi_busco_complete = 0.90,
      contig_n50 = 1e6),
  row("E2_long", "Euk gamma", ncbi_busco_complete = 0.99, contig_n50 = 8e6),
  row("E3_reference", "Euk delta", reference = TRUE, annotated = FALSE,
      ncbi_busco_complete = 0.80, contig_n50 = 1e6),
  row("GCF_003_refseq", "Euk delta", annotated = TRUE,
      source_database = "SOURCE_DATABASE_GENBANK", ncbi_busco_complete = 0.99,
      contig_n50 = 8e6),
  row("RS_004_refseq", "Euk epsilon", annotated = TRUE,
      source_database = "SOURCE_DATABASE_REFSEQ", ncbi_busco_complete = 0.85,
      contig_n50 = 1e6),
  row("GCA_004_other", "Euk epsilon", annotated = TRUE,
      ncbi_busco_complete = 0.99, contig_n50 = 8e6),
  row("E6_unannotated", "Euk zeta", annotated = FALSE,
      ncbi_busco_complete = 0.95, contig_n50 = 8e6,
      paired_accession = "GCF_006_paired")
))
meta$source_database[meta$accession == "GCA_004_other"] <- NA_character_

ranked <- rank_assembly_candidates(meta)
best <- ranked$best
# The recorded accessions are the former defaults with metadata alone.
check(identical(best$accession, c(
  "GCF_900000201.1", "E3_reference", "RS_004_refseq", "E2_ref",
  "E6_unannotated", "P_best", "GCA_900000101.1"
)), "metadata-only defaults select the same eukaryote and prokaryote genomes")

# The fourth prokaryote would rank first by gap fraction in the final phase
# but is outside the default prefilter because its accession sorts last.
prefilter_meta <- do.call(rbind, lapply(seq_len(4), function(index) {
  row(
    paste0("Prok_", index), "Prok prefilter", reference = index == 1L,
    ani = "OK", checkm_complete = 99, checkm_contam = 0.1,
    ungapped_length = if (index == 4L) 4e6 else 3e6,
    total_length = 4e6
  )
}))
prefilter_result <- rank_assembly_candidates(prefilter_meta)
check(
  identical(prefilter_result$best$accession, "Prok_1") &&
    is.na(prefilter_result$audit$final_rank[4]),
  "metadata prefilter preserves the winner despite a lower-gap fourth candidate"
)

audit <- ranked$audit
reason <- function(acc) audit$exclusion_reason[audit$accession == acc]
check(identical(reason("P_ani_failed"), "ani_failed"),
      "hard filter: ANI Failed candidate is excluded with an audit reason")
check(identical(reason("P_atypical"), "atypical: contaminated"),
      "hard filter: atypical candidate is excluded with its NCBI warning")
check(identical(reason("P_single_cell"), "atypical: derived from single cell"),
      "hard filter: atypical source-material warning is excluded before ranking")
check(identical(reason("P_old"), "not_current"),
      "hard filter: suppressed/replaced candidate is excluded")
check(identical(reason("E_unresolved"), "unsupported_assembly_type: unresolved diploid"),
      "hard filter: unresolved diploid candidate is excluded")

euk_basis <- best$selection_basis[best$species == "Euk beta"]
check(identical(euk_basis, "reference_metadata_baseline"),
      "audit: eukaryote selection records the metadata baseline basis")

check(isTRUE(audit$is_refseq[audit$accession == "GCF_003_refseq"]) &&
        isTRUE(audit$is_refseq[audit$accession == "RS_004_refseq"]) &&
        identical(audit$is_refseq[audit$accession == "GCA_004_other"], FALSE),
      "audit: RefSeq detection accepts GCF accessions and source metadata without NA values")
check(identical(
  audit$assembly_equivalence_key[audit$accession == "E6_unannotated"],
  "E6_unannotated|GCF_006_paired"
), "audit: paired accessions use a stable lexical equivalence key")
if (fail > 0L) { cat("\n", fail, " test(s) FAILED\n", sep = ""); quit(status = 1) }
cat("\nAll Stage 0 quality-selection tests passed.\n")
