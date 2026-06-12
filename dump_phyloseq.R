# file: ./export_phyloseq_sanitized.R
# purpose: Export phyloseq components with sanitized ASV IDs (tree-safe)

library(phyloseq)
library(Biostrings)

# ---- Load phyloseq ----
load("phyloseq.RData")

# set this to your object name
ps <- client_ps

# ---- Helper: sanitize ASV IDs ----
# rules:
#  - drop everything after first space or semicolon
#  - replace remaining bad chars with "_"
sanitize_ids <- function(x) {
  x <- sub("[ ;].*$", "", x)                 # cut at first space or semicolon
  x <- gsub("[^A-Za-z0-9_.-]", "_", x)       # keep only safe chars
  x
}

old_ids <- taxa_names(ps)
new_ids <- sanitize_ids(old_ids)

if (any(duplicated(new_ids))) {
  stop("Sanitization caused duplicate ASV IDs. Aborting to avoid data corruption.")
}

# apply new taxa names everywhere
taxa_names(ps) <- new_ids

# ---- Export OTU table ----
if (!is.null(otu_table(ps))) {
  otu_df <- as.data.frame(otu_table(ps))
  write.table(
    otu_df,
    "otu_table.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = TRUE
  )
  message("OTU table exported")
}

# ---- Export taxonomy table ----
if (!is.null(tax_table(ps))) {
  tax_df <- as.data.frame(tax_table(ps))
  write.table(
    tax_df,
    "taxonomy_table.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = TRUE
  )
  message("Taxonomy table exported")
}

# ---- Export sample metadata ----
if (!is.null(sample_data(ps))) {
  meta_df <- data.frame(sample_data(ps))
  write.table(
    meta_df,
    "sample_data.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = TRUE
  )
  message("Sample data exported")
}

# ---- Export reference sequences ----
if (!is.null(refseq(ps))) {
  dna <- refseq(ps)

  # enforce same sanitized names on FASTA headers
  names(dna) <- taxa_names(ps)

  writeXStringSet(dna, "refseq.fasta")
  message("Reference sequences exported")
}

# ---- Save ID mapping for traceability ----
id_map <- data.frame(
  original_id = old_ids,
  sanitized_id = new_ids,
  stringsAsFactors = FALSE
)

write.table(
  id_map,
  "asv_id_map.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message("ASV ID map written to asv_id_map.tsv")
message("All tables exported successfully (sanitized).")
