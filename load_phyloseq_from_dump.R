# file: ./load_phyloseq_from_dump.R
# purpose: Rebuild a single phyloseq object from exported pieces + optional tree
#
# Usage example:
#   Rscript load_phyloseq_from_dump.R \
#     --otu otu_table.tsv \
#     --tax taxonomy_table.tsv \
#     --meta sample_data.tsv \
#     --fasta refseq.fasta \
#     --tree asv.tree \
#     --out phyloseq_rebuilt.rds
#
# Notes:
# - The script will auto-detect whether OTU table needs transposing.
# - It will intersect IDs across OTU/tax/meta/fasta/tree and report what was dropped.
# - Tree is optional; if provided, it will be pruned to remaining taxa.

suppressPackageStartupMessages({
  library(optparse)
  library(phyloseq)
  library(Biostrings)
  library(ape)
})

opt_list <- list(
  make_option(c("--otu"),   type="character", help="Path to otu_table.tsv", metavar="FILE"),
  make_option(c("--tax"),   type="character", help="Path to taxonomy_table.tsv", metavar="FILE"),
  make_option(c("--meta"),  type="character", help="Path to sample_data.tsv", metavar="FILE"),
  make_option(c("--fasta"), type="character", help="Path to refseq.fasta", metavar="FILE"),
  make_option(c("--tree"),  type="character", default=NA, help="Optional Newick tree (e.g., asv.tree)", metavar="FILE"),
  make_option(c("--out"),   type="character", default="phyloseq_rebuilt.rds", help="Output .rds path", metavar="FILE")
)

opts <- parse_args(OptionParser(option_list = opt_list))

stop_if_missing <- function(x, flag) {
  if (is.null(x) || is.na(x) || !nzchar(x)) stop(sprintf("Missing required %s", flag))
  if (!file.exists(x)) stop(sprintf("File not found for %s: %s", flag, x))
}

stop_if_missing(opts$otu, "--otu")
stop_if_missing(opts$tax, "--tax")
stop_if_missing(opts$meta, "--meta")
stop_if_missing(opts$fasta, "--fasta")
if (!is.na(opts$tree)) stop_if_missing(opts$tree, "--tree")

message("Reading OTU table: ", opts$otu)
otu_df <- read.delim(opts$otu, header=TRUE, sep="\t", check.names=FALSE, row.names=1, stringsAsFactors=FALSE)

message("Reading taxonomy table: ", opts$tax)
tax_df <- read.delim(opts$tax, header=TRUE, sep="\t", check.names=FALSE, row.names=1, stringsAsFactors=FALSE)

message("Reading sample metadata: ", opts$meta)
meta_df <- read.delim(opts$meta, header=TRUE, sep="\t", check.names=FALSE, row.names=1, stringsAsFactors=FALSE)

message("Reading refseq FASTA: ", opts$fasta)
dna <- readDNAStringSet(opts$fasta)
taxa_fasta <- names(dna)
if (is.null(taxa_fasta) || anyNA(taxa_fasta) || any(taxa_fasta == "")) {
  stop("FASTA has missing/empty sequence names (headers). Headers must match ASV IDs.")
}

# --- Detect OTU orientation ---
taxa_tax <- rownames(tax_df)
taxa_otu_rows <- rownames(otu_df)
taxa_otu_cols <- colnames(otu_df)

overlap_rows <- length(intersect(taxa_otu_rows, taxa_tax))
overlap_cols <- length(intersect(taxa_otu_cols, taxa_tax))

taxa_are_rows <- NA
if (overlap_rows > overlap_cols) {
  taxa_are_rows <- TRUE
} else if (overlap_cols > overlap_rows) {
  taxa_are_rows <- FALSE
} else {
  # tie-break: try FASTA overlap
  overlap_rows2 <- length(intersect(taxa_otu_rows, taxa_fasta))
  overlap_cols2 <- length(intersect(taxa_otu_cols, taxa_fasta))
  if (overlap_rows2 > overlap_cols2) taxa_are_rows <- TRUE
  if (overlap_cols2 > overlap_rows2) taxa_are_rows <- FALSE
  if (is.na(taxa_are_rows)) {
    stop("Could not determine OTU orientation (taxa rows vs cols). Check that ASV IDs match between OTU/tax/FASTA.")
  }
}

if (!taxa_are_rows) {
  message("OTU appears to be samples x taxa; transposing to taxa x samples.")
  otu_df <- as.data.frame(t(otu_df), check.names=FALSE, stringsAsFactors=FALSE)
}

# --- Harmonize IDs ---
taxa_otu <- rownames(otu_df)
samps_otu <- colnames(otu_df)
samps_meta <- rownames(meta_df)

common_taxa <- Reduce(intersect, list(taxa_otu, taxa_tax, taxa_fasta))
if (length(common_taxa) == 0) stop("No shared taxa IDs across OTU, taxonomy, and FASTA.")

common_samps <- intersect(samps_otu, samps_meta)
if (length(common_samps) == 0) stop("No shared sample IDs between OTU table and sample_data.")

dropped_taxa <- list(
  otu = setdiff(taxa_otu, common_taxa),
  tax = setdiff(taxa_tax, common_taxa),
  fasta = setdiff(taxa_fasta, common_taxa)
)
dropped_samps <- list(
  otu = setdiff(samps_otu, common_samps),
  meta = setdiff(samps_meta, common_samps)
)

message(sprintf("Taxa: OTU=%d, TAX=%d, FASTA=%d, shared=%d",
                length(taxa_otu), length(taxa_tax), length(taxa_fasta), length(common_taxa)))
message(sprintf("Samples: OTU=%d, META=%d, shared=%d",
                length(samps_otu), length(samps_meta), length(common_samps)))

# Subset and order consistently
otu_df <- otu_df[common_taxa, common_samps, drop=FALSE]
tax_df <- tax_df[common_taxa, , drop=FALSE]
meta_df <- meta_df[common_samps, , drop=FALSE]
dna <- dna[common_taxa]

# Ensure numeric OTU matrix
otu_mat <- as.matrix(otu_df)
suppressWarnings(storage.mode(otu_mat) <- "numeric")
if (anyNA(otu_mat)) {
  stop("OTU table contains non-numeric values that became NA on numeric conversion.")
}

# Tax matrix (phyloseq wants matrix)
tax_mat <- as.matrix(tax_df)

# Build phyloseq components
OTU <- otu_table(otu_mat, taxa_are_rows=TRUE)
TAX <- tax_table(tax_mat)
META <- sample_data(meta_df)
REF <- refseq(dna)

# --- Optional tree ---
TREE <- NULL
if (!is.na(opts$tree)) {
  message("Reading tree: ", opts$tree)
  tr <- read.tree(opts$tree)

  # Prune tree to common taxa (tips must match taxa IDs)
  tips <- tr$tip.label
  keep <- intersect(tips, common_taxa)

  if (length(keep) == 0) {
    stop("Tree tip labels do not match ASV IDs (no overlap). Check that FastTree input headers match ASV IDs.")
  }

  drop <- setdiff(tips, keep)
  if (length(drop) > 0) {
    message(sprintf("Pruning tree: dropping %d tips not present in the rebuilt dataset.", length(drop)))
    tr <- drop.tip(tr, drop)
  }

  # Now also drop taxa not present in tree (so phyloseq components align)
  common_taxa2 <- intersect(common_taxa, tr$tip.label)
  if (length(common_taxa2) < length(common_taxa)) {
    message(sprintf("Dropping %d taxa not present in pruned tree to keep components consistent.",
                    length(setdiff(common_taxa, common_taxa2))))
    OTU <- prune_taxa(common_taxa2, OTU)
    TAX <- prune_taxa(common_taxa2, TAX)
    REF <- prune_taxa(common_taxa2, REF)
  }

  TREE <- phy_tree(tr)
}

# Build phyloseq object
ps <- if (is.null(TREE)) {
  phyloseq(OTU, TAX, META, REF)
} else {
  phyloseq(OTU, TAX, META, REF, TREE)
}

# Final sanity checks
message("Final phyloseq:")
message(sprintf("  taxa:   %d", ntaxa(ps)))
message(sprintf("  samples:%d", nsamples(ps)))
message(sprintf("  has tree: %s", !is.null(phy_tree(ps, errorIfNULL=FALSE))))

saveRDS(ps, opts$out)
message("Wrote: ", opts$out)

# Also optionally write a small report of drops
report_path <- sub("\\.rds$", ".rebuild_report.txt", opts$out)
con <- file(report_path, "wt")
writeLines("Rebuild report", con)
writeLines(sprintf("Taxa shared: %d", ntaxa(ps)), con)
writeLines(sprintf("Samples shared: %d", nsamples(ps)), con)
writeLines("", con)
writeLines("Dropped taxa (counts):", con)
writeLines(sprintf("  OTU-only:   %d", length(dropped_taxa$otu)), con)
writeLines(sprintf("  TAX-only:   %d", length(dropped_taxa$tax)), con)
writeLines(sprintf("  FASTA-only: %d", length(dropped_taxa$fasta)), con)
writeLines("", con)
writeLines("Dropped samples (counts):", con)
writeLines(sprintf("  OTU-only:  %d", length(dropped_samps$otu)), con)
writeLines(sprintf("  META-only: %d", length(dropped_samps$meta)), con)
close(con)
message("Wrote: ", report_path)
