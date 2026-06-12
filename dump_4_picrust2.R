library(phyloseq)
library(Biostrings)
library(biomformat)

setwd("/home/ryan/Projects/Koonkie/Clark/R-code/results/")

# Load and prepare data - EXACTLY as in your analysis
load("../phyloseq.RData")
set.seed(555)
ps_rarefied = rarefy_even_depth(client_ps, sample.size = min(sample_sums(client_ps)),
                                 rngseed = FALSE, replace = TRUE, trimOTUs = TRUE, verbose = TRUE)

# Filter based on relative abundance (your criteria)
ps_rel = transform_sample_counts(ps_rarefied, function(x) x / sum(x))
ps_filtered = filter_taxa(ps_rel, function(x) {
  sum(x > 0.0005) >= 3 | max(x) >= 0.005
}, TRUE)

# Get the list of ASVs that passed filtering
filtered_asvs <- taxa_names(ps_filtered)

cat("Number of ASVs after filtering:", length(filtered_asvs), "\n")

# Now subset the RAREFIED COUNTS (not relative abundance) to these ASVs
ps_counts_filtered <- prune_taxa(filtered_asvs, ps_rarefied)

# Clean sequence IDs
refseq_final <- refseq(ps_counts_filtered)
original_names <- names(refseq_final)
clean_names <- gsub(";.*", "", original_names)

cat("\nOriginal names (first 5):\n")
print(head(original_names))
cat("\nCleaned names (first 5):\n")
print(head(clean_names))

# Update with clean names
names(refseq_final) <- clean_names
taxa_names(ps_counts_filtered) <- clean_names

# Export sequences
writeXStringSet(refseq_final, "picrust2_input_seqs_clean.fna")

# Export OTU table (rarefied counts for filtered ASVs only)
biom_obj <- make_biom(data = as(otu_table(ps_counts_filtered), "matrix"))
write_biom(biom_obj, "picrust2_input_table_clean.biom")

# Verify
cat("\n=== VERIFICATION ===\n")
cat("Number of filtered ASVs:", length(filtered_asvs), "\n")
cat("Number of sequences:", length(refseq_final), "\n")
cat("Number of OTUs in table:", ntaxa(ps_counts_filtered), "\n")
cat("Number of samples:", nsamples(ps_counts_filtered), "\n")
cat("IDs match:", all(names(refseq_final) == taxa_names(ps_counts_filtered)), "\n")

cat("\n=== Checking output files ===\n")
system("grep '^>' picrust2_input_seqs_clean.fna | head -5")

cat("\n=== Ready for PICRUSt2! ===\n")