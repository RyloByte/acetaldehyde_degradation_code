source("scripts/common.R")

counts <- read_matrix("data/counts.tsv.gz")
taxonomy <- read_matrix("data/taxonomy.tsv.gz")
metadata <- read_tsv("data/samples.tsv")
stopifnot(
  setequal(rownames(counts), rownames(taxonomy)),
  setequal(colnames(counts), metadata$SampleID),
  !anyDuplicated(metadata$SampleID), all(is.finite(counts)), all(counts >= 0)
)
taxonomy <- taxonomy[rownames(counts), , drop = FALSE]
rownames(metadata) <- metadata$SampleID
metadata <- metadata[colnames(counts), , drop = FALSE]

environmental_ids <- paste0("WA", seq(
  config$environmental_samples$first,
  config$environmental_samples$last
))
incubation_ids <- unlist(config$incubation_samples, use.names = FALSE)
stopifnot(all(c(environmental_ids, incubation_ids) %in% colnames(counts)))
organelle <- apply(taxonomy, 1, function(x) {
  any(grepl("chloroplast|mitochond|plastid", x, ignore.case = TRUE))
})
bacterial <- !organelle & !is.na(taxonomy[, "domain"]) & taxonomy[, "domain"] == "Bacteria"
environmental_rule <- abundance_rule(counts[, environmental_ids])
incubation_rule <- abundance_rule(counts[, incubation_ids])
environmental <- counts[environmental_rule & bacterial, environmental_ids]
incubation <- counts[incubation_rule & bacterial, incubation_ids]
# The exploratory display-selection model uses the abundance-qualified set before
# bacterial-target restriction. It is not a test of an acetaldehyde treatment effect.
incubation_selection <- counts[incubation_rule, incubation_ids]

meta <- metadata[environmental_ids, , drop = FALSE]
meta$Season <- season(meta$Date)
meta$Site <- factor(meta$Site)
meta$Tide_Flow <- trimws(meta$Tide_Flow)
meta$Tide_Flow[meta$Tide_Flow == "fllod"] <- "flood"
rates <- read_tsv("data/rates.tsv")
meta$Sample_Num <- as.integer(meta$Sample_Num)
stopifnot(config$response == "Acet_Deg", !anyDuplicated(rates$Sample_Num))
matched <- merge(meta, rates, by = "Sample_Num")
matched <- matched[!is.na(matched[[config$response]]), ]
matched <- matched[order(matched$Date, matched$Site), ]
stopifnot(
  !anyDuplicated(matched$SampleID),
  all(as.Date(matched$Date) == as.Date(matched$Rate_Date, "%d-%b-%y"))
)
ancillary <- read_tsv("data/environment.tsv")
keys <- c("SampleID", "Sample_Num", "Date", "Site")
stopifnot(!anyDuplicated(ancillary$SampleID), setequal(matched$SampleID, ancillary$SampleID))
check <- ancillary[match(matched$SampleID, ancillary$SampleID), ]
for (key in keys) stopifnot(all(as.character(matched[[key]]) == as.character(check[[key]])))
matched <- merge(matched, ancillary, by = keys, sort = FALSE)
matched <- matched[order(matched$Date, matched$Site), ]
stopifnot(
  nrow(matched) == 62, !anyNA(matched$Temperature_C),
  identical(matched$SampleID[is.na(matched$Salinity)], "WA5927")
)
write_table(matched, "Table_S5_matched_samples_with_ancillary.tsv")
write_tsv(
  meta[!meta$SampleID %in% matched$SampleID, c("SampleID", "Sample_Num", "Date", "Site")],
  "samples_missing_Acet_Deg.tsv", diagnostics
)
write_tsv(data.frame(
  ASV = rownames(counts), environmental_abundance_rule = environmental_rule,
  incubation_abundance_rule = incubation_rule, bacterial_target = bacterial,
  organelle = organelle, taxonomy
), "filter_ledger.tsv", diagnostics)
write_tsv(
  data.frame(ASV = rownames(environmental), environmental, check.names = FALSE),
  "environmental_counts.tsv"
)
write_tsv(
  data.frame(ASV = rownames(incubation), incubation, check.names = FALSE),
  "incubation_counts.tsv"
)
saveRDS(list(
  environmental = environmental, incubation = incubation,
  incubation_selection = incubation_selection, taxonomy = taxonomy,
  metadata = meta, matched = matched
), file.path(intermediate, "prepared_data.rds"))
cat(
  "Prepared", ncol(environmental), "field samples;", nrow(matched), "Acet_Deg matches;",
  nrow(environmental), "environmental and", nrow(incubation), "incubation ASVs.\n"
)
record_session("prepare")
