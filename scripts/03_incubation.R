source("scripts/common.R")
suppressPackageStartupMessages(library(limma))
data <- prepared()
b <- data$incubation
taxonomy <- data$taxonomy
family <- taxonomy[rownames(b), "family"]
unknown <- is.na(family) | tolower(family) %in% c("unclassified", "uncultured", "")
parent <- apply(
  taxonomy[rownames(b), c("domain", "phylum", "class", "order"), drop = FALSE], 1,
  function(v) paste(ifelse(is.na(v), "NA", v), collapse = ";")
)
family[unknown] <- paste0("Unassigned family [", parent[unknown], "]")
family_key <- paste(parent, family, sep = ";")
families <- rowsum(b, family_key, reorder = FALSE)
family_labels <- family[match(rownames(families), family_key)]
trajectory_class <- function(delta) {
  ifelse(delta[, 2] <= delta[, 3] & delta[, 3] <= delta[, 4] & delta[, 4] >= 1, "Sustained",
    ifelse(apply(delta[, 2:4, drop = FALSE], 1, max) >= 1, "Bloom", "None")
  )
}
response <- function(x, labels) {
  r <- relative_abundance(x)
  z <- clr(x)
  delta <- sweep(z, 1, z[, 1], "-") / log(2)
  data.frame(
    ID = rownames(x), Label = labels, baseline_reads = x[, 1], baseline_zero = x[, 1] == 0,
    WT = r[, 1], T1 = r[, 2], T2 = r[, 3], T3 = r[, 4],
    change_percentage_points = 100 * (r[, 4] - r[, 1]),
    relative_abundance_ratio_T3_WT = ifelse(r[, 1] > 0, r[, 4] / r[, 1], NA),
    delta_CLR_log2_T1 = delta[, 2], delta_CLR_log2_T2 = delta[, 3],
    delta_CLR_log2_T3 = delta[, 4], Class = trajectory_class(delta)
  )
}
labels <- apply(
  taxonomy[rownames(b), c("genus", "family", "order", "class", "phylum"), drop = FALSE],
  1, function(v) v[which(!is.na(v))[1]]
)
asv_results <- response(b, paste(labels, rownames(b)))
asv_results$family <- family
write_table(asv_results, "Table_S3_incubation_ASV.tsv")
write_table(response(families, family_labels), "Table_S4_incubation_family.tsv")
write_tsv(data.frame(ASV = rownames(b), family_key = family_key, family_label = family), "family_membership.tsv")

# Selection for descriptive display only: WT is the unamended source sample.
# There is no independent bottle replication or time-matched unamended control.
selection_counts <- data$incubation_selection
design <- model.matrix(~ c(0, 1, 2, 3))
fit <- eBayes(lmFit(clr(selection_counts), design), trend = TRUE, robust = TRUE)
test <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
p <- ifelse(test$logFC > 0, test$P.Value / 2, 1 - test$P.Value / 2)
selection <- data.frame(
  ASV = rownames(test), slope = test$logFC, p_one_sided = p,
  BH = p.adjust(p, "BH"), residual_df = fit$df.residual
)
write_tsv(selection, "incubation_display_selection.tsv")

# Sensitivity around each matrix's actual half-minimum-positive pseudocount.
sensitivity <- list()
for (rank in c("ASV", "family")) {
  x <- if (rank == "ASV") b else families
  base <- min(x[x > 0]) / 2
  for (multiplier in c(0.5, 1, 2)) {
    z <- clr(x, base * multiplier)
    delta <- sweep(z, 1, z[, 1], "-") / log(2)
    sensitivity[[paste(rank, multiplier)]] <- data.frame(
      rank = rank, ID = rownames(x), pseudocount = base * multiplier,
      delta_CLR_log2_T3 = delta[, 4], Class = trajectory_class(delta)
    )
  }
}
write_table(do.call(rbind, sensitivity), "pseudocount_sensitivity_main.tsv")
record_session("incubation")
