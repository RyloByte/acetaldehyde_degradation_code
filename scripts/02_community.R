source("scripts/common.R")
suppressPackageStartupMessages({
  library(vegan)
  library(picante)
})
data <- prepared()
e <- data$environmental
meta <- data$metadata
er <- relative_abundance(e)
tree <- ape::keep.tip(ape::read.tree("data/tree.nwk"), rownames(e))
if (!ape::is.rooted(tree)) tree <- ape::root(tree, outgroup = tree$tip.label[1], resolve.root = TRUE)
alpha <- data.frame(
  SampleID = colnames(e), Observed = colSums(e > 0),
  Shannon = diversity(t(e)), Faith_PD = pd(t(e), tree, include.root = TRUE)$PD, meta
)
write_tsv(alpha, "alpha_diversity.tsv")
omnibus <- list()
pairwise <- list()
beta <- list()
dispersion <- list()
for (group in c("Site", "Season", "Tide_Flow")) {
  keep <- !is.na(meta[[group]])
  if (group == "Tide_Flow") keep <- meta[[group]] %in% c("ebb", "flood")
  grp <- factor(meta[[group]][keep])
  for (metric in c("Observed", "Shannon", "Faith_PD")) {
    test <- kruskal.test(alpha[[metric]][keep] ~ grp)
    key <- paste(group, metric)
    omnibus[[key]] <- data.frame(
      group = group, metric = metric, H = unname(test$statistic),
      df = unname(test$parameter), p = test$p.value
    )
    comparisons <- pairwise.wilcox.test(alpha[[metric]][keep], grp,
      p.adjust.method = "BH", exact = FALSE
    )$p.value
    pairwise[[key]] <- data.frame(group = group, metric = metric, as.data.frame(as.table(comparisons)))
  }
  # Counts are the main analysis; proportions assess sequencing-depth sensitivity.
  for (scale in c("counts", "proportions")) {
    matrix <- if (scale == "counts") t(e) else t(er)
    distances <- vegdist(matrix[keep, ], method = "bray")
    set.seed(config$seed)
    test <- adonis2(distances ~ grp, permutations = config$community_permutations)
    key <- paste(group, scale)
    beta[[key]] <- data.frame(
      group = group, scale = scale, n = sum(keep),
      R2 = test$R2[1], F = test$F[1], p = test$`Pr(>F)`[1]
    )
    distances_to_centroid <- betadisper(distances, grp)
    set.seed(config$seed)
    test <- permutest(distances_to_centroid, permutations = config$community_permutations)
    dispersion[[key]] <- data.frame(
      group = group, scale = scale,
      F = test$tab$F[1], p = test$tab$`Pr(>F)`[1]
    )
  }
}
write_table(do.call(rbind, omnibus), "alpha_omnibus.tsv")
write_table(do.call(rbind, pairwise), "alpha_pairwise_BH.tsv")
write_table(do.call(rbind, beta), "beta_permanova.tsv")
write_table(do.call(rbind, dispersion), "beta_dispersion.tsv")
ordination <- cmdscale(vegdist(t(e), "bray"), k = 2, eig = TRUE)
write_tsv(data.frame(SampleID = colnames(e), ordination$points, meta), "ordination.tsv")
composition <- function(x, rank, file) {
  groups <- data$taxonomy[rownames(x), rank]
  groups[is.na(groups)] <- "Unassigned"
  proportions <- relative_abundance(rowsum(x, groups))
  write_tsv(data.frame(
    Taxon = rownames(proportions), mean_relative_abundance = rowMeans(proportions),
    proportions, check.names = FALSE
  ), file)
}
composition(e, "phylum", "environmental_phyla.tsv")
composition(data$incubation, "phylum", "incubation_phyla.tsv")
composition(data$incubation, "order", "incubation_orders.tsv")
record_session("community")
