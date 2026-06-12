# correlations_combined_refactor.R
suppressPackageStartupMessages({
  library(ggplot2)
  library(phyloseq)
  library(dplyr)
  library(tidyr)
  library(randomForest)
  library(glmnet)
  library(igraph)
  library(SpiecEasi)   # devtools::install_github("zdk123/SpiecEasi")
})

setwd("/home/ryan/Projects/PI/Clark/R-code/results/")

# --------------------------------------------------------------------
# Output dirs
# --------------------------------------------------------------------
out_dir <- "correlations_clr/combination_analysis"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
incub_dir <- "incubations"

# --------------------------------------------------------------------
# Load and prepare data
# --------------------------------------------------------------------
load("../phyloseq.RData")
set.seed(555)

# --------------------------------------------------------------------
# Read incubation results (ASV level) EARLY so filters can preserve them
# --------------------------------------------------------------------
incub_asv_file <- file.path(incub_dir, "ASV_fold_changes.tsv")
incub_sig_asvs <- character(0)
if (file.exists(incub_asv_file)) {
  inc_df <- read.table(incub_asv_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  incub_sig_asvs <- inc_df %>% filter(Significant == TRUE) %>% pull(taxon)
  cat(sprintf("Incubation: %d ASVs with >2-fold increase\n", length(incub_sig_asvs)))
} else {
  cat("No ASV incubation file found; continuing without incubation flags.\n")
}

# Extract sq#### from incubation taxon strings like "NS4 marine group-sq35"
incub_sig_sq <- inc_df %>%
  dplyr::filter(Significant == TRUE) %>%
  dplyr::pull(taxon) %>%
  sub("^.*-?(sq[0-9]+).*$", "\\1", .) %>%   # keep sq#### even if preceded by '-' or '_'
  trimws()

incub_sig_asvs <- unique(incub_sig_sq)

# --------------------------------------------------------------------

ps_rarefied <- rarefy_even_depth(
  client_ps, sample.size = min(sample_sums(client_ps)),
  rngseed = FALSE, replace = TRUE, trimOTUs = FALSE, verbose = TRUE
)
ps_rel <- transform_sample_counts(ps_rarefied, function(x) x / sum(x))

# ----- ASV naming to MATCH incubation (Order_cleanId) -----
orig_ids <- taxa_names(ps_rel)
clean_ids <- vapply(orig_ids, function(x) strsplit(x, ";")[[1]][1], character(1))
tx <- as.data.frame(tax_table(ps_rel))
ord_idx <- which(tolower(colnames(tx)) == "order")
ord_vec <- if (length(ord_idx) == 1) tx[[ord_idx]] else NA
asv_names_harmonized <- paste0(ifelse(is.na(ord_vec), "Unclassified", ord_vec), "_", clean_ids)
taxa_names(ps_rel) <- asv_names_harmonized

# Incubation-safe filter: keep if passes rule OR is incubation significant
keep_by_rule <- filter_taxa(
  ps_rel,
  function(x) { sum(x > 0.001) >= 3 | max(x) >= 0.005 },
  prune = FALSE
)

tax_sq <- sub("^.*_(sq[0-9]+).*$", "\\1", taxa_names(ps_rel))  # Order_sq#### -> sq####
keep_by_incub <- tax_sq %in% incub_sig_asvs

keep <- keep_by_rule | keep_by_incub

ps_filtered <- prune_taxa(keep, ps_rel)

cat(sprintf("Kept taxa: %d (rule=%d, incub=%d, union=%d)\n",
            ntaxa(ps_filtered),
            sum(keep_by_rule),
            sum(keep_by_incub),
            sum(keep)))

# Community matrix (samples x ASVs)
comm <- as.data.frame(t(as(object = phyloseq::otu_table(ps_filtered), Class = "matrix")))

# Metadata alignment
rate_meta <- read.table("../rate_metadata.tsv", header = TRUE, sep = "\t", quote = "", stringsAsFactors = FALSE)
meta <- as.data.frame(as.matrix(sample_data(ps_rarefied)))
meta$sample.names <- rownames(meta)
meta[is.na(meta)] <- "NM"
meta$Sample_Num <- as.integer(gsub("x","", meta$Sample_Num))

meta_ext <- merge(meta, rate_meta, by = "Sample_Num")
meta_ext <- meta_ext[!is.na(meta_ext$Acet_Deg), ]
meta_ext <- meta_ext[!grepl("t", meta_ext$Site), ]

if ("Type" %in% colnames(meta_ext)) {
  n_before <- nrow(meta_ext)
  meta_ext <- meta_ext[meta_ext$Type != "experimental", ]
  n_after <- nrow(meta_ext)
  cat(sprintf("Removed %d experimental samples\nRemaining samples: %d\n", n_before - n_after, n_after))
}

OTU.abund <- comm[rownames(comm) %in% meta_ext$SampleID, , drop = FALSE]
sample_order <- rownames(OTU.abund)
meta_filt <- meta_ext[match(sample_order, meta_ext$SampleID), ]

# --------------------------------------------------------------------
# CLR transform (for correlations, modules, & optional model inputs)
# --------------------------------------------------------------------
nz <- OTU.abund[OTU.abund > 0]
pseudocount <- if (length(nz)) min(nz) / 2 else 0.5
OTU.pseudo <- OTU.abund + pseudocount
OTU.clr <- as.data.frame(t(apply(OTU.pseudo, 1, function(x) log(x / exp(mean(log(x)))))))

# Filter out near-constant ASVs (post-CLR)
asv_sd <- apply(OTU.clr, 2, sd, na.rm = TRUE)
keep_sd <- asv_sd > 1e-6
keep_incub_cols <- colnames(OTU.clr) %in% incub_sig_asvs

OTU.clr.filt <- OTU.clr[, keep_sd | keep_incub_cols, drop = FALSE]
cat(sprintf("Working with %d ASVs after CLR/SD filter (incubation-safe)\n", ncol(OTU.clr.filt)))

# Helper: incubation flag for any ASV vector
flag_incub <- function(x) {
  sub("^.*[_-](sq[0-9]+).*$", "\\1", x) %in% incub_sig_asvs
}

# Aesthetic helpers
pal_accent <- c("darkred", "darkblue", "gray60", "gray80", "brown")
theme_clean <- function() {
  theme_minimal(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      plot.title = element_text(face = "bold"),
      strip.text = element_text(size = 8, face = "bold")
    )
}

# ====================================================================
# METHOD 1: SPIEC-EASI Network (positive edges + module correlations)
# ====================================================================
cat("\n=== SpiecEasi Network Analysis (MB) ===\n")
ps_sp <- prune_samples(sample_names(ps_filtered) %in% meta_filt$SampleID, ps_filtered)
ps_sp <- prune_taxa(taxa_sums(ps_sp) > 0, ps_sp)

cat(sprintf("Running SpiecEasi on %d ASVs and %d samples\n", ntaxa(ps_sp), nsamples(ps_sp)))

set.seed(123)
sp_res <- spiec.easi(
  ps_sp, method = "mb",
  lambda.min.ratio = 1e-2, nlambda = 20,
  pulsar.params = list(rep.num = 30, ncores = 4)
)

cat("SpiecEasi complete. Building graph...\n")
g_full <- adj2igraph(getRefit(sp_res), vertex.attr = list(name = taxa_names(ps_sp)))

# edge signs
betaMat <- as.matrix(symBeta(getOptBeta(sp_res)))
edge_signs <- sapply(1:ecount(g_full), function(i) {
  e <- ends(g_full, i)
  i1 <- which(taxa_names(ps_sp) == e[1])
  i2 <- which(taxa_names(ps_sp) == e[2])
  sign(betaMat[i1, i2])
})
E(g_full)$sign <- edge_signs

# positive-only
g_pos <- delete_edges(g_full, which(E(g_full)$sign < 0))
g_pos <- delete_vertices(g_pos, which(degree(g_pos) == 0))
cat(sprintf("Positive network: %d ASVs, %d edges\n", vcount(g_pos), ecount(g_pos)))

if (vcount(g_pos) > 0) {
  comms <- cluster_louvain(g_pos)
  module_df <- data.frame(ASV = V(g_pos)$name, Module = membership(comms))
  V(g_pos)$module <- as.character(module_df$Module[match(V(g_pos)$name, module_df$ASV)])

  # Module "abundance": mean CLR across module ASVs
  modules <- sort(unique(module_df$Module))
  mod_tbl <- lapply(modules, function(m) {
    mod_asvs <- module_df$ASV[module_df$Module == m]
    keep <- intersect(mod_asvs, colnames(OTU.clr.filt))
    if (length(keep) == 0) return(NULL)
    mod_vec <- rowMeans(OTU.clr.filt[, keep, drop = FALSE])
    ct <- tryCatch(cor.test(mod_vec, meta_filt$Acet_Deg, method = "spearman", exact = FALSE), error = function(e) NULL)
    if (is.null(ct)) return(NULL)
    data.frame(
      Module = m,
      N_ASVs = length(keep),
      Spearman_rho = unname(ct$estimate),
      p_value = ct$p.value,
      Members_preview = paste(head(gsub("_sq.*$", "", keep), 5), collapse = "; ")
    )
  })
  mod_res <- bind_rows(mod_tbl)
  if (!is.null(mod_res) && nrow(mod_res) > 0) {
    mod_res <- mod_res %>%
      mutate(p_adj = p.adjust(p_value, method = "fdr")) %>%
      arrange(desc(Spearman_rho))

    write.table(mod_res, file.path(out_dir, "spieceasi_modules_spearman_clr.tsv"),
                sep = "\t", row.names = FALSE, quote = FALSE)
    write.table(module_df, file.path(out_dir, "spieceasi_asv_modules.tsv"),
                sep = "\t", row.names = FALSE, quote = FALSE)

    # Module correlation plot
    gp_mod <- ggplot(mod_res, aes(x = reorder(paste0("Module ", Module), Spearman_rho), y = Spearman_rho)) +
      geom_col(alpha = 0.8, fill = "darkred") +
      geom_text(aes(label = N_ASVs), hjust = -0.15, size = 3) +
      coord_flip() +
      theme_clean() +
      labs(x = "SpiecEasi Module", y = "Spearman's rho (CLR)",
           title = "Modules: Correlation with Acetate Degradation",
           subtitle = "Bar labels show ASV count")
    ggsave(file.path(out_dir, "spieceasi_module_correlations.pdf"), gp_mod, width = 10, height = 8)

    # Network (base plotting; keep simple but clean)
    mod_max <- max(module_df$Module)
    mod_cols <- grDevices::rainbow(mod_max)
    V(g_pos)$color <- mod_cols[as.integer(V(g_pos)$module)]
    pdf(file.path(out_dir, "spieceasi_network_positive.pdf"), width = 11, height = 11)
    plot(g_pos, vertex.size = 4, vertex.label = NA, edge.width = 0.8,
         edge.color = "gray70", main = "SpiecEasi Network (Positive Edges)")
    legend("topleft", legend = paste("Module", 1:mod_max), col = mod_cols, pch = 19, cex = 0.8, bty = "n")
    dev.off()
  } else {
    cat("No module correlation results.\n")
  }
} else {
  cat("No positive SpiecEasi network.\n")
}

# ====================================================================
# METHOD 2: Individual ASV correlations (CLR + Spearman, positive focus)
# ====================================================================
cat("\n=== Individual ASV correlations (CLR + Spearman) ===\n")

asv_tbl <- lapply(seq_len(ncol(OTU.clr.filt)), function(i) {
  nm <- colnames(OTU.clr.filt)[i]
  xi <- OTU.clr.filt[, i]
  if (sd(xi) == 0 || sd(meta_filt$Acet_Deg) == 0) {
    return(data.frame(ASV = nm, Spearman_rho = NA, p_value = NA))
  }
  ct <- tryCatch(cor.test(xi, meta_filt$Acet_Deg, method = "spearman", exact = FALSE), error = function(e) NULL)
  if (is.null(ct)) {
    data.frame(ASV = nm, Spearman_rho = NA, p_value = NA)
  } else {
    data.frame(ASV = nm, Spearman_rho = unname(ct$estimate), p_value = ct$p.value)
  }
})
asv_res <- bind_rows(asv_tbl) %>%
  mutate(p_adj = p.adjust(p_value, method = "fdr"),
         Incubation_Sig = flag_incub(ASV),
         ASV_short = gsub("_sq.*$", "", ASV))

asv_pos <- asv_res %>%
  filter(!is.na(Spearman_rho), Spearman_rho > 0) %>%
  arrange(p_adj, desc(Spearman_rho))

write.table(asv_res, file.path(out_dir, "asv_spearman_clr_all.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(asv_pos, file.path(out_dir, "asv_spearman_clr_positive.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat(sprintf("Positive ASVs: %d total; %d significant (FDR<0.05)\n",
            nrow(asv_pos), sum(asv_pos$p_adj < 0.05, na.rm = TRUE)))

if (nrow(asv_pos) > 0) {
  topN <- head(asv_pos, 20) %>%
    mutate(Label = paste0(ASV_short, ifelse(Incubation_Sig, " *", "")))

  gp_asv <- ggplot(topN, aes(x = reorder(Label, Spearman_rho), y = Spearman_rho)) +
    geom_point(aes(size = -log10(p_adj), shape = Incubation_Sig), alpha = 0.9) +
    scale_shape_manual(values = c(`TRUE` = 17, `FALSE` = 16)) +
    coord_flip() +
    theme_clean() +
    labs(x = "ASV (Order; * incubation-sig)", y = "Spearman's rho (CLR)",
         title = "Top Positive ASVs",
         subtitle = "Point size = -log10(FDR); triangles = incubation significant")
  ggsave(file.path(out_dir, "asv_top_positive_dotplot.png"), gp_asv, width = 9, height = 7)

  # Small volcano-style for positives (rho vs -log10 p)
  top_vol <- asv_pos %>%
    mutate(Label = paste0(ASV_short, ifelse(Incubation_Sig, " *", "")))
  gp_vol <- ggplot(top_vol, aes(x = Spearman_rho, y = -log10(p_adj))) +
    geom_point(aes(color = Incubation_Sig), alpha = 0.6) +
    scale_color_manual(values = c(`TRUE` = "darkred", `FALSE` = "gray70")) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray50") +
    theme_clean() +
    labs(x = "Spearman's rho (CLR)", y = "-log10(FDR)",
         title = "ASVs: Positive Correlations (CLR + Spearman)",
         subtitle = "Red = incubation significant")
  ggsave(file.path(out_dir, "asv_positive_volcano.png"), gp_vol, width = 9, height = 7)
}

# ====================================================================
# METHOD 3: LASSO (positive coefficients focus)
# NOTE: We keep raw CLR features; LASSO is predictive, not inferential.
# ====================================================================
cat("\n=== LASSO Regression (CLR features) ===\n")
x <- as.matrix(OTU.clr.filt)
y <- meta_filt$Acet_Deg

set.seed(123)
cvfit <- cv.glmnet(x, y, alpha = 1, nfolds = max(3, min(10, nrow(x) - 1)))
fit <- glmnet(x, y, alpha = 1, lambda = cvfit$lambda.min)

coef_mat <- coef(fit)
lasso_df <- data.frame(
  ASV = rownames(coef_mat)[-1],
  Coefficient = as.vector(coef_mat)[-1],
  stringsAsFactors = FALSE
) %>%
  filter(Coefficient != 0) %>%
  arrange(desc(Coefficient)) %>%
  mutate(
    ASV_short = gsub("_sq.*$", "", ASV),
    Incubation_Sig = flag_incub(ASV)
  )

lasso_pos <- lasso_df %>% filter(Coefficient > 0)
write.table(lasso_df, file.path(out_dir, "lasso_selected_asvs.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(lasso_pos, file.path(out_dir, "lasso_positive_asvs.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat(sprintf("LASSO: %d positive, %d negative\n",
            nrow(lasso_pos), sum(lasso_df$Coefficient < 0)))

if (nrow(lasso_pos) > 0) {
  gp_lasso <- ggplot(lasso_pos, aes(x = reorder(paste0(ASV_short, ifelse(Incubation_Sig, " *", "")), Coefficient),
                                    y = Coefficient)) +
    geom_col(alpha = 0.85, fill = "darkred") +
    coord_flip() +
    theme_clean() +
    labs(x = "ASV (Order; * incubation-sig)", y = "LASSO coefficient",
         title = "LASSO: Positive Predictors of Acetate Degradation")
  ggsave(file.path(out_dir, "lasso_positive_coefficients.pdf"), gp_lasso, width = 9, height = 7)
}

# ====================================================================
# CONSENSUS: intersection/union with incubation overlay
# ====================================================================
cat("\n=== Consensus Positive Predictors ===\n")
consensus_set <- unique(c(asv_pos$ASV, lasso_pos$ASV))
if (length(consensus_set) > 0) {
  consensus_df <- data.frame(ASV = consensus_set, stringsAsFactors = FALSE) %>%
    mutate(ASV_short = gsub("_sq.*$", "", ASV),
           In_Individual = ASV %in% asv_pos$ASV,
           In_LASSO = ASV %in% lasso_pos$ASV,
           Method_Count = as.integer(In_Individual) + as.integer(In_LASSO),
           Incubation_Sig = flag_incub(ASV)) %>%
    left_join(asv_pos %>% select(ASV, Spearman_rho, p_adj), by = "ASV") %>%
    left_join(lasso_pos %>% select(ASV, Coefficient), by = "ASV") %>%
    arrange(desc(Method_Count), p_adj, desc(Spearman_rho), desc(Coefficient))

  write.table(consensus_df, file.path(out_dir, "consensus_positive_predictors.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)

  if (sum(consensus_df$Method_Count > 1) > 0) {
    gp_cons <- ggplot(filter(consensus_df, Method_Count > 1),
                      aes(x = reorder(paste0(ASV_short, ifelse(Incubation_Sig, " *", "")), Method_Count),
                          y = Method_Count)) +
      geom_col(alpha = 0.85, fill = "purple") +
      coord_flip() +
      theme_clean() +
      labs(x = "ASV (Order; * incubation-sig)", y = "# Methods",
           title = "Consensus Positive Predictors",
           subtitle = "ASVs identified by multiple methods")
    ggsave(file.path(out_dir, "consensus_positive_predictors.pdf"), gp_cons, width = 9, height = 7)
  }
}

cat("\n=== Analysis Complete ===\n")
cat("Focus: CLR + Spearman for ASVs, positive SpiecEasi modules, LASSO positives\n")
cat(sprintf("Incubation ASVs matched: %d\n", length(incub_sig_asvs)))
cat(sprintf("Results saved in: %s\n", out_dir))
