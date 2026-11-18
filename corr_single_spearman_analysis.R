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

font_cache_dir <- file.path(tempdir(), "fontconfig-cache")
dir.create(font_cache_dir, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(XDG_CACHE_HOME = font_cache_dir)
options(bitmapType = "cairo")

repo_dir <- normalizePath(".", mustWork = TRUE)
results_dir <- normalizePath("../results", mustWork = TRUE)
setwd(results_dir)

plot_family <- "Times New Roman"
plot_text_size <- 26
plot_title_size <- 28

# --------------------------------------------------------------------
# Output dirs
# --------------------------------------------------------------------
out_dir_candidates <- "correlations_clr/combination_analysis_candidates"
out_dir_full <- "correlations_clr/combination_analysis_full"
dir.create(out_dir_candidates, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir_full, recursive = TRUE, showWarnings = FALSE)
incub_dir <- "incubations"

save_plot_triplet <- function(path_stub, plot_obj, width, height, dpi = 300, limitsize = TRUE) {
  agg_png <- function(filename, width, height, units, dpi = 300, ...) {
    ragg::agg_png(filename = filename, width = width, height = height, units = units, res = dpi, ...)
  }
  agg_jpeg <- function(filename, width, height, units, dpi = 300, ...) {
    ragg::agg_jpeg(filename = filename, width = width, height = height, units = units, res = dpi, quality = 100, ...)
  }
  ggsave(paste0(path_stub, ".pdf"), plot_obj, width = width, height = height,
         device = grDevices::cairo_pdf, limitsize = limitsize)
  ggsave(paste0(path_stub, ".png"), plot_obj, width = width, height = height, dpi = dpi,
         device = agg_png, limitsize = limitsize)
  ggsave(paste0(path_stub, ".jpg"), plot_obj, width = width, height = height, dpi = dpi,
         device = agg_jpeg, limitsize = limitsize)
}

# --------------------------------------------------------------------
# Load and prepare data
# --------------------------------------------------------------------
client_ps <- readRDS(file.path(results_dir, "phyloseq_dump", "phyloseq_rebuilt.rds"))
set.seed(555)

# Match alpha-diversity sample pruning
drop_ids <- c("WA5971","WA5972","WA5973","WA5974","WA5975","WA5976","WA5977","WA5978","WA5979",
              "WA5980","WA5981","WA5982","WA5983","WA5984","WA5985")
client_ps <- prune_samples(!(sample_names(client_ps) %in% drop_ids), client_ps)

# --------------------------------------------------------------------
# Read incubation limma trend results (ASV level) EARLY so filters can preserve them
# Candidate ASVs = q_greater <= 0.05 AND positive slope
# --------------------------------------------------------------------
incub_limma_file <- file.path(incub_dir, "asv_limma_trend_results.tsv")
incub_limma_sq <- character(0)
if (file.exists(incub_limma_file)) {
  limma_df <- read.table(incub_limma_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  if (!"ASV" %in% colnames(limma_df)) {
    stop("Limma trend file missing 'ASV' column: ", incub_limma_file)
  }
  if (!all(c("q_greater", "slope_CLR_per_step") %in% colnames(limma_df))) {
    stop("Limma trend file missing required columns (q_greater, slope_CLR_per_step): ", incub_limma_file)
  }
  incub_limma_sq <- limma_df %>%
    dplyr::filter(q_greater <= 0.05, slope_CLR_per_step > 0) %>%
    dplyr::pull(ASV) %>%
    sub("^.*?(sq[0-9]+).*$", "\\1", .) %>%
    tolower() %>%
    trimws() %>%
    unique()
  cat(sprintf("Incubation limma candidates: %d ASVs (q<=0.05, positive slope)\n",
              length(incub_limma_sq)))
} else {
  cat("No limma trend file found; continuing without incubation candidate flags.\n")
}
# --------------------------------------------------------------------

# --------------------------------------------------------------------
# Optional: read incubation trend classification (Sustained/Bloom responders)
# Produces:
#   incub_resp_sq  = character vector of "sq####" keys (lowercase)
#   incub_class_map = data.frame with added columns: sq, sq_ok
# --------------------------------------------------------------------
incub_class_file <- file.path(incub_dir, "asv_trend_exploratory_classified.tsv")

incub_resp_sq <- character(0)   # "sq####" keys for responders
incub_class_map <- NULL         # table for annotation/join later

.extract_sq <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  sq <- sub("^.*?(sq[0-9]+).*$", "\\1", x, ignore.case = TRUE)
  sq <- tolower(sq)
  sq[!grepl("^sq[0-9]+$", sq)] <- NA_character_   # reject non-matches
  sq
}

if (file.exists(incub_class_file)) {
  incub_class_map <- read.table(
    incub_class_file,
    header = TRUE, sep = "\t",
    stringsAsFactors = FALSE, check.names = FALSE
  )

  # --- locate the ASV id column robustly ---
  asv_col <- NULL
  if ("ASV" %in% colnames(incub_class_map)) {
    asv_col <- "ASV"
  } else if ("taxon" %in% colnames(incub_class_map)) {
    asv_col <- "taxon"
  } else {
    stop("Incubation classification file is missing an ASV identifier column (expected 'ASV' or 'taxon').")
  }

  incub_class_map$sq <- .extract_sq(incub_class_map[[asv_col]])
  incub_class_map$sq_ok <- !is.na(incub_class_map$sq)

  # responders = Bloom/Sustained
  incub_resp_sq <- incub_class_map %>%
    dplyr::filter(.data$sq_ok, .data$Class %in% c("Sustained", "Bloom")) %>%
    dplyr::pull(.data$sq) %>%
    unique()

  cat(sprintf("Incubation responders (Sustained/Bloom): %d\n", length(incub_resp_sq)))
  if (length(incub_resp_sq) == 0) {
    warning("Responder file loaded, but extracted 0 sq#### keys. Check ASV formatting in the file.")
  }
} else {
  cat("No incubation responder-classification file found; continuing without responder-class flags.\n")
}
# --------------------------------------------------------------------

ps_rel <- transform_sample_counts(client_ps, function(x) x / sum(x))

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
  function(x) { sum(x > 0.0005) >= 3 | max(x) >= 0.005 },
  prune = FALSE
)

tax_sq <- sub("^.*_(sq[0-9]+).*$", "\\1", taxa_names(ps_rel))  # Order_sq#### -> sq####

incub_keep_sq <- incub_limma_sq
keep_by_incub <- tax_sq %in% incub_keep_sq

keep <- keep_by_rule | keep_by_incub

ps_filtered_rule <- prune_taxa(keep_by_rule, ps_rel)
ps_filtered <- prune_taxa(keep, ps_rel)

cat(sprintf("Kept taxa (union rule OR incubation): %d (rule=%d, incub=%d)\n",
            ntaxa(ps_filtered),
            sum(keep_by_rule),
            sum(keep_by_incub)))

# Community matrix (samples x ASVs) for candidates/full (UNION set)
comm_candidates <- as.data.frame(t(as(object = phyloseq::otu_table(ps_filtered), Class = "matrix")))

# Metadata alignment
rate_meta <- read.table(file.path(repo_dir, "rate_metadata.tsv"), header = TRUE, sep = "\t", quote = "", stringsAsFactors = FALSE)
meta <- as.data.frame(as.matrix(sample_data(ps_filtered_rule)))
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

OTU.abund <- comm_candidates[rownames(comm_candidates) %in% meta_ext$SampleID, , drop = FALSE]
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
keep_sd <- rep(TRUE, ncol(OTU.clr))  # no extra SD filter to match alpha
OTU.clr.full <- OTU.clr[, keep_sd, drop = FALSE]
OTU.clr.filt <- OTU.clr.full
cat(sprintf("Working with %d ASVs after CLR (rule-only, no SD drop)\n", ncol(OTU.clr.full)))

# global taxonomy map (for adding rank info to outputs)
tax_map_all <- as.data.frame(tax_table(ps_filtered)) %>%
  tibble::rownames_to_column("Taxon_ID")

# --------------------------------------------------------------------
# Helper: run Spearman (permutation) for a response vector y vs CLR matrix X
# --------------------------------------------------------------------
run_spearman_perm <- function(y, X, out_prefix, outdir, tax_map = NULL) {
  nperm <- 50000
  set.seed(555)
  if (!all(is.finite(y))) stop("Non-finite values in response.")
  n <- length(y)
  y_rank <- rank(y, ties.method = "average")
  y_z <- as.numeric(scale(y_rank, center = TRUE, scale = TRUE))
  perm_idx <- replicate(nperm, sample.int(n), simplify = "matrix")
  y_perm <- matrix(y_rank[perm_idx], nrow = n, ncol = nperm)
  y_perm_z <- scale(y_perm, center = TRUE, scale = TRUE)

  asv_tbl <- lapply(seq_len(ncol(X)), function(i) {
    nm <- colnames(X)[i]
    xi <- X[, i]
    xr <- rank(xi, ties.method = "average")
    xz <- as.numeric(scale(xr, center = TRUE, scale = TRUE))
    if (!all(is.finite(xz)) || sd(xz) == 0 || sd(y_z) == 0) {
      return(data.frame(ASV = nm, Spearman_rho = NA, p_value = NA))
    }
    rho_obs <- sum(xz * y_z) / (n - 1)
    rho_perm <- colSums(y_perm_z * xz) / (n - 1)
    p_perm <- (1 + sum(abs(rho_perm) >= abs(rho_obs))) / (nperm + 1)
    data.frame(ASV = nm, Spearman_rho = rho_obs, p_value = p_perm)
  })

  asv_res <- bind_rows(asv_tbl) %>%
    mutate(p_adj = p.adjust(p_value, method = "fdr"),
           ASV_short = gsub("_sq.*$", "", ASV))

  if (!is.null(tax_map)) {
    asv_res <- asv_res %>% left_join(tax_map, by = c("ASV" = "Taxon_ID"))
  }

  out_all <- file.path(outdir, paste0(out_prefix, "_spearman_clr_all.tsv"))
  out_pos <- file.path(outdir, paste0(out_prefix, "_spearman_clr_positive.tsv"))
  out_neg <- file.path(outdir, paste0(out_prefix, "_spearman_clr_negative.tsv"))
  asv_pos <- asv_res %>%
    filter(!is.na(Spearman_rho), Spearman_rho > 0) %>%
    arrange(p_adj, desc(Spearman_rho))
  asv_neg <- asv_res %>%
    filter(!is.na(Spearman_rho), Spearman_rho < 0) %>%
    arrange(p_adj, Spearman_rho)
  write.table(asv_res, out_all, sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(asv_pos, out_pos, sep = "\t", row.names = FALSE, quote = FALSE)
  if (nrow(asv_neg) > 0) {
    write.table(asv_neg, out_neg, sep = "\t", row.names = FALSE, quote = FALSE)
  }
  list(all = asv_res, pos = asv_pos, neg = asv_neg)
}

flag_incub <- function(x) {
  sq <- sub("^.*[_-](sq[0-9]+).*$", "\\1", x)
  sq %in% incub_keep_sq
}

# Aesthetic helpers
pal_accent <- c("darkred", "darkblue", "gray60", "gray80", "brown")
theme_clean <- function() {
  theme_minimal(base_size = 26, base_family = plot_family) +
    theme(
      text = element_text(family = plot_family),
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      axis.text = element_text(size = plot_text_size, color = "black", family = plot_family),
      axis.title = element_text(size = plot_title_size, face = "bold", family = plot_family),
      legend.text = element_text(size = plot_text_size, family = plot_family),
      legend.title = element_text(size = plot_title_size, face = "bold", family = plot_family),
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      strip.text = element_text(size = plot_text_size, face = "bold", family = plot_family),
      plot.margin = ggplot2::margin(14, 18, 14, 14)
    )
}

cat("\n=== Individual ASV correlations (CLR + Spearman) ===\n")

# --------------------------------------------------------------------
# Restrict correlation testing to incubation *candidate set* (sq#### key)
# Prefers responder classification (Bloom/Sustained) if available,
# else falls back to >2-fold incubation hits.
# --------------------------------------------------------------------
asv_sq <- sub("^.*_(sq[0-9]+).*$", "\\1", colnames(OTU.clr.filt))  # Order_sq#### -> sq####

incub_keep_sq <- incub_limma_sq
keep_incub_only <- asv_sq %in% incub_keep_sq

cat(sprintf("Restricting Spearman tests to incubation candidate ASVs: %d of %d\n",
            sum(keep_incub_only), ncol(OTU.clr.filt)))

OTU.clr.filt <- OTU.clr.filt[, keep_incub_only, drop = FALSE]
cand_tax_map <- tax_map_all %>% filter(Taxon_ID %in% colnames(OTU.clr.filt))
full_tax_map <- tax_map_all %>% filter(Taxon_ID %in% colnames(OTU.clr.full))

res_candidates <- run_spearman_perm(meta_filt$Acet_Deg, OTU.clr.filt, "candidates_asv", out_dir_candidates, cand_tax_map)
res_full_acet <- run_spearman_perm(meta_filt$Acet_Deg, OTU.clr.full, "full_asv", out_dir_full, full_tax_map)
asv_res <- res_candidates$all
asv_pos <- res_candidates$pos
asv_res_full <- res_full_acet$all
asv_pos_full <- res_full_acet$pos

# annotate with incubation class if available
if (!is.null(incub_class_map)) {
  asv_res <- asv_res %>%
    mutate(sq = sub("^.*_(sq[0-9]+).*$", "\\1", ASV)) %>%
    left_join(incub_class_map %>% select(sq, Class), by = "sq")
  asv_pos <- asv_pos %>%
    mutate(sq = sub("^.*_(sq[0-9]+).*$", "\\1", ASV)) %>%
    left_join(incub_class_map %>% select(sq, Class), by = "sq")
}

cat(sprintf("Positive ASVs (candidates): %d total; %d significant (FDR<0.05)\n",
            nrow(asv_pos), sum(asv_pos$p_adj < 0.05, na.rm = TRUE)))

# ====================================================================
# BOOTSTRAP: Effect size uncertainty (Spearman rho CI) for positive ASVs (candidates)
# ====================================================================
cat("\n=== Bootstrap CIs for Spearman rho (positive candidate ASVs) ===\n")
nboot <- 2000
set.seed(555)

if (nrow(asv_pos) > 0) {
  y <- meta_filt$Acet_Deg
  n <- length(y)
  y_rank <- rank(y, ties.method = "average")
  y_z <- as.numeric(scale(y_rank, center = TRUE, scale = TRUE))

  pos_asvs <- asv_pos$ASV
  X <- as.matrix(OTU.clr.filt[, pos_asvs, drop = FALSE])

  rho_boot <- matrix(NA_real_, nrow = ncol(X), ncol = nboot)
  rownames(rho_boot) <- colnames(X)

  for (b in seq_len(nboot)) {
    idx <- sample.int(n, size = n, replace = TRUE)
    yb <- y[idx]
    yb_rank <- rank(yb, ties.method = "average")
    yb_z <- as.numeric(scale(yb_rank, center = TRUE, scale = TRUE))
    if (!all(is.finite(yb_z)) || sd(yb_z) == 0) next
    Xb <- X[idx, , drop = FALSE]
    for (j in seq_len(ncol(Xb))) {
      xj <- Xb[, j]
      xj_rank <- rank(xj, ties.method = "average")
      xj_z <- as.numeric(scale(xj_rank, center = TRUE, scale = TRUE))
      if (!all(is.finite(xj_z)) || sd(xj_z) == 0) next
      rho_boot[j, b] <- sum(xj_z * yb_z) / (n - 1)
    }
  }

  ci_tbl <- lapply(seq_len(nrow(rho_boot)), function(i) {
    nm <- rownames(rho_boot)[i]
    v <- rho_boot[i, ]
    v <- v[is.finite(v)]
    if (length(v) < max(50, 0.5 * nboot)) {
      return(data.frame(ASV = nm, rho_median = NA_real_, rho_q025 = NA_real_, rho_q975 = NA_real_, rho_q005 = NA_real_, rho_q995 = NA_real_, n_boot_ok = length(v)))
    }
    data.frame(
      ASV = nm,
      rho_median = median(v),
      rho_q025 = quantile(v, 0.025),
      rho_q975 = quantile(v, 0.975),
      rho_q005 = quantile(v, 0.005),
      rho_q995 = quantile(v, 0.995),
      n_boot_ok = length(v)
    )
  })

  ci_df <- bind_rows(ci_tbl) %>%
    mutate(ASV_short = gsub("_sq.*$", "", ASV)) %>%
    left_join(asv_pos %>% select(ASV, Spearman_rho, p_value, p_adj), by = "ASV") %>%
    arrange(desc(rho_median))

  write.table(ci_df, file.path(out_dir_candidates, "candidates_asv_positive_spearman_bootstrap_CI.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)

  top_plot_n <- min(30, sum(is.finite(ci_df$rho_median)))
  if (top_plot_n > 0) {
    plot_df <- ci_df %>%
      filter(is.finite(rho_median)) %>%
      slice_head(n = top_plot_n) %>%
      mutate(
        Label_str = make.unique(as.character(ASV)),
        Label = factor(Label_str, levels = rev(Label_str)),
        Sig = p_adj < 0.05
      )

    gp_ci_95 <- ggplot(plot_df, aes(x = Label, y = rho_median)) +
      geom_point(aes(shape = Sig, fill = Sig), alpha = 0.9, color = "black", size = 3) +
      scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 21)) +
      scale_fill_manual(values = c(`TRUE` = "steelblue", `FALSE` = "white")) +
      geom_errorbar(aes(ymin = rho_q025, ymax = rho_q975), width = 0.2, alpha = 0.7) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
      coord_flip() +
      theme_clean() +
      labs(
        x = "ASV (Order)",
        y = "Spearman rho (bootstrap median +/- 95% CI)",
        title = NULL,
        subtitle = NULL
      )

    gp_ci_99 <- ggplot(plot_df, aes(x = Label, y = rho_median)) +
      geom_point(aes(shape = Sig, fill = Sig), alpha = 0.9, color = "black", size = 3) +
      scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 21)) +
      scale_fill_manual(values = c(`TRUE` = "steelblue", `FALSE` = "white")) +
      geom_errorbar(aes(ymin = rho_q005, ymax = rho_q995), width = 0.2, alpha = 0.7) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
      coord_flip() +
      theme_clean() +
      labs(
        x = "ASV (Order)",
        y = "Spearman rho (bootstrap median +/- 99% CI)",
        title = NULL,
        subtitle = NULL
      )

    save_plot_triplet(file.path(out_dir_candidates, "candidates_asv_positive_bootstrap_CI_top30"), gp_ci_95, width = 12, height = 10)
    save_plot_triplet(file.path(out_dir_candidates, "candidates_asv_positive_bootstrap_CI_top30_99CI"), gp_ci_99, width = 12, height = 10)
  }

  cat(sprintf("Bootstrap CI complete. Wrote: %s\n",
              file.path(out_dir_candidates, "candidates_asv_positive_spearman_bootstrap_CI.tsv")))
} else {
  cat("No positive ASVs found; skipping bootstrap CI.\n")
}

# ------------------------- Candidate ASV time traces (rate + CLR) -------------------------
pos_all_asvs <- asv_pos$ASV
if (length(pos_all_asvs) > 0) {
  # ensure a Date column
  if (!inherits(meta_filt$Rate_Date, "Date")) {
    meta_filt$Rate_Date <- as.Date(meta_filt$Rate_Date, format = "%d-%b-%y")
  }

  plot_mat <- OTU.clr.filt[, pos_all_asvs, drop = FALSE]
  long_df <- plot_mat %>%
    as.data.frame() %>%
    tibble::rownames_to_column(var = "SampleID") %>%
    pivot_longer(-SampleID, names_to = "ASV", values_to = "clr_abund") %>%
    left_join(meta_filt %>% select(SampleID, Site, Acet_Deg, Rate_Date), by = "SampleID") %>%
    filter(is.finite(Acet_Deg), !is.na(Rate_Date))

  # scale CLR to overlay on rate with secondary axis
  max_rate <- max(long_df$Acet_Deg, na.rm = TRUE)
  max_clr <- max(abs(long_df$clr_abund), na.rm = TRUE)
  scale_factor <- ifelse(max_clr > 0, max_rate / max_clr, 1)

  site_levels <- sort(unique(long_df$Site))
  site_cols <- setNames(scales::hue_pal()(length(site_levels)), site_levels)
  # limit to top 30 ASVs by significance (p_adj then rho)
  top30 <- asv_pos %>% arrange(p_adj, desc(Spearman_rho)) %>% slice_head(n = 30) %>% pull(ASV)
  long_df <- long_df %>% filter(ASV %in% top30)
  long_df$ASV <- factor(long_df$ASV, levels = top30)

  gp_trace <- ggplot(long_df, aes(x = Rate_Date)) +
    geom_line(aes(y = Acet_Deg, color = "Acet_Deg", group = 1), alpha = 0.7, linewidth = 0.6) +
    geom_point(aes(y = Acet_Deg, color = "Acet_Deg"), size = 2.2, alpha = 0.8, shape = 21, fill = "white") +
    geom_line(aes(y = clr_abund * scale_factor, color = Site, group = Site), alpha = 0.7) +
    geom_point(aes(y = clr_abund * scale_factor, color = Site), alpha = 0.9, size = 2.2, shape = 21, fill = "white") +
    scale_y_continuous(
      name = "Acetate degradation rate (Acet_Deg)",
      sec.axis = sec_axis(~ . / scale_factor, name = "CLR abundance")
    ) +
    scale_color_manual(
      values = c("Acet_Deg" = "black", site_cols),
      breaks = c("Acet_Deg", site_levels),
      name = "Lines/points"
    ) +
    facet_wrap(~ASV, ncol = 1, scales = "free_x") +
    theme_clean() +
    labs(
      title = NULL,
      x = "Date",
      color = "Lines/points"
    )

  save_plot_triplet(file.path(out_dir_candidates, "candidates_sig_asv_traces_Acet_Deg_time"),
                    gp_trace,
                    width = 14,
                    height = max(3.4 * length(top30), 5),
                    limitsize = FALSE)
} else {
  cat("No positive candidate ASVs; skipping time-trace plots.\n")
}

# ====================================================================
# BOOTSTRAP: Effect size uncertainty (Spearman rho CI) for positive ASVs (full set)
# ====================================================================
cat("\n=== Bootstrap CIs for Spearman rho (positive full ASVs) ===\n")
if (nrow(asv_pos_full) > 0) {
  y <- meta_filt$Acet_Deg
  n <- length(y)
  y_rank <- rank(y, ties.method = "average")
  y_z <- as.numeric(scale(y_rank, center = TRUE, scale = TRUE))

  pos_asvs <- asv_pos_full$ASV
  X <- as.matrix(OTU.clr.full[, pos_asvs, drop = FALSE])

  rho_boot <- matrix(NA_real_, nrow = ncol(X), ncol = nboot)
  rownames(rho_boot) <- colnames(X)

  for (b in seq_len(nboot)) {
    idx <- sample.int(n, size = n, replace = TRUE)
    yb <- y[idx]
    yb_rank <- rank(yb, ties.method = "average")
    yb_z <- as.numeric(scale(yb_rank, center = TRUE, scale = TRUE))
    if (!all(is.finite(yb_z)) || sd(yb_z) == 0) next
    Xb <- X[idx, , drop = FALSE]
    for (j in seq_len(ncol(Xb))) {
      xj <- Xb[, j]
      xj_rank <- rank(xj, ties.method = "average")
      xj_z <- as.numeric(scale(xj_rank, center = TRUE, scale = TRUE))
      if (!all(is.finite(xj_z)) || sd(xj_z) == 0) next
      rho_boot[j, b] <- sum(xj_z * yb_z) / (n - 1)
    }
  }

  ci_tbl <- lapply(seq_len(nrow(rho_boot)), function(i) {
    nm <- rownames(rho_boot)[i]
    v <- rho_boot[i, ]
    v <- v[is.finite(v)]
    if (length(v) < max(50, 0.5 * nboot)) {
      return(data.frame(ASV = nm, rho_median = NA_real_, rho_q025 = NA_real_, rho_q975 = NA_real_, rho_q005 = NA_real_, rho_q995 = NA_real_, n_boot_ok = length(v)))
    }
    data.frame(
      ASV = nm,
      rho_median = median(v),
      rho_q025 = quantile(v, 0.025),
      rho_q975 = quantile(v, 0.975),
      rho_q005 = quantile(v, 0.005),
      rho_q995 = quantile(v, 0.995),
      n_boot_ok = length(v)
    )
  })

  ci_df_full <- bind_rows(ci_tbl) %>%
    mutate(ASV_short = gsub("_sq.*$", "", ASV)) %>%
    left_join(asv_pos_full %>% select(ASV, Spearman_rho, p_value, p_adj), by = "ASV") %>%
    arrange(desc(rho_median))

  write.table(ci_df_full, file.path(out_dir_full, "full_asv_positive_spearman_bootstrap_CI.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)

  top_plot_n <- min(30, sum(is.finite(ci_df_full$rho_median)))
  if (top_plot_n > 0) {
    plot_df <- ci_df_full %>%
      filter(is.finite(rho_median)) %>%
      slice_head(n = top_plot_n) %>%
      mutate(
        Label_str = make.unique(as.character(ASV)),
        Label = factor(Label_str, levels = rev(Label_str)),
        Sig = p_adj < 0.05
      )

    gp_ci_95 <- ggplot(plot_df, aes(x = Label, y = rho_median)) +
      geom_point(aes(shape = Sig, fill = Sig), alpha = 0.9, color = "black", size = 3) +
      scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 21)) +
      scale_fill_manual(values = c(`TRUE` = "steelblue", `FALSE` = "white")) +
      geom_errorbar(aes(ymin = rho_q025, ymax = rho_q975), width = 0.2, alpha = 0.7) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
      coord_flip() +
      theme_clean() +
      labs(
        x = "Taxon (ASV ID)",
        y = "Spearman rho (bootstrap median +/- 95% CI)",
        title = NULL,
        subtitle = NULL
      )

  gp_ci_99 <- ggplot(plot_df, aes(x = Label, y = rho_median)) +
      geom_point(aes(shape = Sig, fill = Sig), alpha = 0.9, color = "black", size = 3) +
      scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 21)) +
      scale_fill_manual(values = c(`TRUE` = "steelblue", `FALSE` = "white")) +
      geom_errorbar(aes(ymin = rho_q005, ymax = rho_q995), width = 0.2, alpha = 0.7) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
      coord_flip() +
      theme_clean() +
      labs(
        x = "Taxon (ASV ID)",
        y = "Spearman rho (bootstrap median +/- 99% CI)",
        title = NULL,
        subtitle = NULL
      )

    save_plot_triplet(file.path(out_dir_full, "full_asv_positive_bootstrap_CI_top30"), gp_ci_95, width = 12, height = 10)
    save_plot_triplet(file.path(out_dir_full, "full_asv_positive_bootstrap_CI_top30_99CI"), gp_ci_99, width = 12, height = 10)
  }

  cat(sprintf("Bootstrap CI complete (full set). Wrote: %s\n",
              file.path(out_dir_full, "full_asv_positive_spearman_bootstrap_CI.tsv")))
} else {
  cat("No positive full ASVs; skipping full-set bootstrap CI.\n")
}

# ------------------------- Summary plots for candidates and full (sig positive) -------------------------
rate_cols <- setdiff(colnames(rate_meta), c("Sample_Num"))

run_branch <- function(X, prefix, outdir, tax_map = NULL) {
  pos_all <- list()
  for (rc in rate_cols) {
    y <- meta_filt[[rc]]
    idx <- is.finite(y)
    if (sum(idx) < 3) {
      message("[", prefix, "] Skipping ", rc, " (insufficient non-NA samples).")
      next
    }
    y_sub <- y[idx]
    X_sub <- X[idx, , drop = FALSE]
    res <- run_spearman_perm(y_sub, X_sub, paste0(prefix, "_", rc), outdir, tax_map)
    if (nrow(res$pos) > 0) {
      pos_all[[rc]] <- res$pos %>% mutate(Rate = rc)
    }
  }
  if (length(pos_all) == 0) return(invisible(NULL))
  pos_df <- bind_rows(pos_all)
  pos_sig <- pos_df %>% filter(p_adj < 0.05)
  if (nrow(pos_sig) == 0) return(invisible(NULL))

  count_plot <- pos_sig %>%
    count(Rate) %>%
    ggplot(aes(x = reorder(Rate, -n), y = n)) +
    geom_col(fill = "steelblue") +
    theme_minimal(base_size = 26, base_family = plot_family) +
    theme(text = element_text(family = plot_family),
          axis.text = element_text(size = plot_text_size, color = "black", family = plot_family),
          axis.title = element_text(size = plot_title_size, face = "bold", family = plot_family),
          plot.title = element_blank()) +
    labs(title = NULL,
         x = "Rate metric", y = "Count (FDR<0.05)") +
    coord_flip()

  top_base <- pos_sig %>%
    group_by(Rate) %>%
    slice_max(order_by = Spearman_rho, n = 20, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(Label_str = make.unique(as.character(ASV)),
           Label = factor(Label_str, levels = rev(Label_str)))

  top_plot <- ggplot(top_base, aes(x = Label, y = Spearman_rho)) +
    geom_point(alpha = 0.8, color = "steelblue") +
    coord_flip() +
    facet_wrap(~Rate, scales = "free_y", ncol = 1) +
    theme_minimal(base_size = 26, base_family = plot_family) +
    theme(text = element_text(family = plot_family),
          axis.text = element_text(size = plot_text_size, color = "black", family = plot_family),
          axis.title = element_text(size = plot_title_size, face = "bold", family = plot_family),
          strip.text = element_text(size = plot_text_size, face = "bold", family = plot_family),
          plot.title = element_blank()) +
    labs(title = NULL,
         x = "ASV", y = "Spearman rho")

  save_plot_triplet(file.path(outdir, paste0(prefix, "_sigpos_counts")), count_plot, width = 8, height = 6)
  save_plot_triplet(file.path(outdir, paste0(prefix, "_sigpos_top20")), top_plot, width = 10, height = 12)
}

run_branch(OTU.clr.filt, "candidates", out_dir_candidates)
run_branch(OTU.clr.full, "full", out_dir_full)

# ------------------------- Rank-level correlations (candidates + full) -------------------------
make_clr_for_rank <- function(ps_obj, rank_name, samples_use) {
  rn <- rank_names(ps_obj)
  idx <- match(tolower(rank_name), tolower(rn))
  if (is.na(idx)) return(NULL)
  rank_use <- rn[idx]
  ps_rank <- tax_glom(ps_obj, taxrank = rank_use, NArm = TRUE)
  mat <- as(otu_table(ps_rank), "matrix")
  if (taxa_are_rows(ps_rank)) mat <- t(mat)
  mat <- mat[samples_use, , drop = FALSE]
  mat[is.na(mat)] <- 0
  nz <- mat[mat > 0]
  pc <- if (length(nz)) min(nz) / 2 else 0.5
  clr <- as.data.frame(t(apply(mat + pc, 1, function(x) log(x / exp(mean(log(x)))))))
  tax_tab <- as.data.frame(tax_table(ps_rank))
  tax_tab$Taxon_ID <- rownames(tax_tab)
  tax_map <- tax_tab %>%
    mutate(
      Rank = rank_use,
      Rank_Name = .data[[rank_use]]
    )
  list(clr = clr, rank = rank_use, tax_map = tax_map)
}

ranks_wanted <- c("Phylum","Class","Order","Family","Genus")
samples_use <- rownames(OTU.abund)

ps_candidate <- prune_taxa(colnames(OTU.clr.filt), ps_filtered)
ps_full <- ps_filtered

for (rk in ranks_wanted) {
  cand_res <- make_clr_for_rank(ps_candidate, rk, samples_use)
  full_res <- make_clr_for_rank(ps_full, rk, samples_use)
  if (!is.null(cand_res)) {
    prefix <- paste0("candidates_", tolower(rk))
    run_branch(cand_res$clr, prefix, out_dir_candidates, tax_map = cand_res$tax_map)
  }
  if (!is.null(full_res)) {
    prefix <- paste0("full_", tolower(rk))
    run_branch(full_res$clr, prefix, out_dir_full, tax_map = full_res$tax_map)
  }
}

# ------------------------- High-rate (Acet_Deg) responders: high-vs-other (Wilcoxon + BH) -------------------------
plot_highrate_topdelta <- function(res_tbl, prefix, outdir, tag) {
  top_n <- min(20, nrow(res_tbl))
  if (top_n == 0) return(invisible(NULL))
  top_plot <- res_tbl %>%
    slice_max(order_by = delta, n = top_n, with_ties = FALSE) %>%
    mutate(
      Sig = p_adj < 0.05,
      Label = factor(Taxon, levels = rev(Taxon))
    )

  gp <- ggplot(top_plot, aes(x = Label, y = delta, fill = Sig)) +
    geom_point(shape = 21, size = 3.2, color = "black") +
    coord_flip() +
    scale_fill_manual(values = c(`FALSE` = "white", `TRUE` = "steelblue"),
                      name = "FDR<0.05") +
    theme_minimal(base_size = 26, base_family = plot_family) +
    theme(panel.grid.major.y = element_blank(),
          panel.grid.minor = element_blank(),
          text = element_text(family = plot_family),
          axis.text = element_text(size = plot_text_size, color = "black", family = plot_family),
          axis.title = element_text(size = plot_title_size, face = "bold", family = plot_family),
          legend.text = element_text(size = plot_text_size, family = plot_family),
          legend.title = element_text(size = plot_title_size, face = "bold", family = plot_family),
          plot.title = element_blank()) +
    labs(title = NULL,
         x = "Taxon",
         y = "Mean CLR(high) - Mean CLR(other)")

  save_plot_triplet(file.path(outdir, paste0(prefix, "_", tag, "_topdelta")), gp, width = 9, height = 10)
}

run_high_rate <- function(X, meta_tbl, rate_col = "Acet_Deg", prefix, outdir,
                          mode = c("z", "split", "top25"), z_cut = 1.5) {
  mode <- match.arg(mode)
  y <- meta_tbl[[rate_col]]
  ok <- is.finite(y)
  X <- X[ok, , drop = FALSE]
  y <- y[ok]
  if (nrow(X) < 4) return(invisible(NULL))

  if (mode == "z") {
    y_z <- scale(y)
    high <- as.numeric(y_z) >= z_cut
    tag <- "highrate_z"
  } else if (mode == "split") {
    ord <- order(y, decreasing = TRUE)
    n <- length(y)
    top_n <- floor(n / 2)
    high <- rep(FALSE, n)
    if (top_n >= 1) high[ord[seq_len(top_n)]] <- TRUE
    tag <- "highrate_split"
  } else {
    ord <- order(y, decreasing = TRUE)
    n <- length(y)
    top_n <- max(1, floor(n * 0.25))
    high <- rep(FALSE, n)
    high[ord[seq_len(top_n)]] <- TRUE
    tag <- "highrate_top25"
  }

  if (sum(high) < 2 || sum(!high) < 2) {
    message("[high] Skipping ", prefix, " (insufficient high/other samples) for mode ", mode)
    return(invisible(NULL))
  }

  res_tbl <- lapply(seq_len(ncol(X)), function(i) {
    xi <- X[, i]
    w <- wilcox.test(xi ~ high, exact = FALSE)
    data.frame(
      Taxon = colnames(X)[i],
      n_high = sum(high),
      n_other = sum(!high),
      mean_high = mean(xi[high], na.rm = TRUE),
      mean_other = mean(xi[!high], na.rm = TRUE),
      delta = mean(xi[high], na.rm = TRUE) - mean(xi[!high], na.rm = TRUE),
      p_value = w$p.value
    )
  }) %>% bind_rows() %>%
    mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
    arrange(p_adj, desc(delta))

  sig_tbl <- res_tbl %>% filter(p_adj < 0.05)

  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  write.table(res_tbl, file.path(outdir, paste0(prefix, "_", tag, "_all.tsv")),
              sep = "\t", row.names = FALSE, quote = FALSE)
  if (nrow(sig_tbl) > 0) {
    write.table(sig_tbl, file.path(outdir, paste0(prefix, "_", tag, "_sig.tsv")),
                sep = "\t", row.names = FALSE, quote = FALSE)
  }

  plot_highrate_topdelta(res_tbl, prefix, outdir, tag)
}

run_high_rate(OTU.clr.filt, meta_filt, rate_col = "Acet_Deg",
              prefix = "candidates", outdir = out_dir_candidates, mode = "z", z_cut = 1.5)
run_high_rate(OTU.clr.full, meta_filt, rate_col = "Acet_Deg",
              prefix = "full", outdir = out_dir_full, mode = "z", z_cut = 1.5)

run_high_rate(OTU.clr.filt, meta_filt, rate_col = "Acet_Deg",
              prefix = "candidates", outdir = out_dir_candidates, mode = "split", z_cut = 1.5)
run_high_rate(OTU.clr.full, meta_filt, rate_col = "Acet_Deg",
              prefix = "full", outdir = out_dir_full, mode = "split", z_cut = 1.5)

run_high_rate(OTU.clr.filt, meta_filt, rate_col = "Acet_Deg",
              prefix = "candidates", outdir = out_dir_candidates, mode = "top25", z_cut = 1.5)
run_high_rate(OTU.clr.full, meta_filt, rate_col = "Acet_Deg",
              prefix = "full", outdir = out_dir_full, mode = "top25", z_cut = 1.5)

# ------------------------- FULL ANALYSIS (all abundance-filtered ASVs vs all rate metrics) -------------------------
rate_cols <- setdiff(colnames(rate_meta), "Sample_Num")
for (rc in rate_cols) {
  y <- meta_filt[[rc]]
  idx <- is.finite(y)
  if (sum(idx) < 3) {
    message("[full] Skipping ", rc, " (insufficient non-NA samples).")
    next
  }
  y_sub <- y[idx]
  X_sub <- OTU.clr.full[idx, , drop = FALSE]
  res_full <- run_spearman_perm(y_sub, X_sub, paste0("full_", rc), out_dir_full, full_tax_map)
  cat(sprintf("[full] %s: n=%d samples, %d ASVs\n", rc, length(y_sub), ncol(X_sub)))
}
