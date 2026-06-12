# /home/ryan/Projects/Koonkie/Clark/R-code/results/correlations_clr_corr.R
suppressPackageStartupMessages({
  library(ggplot2)
  library(reshape2)
  library(phyloseq)
  library(dplyr)
  library(RColorBrewer)
  library(tidyr)
  library(speedyseq)
  library(splines)
})

setwd("/home/ryan/Projects/PI/Clark/R-code/results/")

# ---------------------------
# Load & normalize taxonomy
# ---------------------------
load("../phyloseq.RData")

# Drop 'species' if it exists and is all NA (do this ONCE at the source)
tax <- tax_table(client_ps)
cn  <- tolower(colnames(tax))
if ("species" %in% cn) {
  i <- which(cn == "species")
  if (all(is.na(tax[, i]))) {
    tax <- tax[, -i, drop = FALSE]
    tax_table(client_ps) <- tax
    cat("Removed 'species' from client_ps (all NA)\n")
  }
}

# ---- prune samples on phyloseq before making comm/meta ----
drop_ids <- c("WA5971","WA5972","WA5973","WA5974","WA5975","WA5976","WA5977","WA5978","WA5979","WA5980","WA5981","WA5982","WA5983","WA5984","WA5985")
ps_counts <- prune_samples(!(sample_names(client_ps) %in% drop_ids), client_ps)

# relative-abundance view only for filtering thresholds
ps_rel <- transform_sample_counts(ps_counts, function(x) {
  s <- sum(x); if (s == 0) x else x / s
})

# match incubation thresholds (0.0005 in >=3 samples OR max >= 0.005)
ps_filtered_rel <- filter_taxa(
  ps_rel,
  function(x) { sum(x > 0.0005) >= 3 | max(x) >= 0.005 },
  prune = TRUE
)

filtered_asvs <- taxa_names(ps_filtered_rel)
ps_final <- prune_taxa(filtered_asvs, ps_counts)

cat("Final dataset (no rarefaction):", ntaxa(ps_final), "ASVs,", nsamples(ps_final), "samples\n")

# Ranks (species has been dropped upstream if all NA)
actual_ranks <- rank_names(ps_final)
cat("Available taxonomic ranks:", paste(actual_ranks, collapse = ", "), "\n")
tax_ranks <- c(actual_ranks, "ASV")

# ---------------------------
# Read incubation results (CLR-based tables)
# ---------------------------
cat("\n=== Reading incubation results ===\n")
incubation_taxa <- list()
for (rank in tax_ranks) {
  incub_file <- file.path("incubations", paste0(rank, "_fold_changes.tsv"))
  if (file.exists(incub_file)) {
    incub_data <- read.table(incub_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
    # expecting columns: taxon, WT, T1, T2, T3, log2FC_T*, Max_abs_log2FC, Significant
    sig_taxa <- incub_data %>% filter(Significant == TRUE) %>% pull(taxon)
    incubation_taxa[[rank]] <- sig_taxa
    cat(sprintf("  %s: %d taxa with >2-fold postive change (log2FC > 1) in incubations\n", rank, length(sig_taxa)))
  } else {
    cat(sprintf("  %s: No incubation results found\n", rank))
    incubation_taxa[[rank]] <- character(0)
  }
}

# ---------------------------
# Metadata (no rarefaction)
# ---------------------------
rate_meta <- read.table("../rate_metadata.tsv", header = TRUE, sep = "\t", quote = "", stringsAsFactors = FALSE)
meta <- as.data.frame(as.matrix(sample_data(ps_final)))
meta$sample.names <- rownames(meta)
meta[is.na(meta)] <- "NM"
meta$Tide_Flow <- gsub(" ","", meta$Tide_Flow)
meta$Tide_Flow <- gsub("fllo5d","flood", meta$Tide_Flow)
meta$Season <- ifelse(grepl("-12-|-01-|-02-", meta$Date), "Winter", "NA")
meta$Season <- ifelse(grepl("-03-|-04-|-05-", meta$Date), "Spring", as.character(meta$Season))
meta$Season <- ifelse(grepl("-06-|-07-|-08-", meta$Date), "Summer", as.character(meta$Season))
meta$Season <- ifelse(grepl("-09-|-10-|-11-", meta$Date), "Fall", as.character(meta$Season))
meta$Sample_Num <- gsub("x","", meta$Sample_Num)
meta$Sample_Num <- as.integer(meta$Sample_Num)

meta_extended <- merge(meta, rate_meta, by = "Sample_Num")
meta_extended <- meta_extended[!is.na(meta_extended$Acet_Deg), ]
meta_extended <- meta_extended[!grepl("t", meta_extended$Site), ]

if ("Type" %in% colnames(meta_extended)) {
  n_before <- nrow(meta_extended)
  meta_extended <- meta_extended[meta_extended$Type != "experimental", ]
  n_after <- nrow(meta_extended)
  cat(sprintf("Removed %d experimental samples\nRemaining samples: %d\n", n_before - n_after, n_after))
}

# ---------------------------
# Helpers for naming & CLR
# ---------------------------
# rank order (specific -> broad), intersect with what's present
rank_priority <- c("species","genus","family","order","class","phylum","kingdom","domain")
present_ranks <- tolower(colnames(as.data.frame(tax_table(ps_final))))
rank_chain <- rank_priority[rank_priority %in% present_ranks]

col_map_for <- function(tt) setNames(colnames(tt), tolower(colnames(tt)))

nearest_parent_label <- function(row_vals, below_rank, rank_chain, col_map) {
  idx_focal <- match(below_rank, rank_chain)
  if (is.na(idx_focal) || idx_focal == length(rank_chain)) return("root")
  for (j in seq(idx_focal + 1, length(rank_chain))) {
    rj <- rank_chain[j]
    v  <- row_vals[[col_map[[rj]]]]
    if (!is.na(v) && !grepl("^unclassified$", v, ignore.case = TRUE)) {
      return(paste0(rj, ":", v))
    }
  }
  "root"
}

# CLR on samples x features matrix
clr_transform_otu <- function(otu_mat) {
  nz <- otu_mat[otu_mat > 0]
  pseudocount <- if (length(nz)) min(nz) / 10 else 0.1
  otu_pc <- otu_mat + pseudocount
  gm <- exp(rowMeans(log(otu_pc)))
  clr <- log(otu_pc / gm)
  attr(clr, "pseudocount") <- pseudocount
  clr
}

# ---- NEW: analysis options ----
adjust_covariates <- TRUE
control_formula  <- ~ Season

# ---- NEW: partial Spearman via rank-residuals ----
# Returns rho and p for x ⟂ y | covars using rank-based residualization.
partial_spearman <- function(x, y, cov_df) {
  # rank-transform x,y for Spearman equivalence
  rx <- rank(x, ties.method = "average")
  ry <- rank(y, ties.method = "average")

  # Fit linear models of ranks on covariates (handles factors automatically)
  # Use model.matrix to cope with missing levels gracefully
  mm <- model.matrix(~ 0 + ., data = cov_df)  # no intercept to keep design explicit
  # Guard: if intercept-only (shouldn't happen here), fallback to simple Spearman
  if (ncol(mm) == 0) {
    ct <- suppressWarnings(cor.test(rx, ry, method = "spearman", exact = FALSE))
    return(list(rho = unname(ct$estimate), p = ct$p.value))
  }

  # Residualize
  rx_res <- rx - mm %*% lm.fit(mm, rx)$coefficients
  ry_res <- ry - mm %*% lm.fit(mm, ry)$coefficients

  ct <- suppressWarnings(cor.test(as.numeric(rx_res), as.numeric(ry_res),
                                  method = "pearson"))  # Pearson on residuals = partial Spearman
  list(rho = unname(ct$estimate), p = ct$p.value)
}

# ---------------------------
# Main analysis per rank
# ---------------------------
run_correlation_analysis <- function(ps_obj, rank_name, meta_data, output_dir, incub_taxa) {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  cat(sprintf("\n=== Processing %s ===\n", rank_name))

  # -------- Aggregate (COUNTS) or ASV with parent-aware unclassified labels --------
  tax_df <- as.data.frame(tax_table(ps_obj))
  col_map <- col_map_for(tax_df)

  if (rank_name == "ASV") {
    ps_rank <- ps_obj

    # ASV names: if deepest specific rank is classified => "<value>-ASVID"
    # else "unclassified_<rank>:<parent>-ASVID"
    orig_ids <- taxa_names(ps_rank)                 # e.g., "sq113;size=12345;"
    clean_ids <- vapply(orig_ids, function(x) strsplit(x, ";")[[1]][1], character(1))

    build_asv_label <- function(row_vals) {
      # find deepest classified (walk specific->broad)
      deepest_rank <- NA_character_
      deepest_val  <- NA_character_
      for (r in rank_chain) {
        v <- row_vals[[col_map[[r]]]]
        if (!is.na(v) && !grepl("^unclassified$", v, ignore.case = TRUE)) {
          deepest_rank <- r
          deepest_val  <- v
          break
        }
      }
      if (is.na(deepest_rank)) return("unclassified_root:root")
      idx <- match(deepest_rank, rank_chain)
      if (!is.na(idx) && idx > 1) {
        # there exists a more-specific rank above that was unclassified
        more_specific <- rank_chain[idx - 1]
        return(paste0("unclassified_", more_specific, ":", deepest_val))
      }
      return(deepest_val)
    }

    base_labels <- apply(tax_df, 1, build_asv_label)
    asv_names <- paste0(base_labels, "-", clean_ids)  # append ASV ID
    taxa_names(ps_rank) <- asv_names

  } else {
    # rank aggregation using SAFE labels: unclassified_<parentRank:parentVal>
    rank_lower <- tolower(rank_name)
    if (!rank_lower %in% colnames(tax_df)) {
      cat(sprintf("  Rank %s not found in tax_table, skipping...\n", rank_name))
      return(NULL)
    }

    n_classified <- sum(!is.na(tax_df[[rank_lower]]))
    pct_classified <- (n_classified / nrow(tax_df)) * 100
    cat(sprintf("  %.1f%% classified at %s\n", pct_classified, rank_name))
    if (pct_classified < 20) {
      cat(sprintf("  Too few taxa classified at %s level, skipping...\n", rank_name))
      return(NULL)
    }

    safe_rank <- mapply(function(i, val) {
      v <- tax_df[i, col_map[[rank_lower]]]
      v <- as.character(v)
      if (!is.na(v) && !grepl("^unclassified$", v, ignore.case = TRUE)) {
        return(v)
      } else {
        parent_desc <- nearest_parent_label(as.list(tax_df[i, , drop = FALSE]), rank_lower, rank_chain, col_map)
        return(paste0("unclassified_", parent_desc))
      }
    }, i = seq_len(nrow(tax_df)), val = tax_df[[col_map[[rank_lower]]]])

    tax_tmp <- tax_table(ps_obj)
    tax_tmp[, col_map[[rank_lower]]] <- safe_rank
    ps_tmp <- phyloseq(otu_table(ps_obj), sample_data(ps_obj), tax_tmp)

    ps_rank <- speedyseq::tax_glom(ps_tmp, taxrank = rank_lower, NArm = FALSE)

    tt <- as.data.frame(tax_table(ps_rank))
    rank_idx <- which(tolower(colnames(tt)) == rank_lower)
    rank_vals <- if (length(rank_idx) == 1) as.character(tt[[rank_idx]]) else NA
    rank_vals[is.na(rank_vals)] <- "unclassified_root"
    taxa_names(ps_rank) <- make.unique(rank_vals, sep = "_")
  }

  # ---------------------------
  # Build counts -> CLR, align with metadata
  # ---------------------------
  comm <- as.data.frame(t(as(object = phyloseq::otu_table(ps_rank), Class = "matrix")))

  OTU.abund <- comm[rownames(comm) %in% meta_data$SampleID, , drop = FALSE]
  if (nrow(OTU.abund) == 0) {
    cat("  No overlapping samples; skipping.\n"); return(NULL)
  }
  sample_order <- rownames(OTU.abund)
  meta_filtered <- meta_data[match(sample_order, meta_data$SampleID), ]
  meta_filtered$Date_num <- as.numeric(as.Date(meta_filtered$Date))
  meta_filtered$Site     <- factor(meta_filtered$Site)
  meta_filtered$Season   <- factor(meta_filtered$Season)
  meta_filtered$Tide_Flow<- factor(meta_filtered$Tide_Flow)

  cat("  Applying CLR transformation...\n")
  clr_mat <- clr_transform_otu(as.matrix(OTU.abund))
  pseudo <- attr(clr_mat, "pseudocount")
  cat("  CLR pseudocount:", pseudo, "\n")

  OTU.abund_clr <- as.data.frame(clr_mat)

  # ====================================================================
  # Spearman correlations (CLR) — optionally covariate-adjusted
  # ====================================================================
  cat("  Running ", if (adjust_covariates) "partial " else "", "Spearman correlations...\n", sep = "")

  results_list <- lapply(seq_len(ncol(OTU.abund_clr)), function(i) {
    taxon_name <- colnames(OTU.abund_clr)[i]
    mean_abund <- mean(OTU.abund[, i])
    mean_clr   <- mean(OTU.abund_clr[, i])

    x <- OTU.abund_clr[, i]
    y <- meta_filtered$Acet_Deg

    # Skip degenerate cases
    if (sd(x) == 0 || sd(y) == 0 || anyNA(x) || anyNA(y)) {
      return(data.frame(
        Taxon = taxon_name, Spearman_rho = NA, p_value = NA,
        Mean_Abundance = mean_abund, Mean_CLR = mean_clr, stringsAsFactors = FALSE
      ))
    }

    if (adjust_covariates) {
      # Build covariate design for current samples (matching rows)
      cov_df <- model.frame(control_formula, data = meta_filtered, na.action = na.exclude)
      if (nrow(cov_df) != length(x)) {
        return(data.frame(
          Taxon = taxon_name, Spearman_rho = NA, p_value = NA,
          Mean_Abundance = mean_abund, Mean_CLR = mean_clr, stringsAsFactors = FALSE
        ))
      }
      ps <- partial_spearman(x, y, cov_df)
      rho <- ps$rho; p <- ps$p
    } else {
      ct  <- tryCatch(cor.test(x, y, method = "spearman", exact = FALSE), error = function(e) NULL)
      if (is.null(ct)) {
        rho <- NA; p <- NA
      } else {
        rho <- unname(ct$estimate); p <- ct$p.value
      }
    }

    data.frame(
      Taxon = taxon_name, Spearman_rho = rho, p_value = p,
      Mean_Abundance = mean_abund, Mean_CLR = mean_clr, stringsAsFactors = FALSE
    )
  })

  results_df <- do.call(rbind, results_list)
  results_df$p_adj <- p.adjust(results_df$p_value, method = "fdr")
  results_df$neg_log10_p <- -log10(results_df$p_value)
  results_df <- results_df[order(results_df$p_value), ]

  write.table(results_df, file.path(output_dir, "spearman_clr_all.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)

  results_positive <- results_df %>% filter(!is.na(Spearman_rho), Spearman_rho > 0)

  write.table(results_positive, file.path(output_dir, "spearman_clr_positive.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)

  n_sig_pos <- sum(results_positive$p_adj < 0.05, na.rm = TRUE)
  n_total_pos <- nrow(results_positive)
  cat(sprintf("  Found %d taxa with positive correlations\n", n_total_pos))
  cat(sprintf("  Found %d significant positive correlations (FDR < 0.05)\n", n_sig_pos))

  if (n_total_pos == 0) {
    cat("  No positive correlations found.\n")
    return(results_positive)
  }

  # ---------------------------
  # Visualizations — SET 1 (Sig)
  # ---------------------------
  volcano_data <- results_positive %>%
    mutate(Significance = ifelse(p_adj < 0.05, "Positive (FDR < 0.05)", "Not Significant"))

  top_labeled <- volcano_data %>%
    filter(p_adj < 0.05) %>%
    arrange(p_value) %>%
    head(10) %>%
    mutate(Taxon_short = gsub("__.*", "", Taxon))

  volcano_plot <- ggplot(volcano_data, aes(x = Spearman_rho, y = neg_log10_p, color = Significance)) +
    geom_point(alpha = 0.6, size = 2) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray40") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
    scale_color_manual(values = c("Positive (FDR < 0.05)" = "darkred", "Not Significant" = "gray70")) +
    theme_minimal() +
    labs(x = "Spearman's rho (CLR)",
         y = "-log10(p-value)",
         title = paste(rank_name, "- Positive Correlations (CLR + Spearman)"),
         subtitle = paste(n_sig_pos, "significant (FDR < 0.05)"))
  ggsave(file.path(output_dir, "volcano_plot.pdf"), volcano_plot, width = 10, height = 8)

  # Prepare CLR plot data (use CLR values in plots)
  plot_data <- OTU.abund_clr
  plot_data$SampleID <- rownames(plot_data)
  plot_data <- merge(plot_data, meta_filtered, by = "SampleID")

  sig_results <- results_positive %>% filter(p_adj < 0.05)

  if (nrow(sig_results) > 0) {
    n_top <- min(20, nrow(sig_results))
    top_taxa <- sig_results %>% arrange(desc(Spearman_rho)) %>% head(n_top)

    # Dynamic sizing with caps
    n_taxa <- nrow(top_taxa)
    n_cols <- 5
    n_rows <- ceiling(n_taxa / n_cols)

    # Cap height at 45 inches, widen layout to 16
    fig_height <- min(45, max(8, n_rows * 2.5))
    fig_width  <- 16

    # Faceted by site (CLR)
    plot_data_long <- plot_data %>%
      select(Date, Site, Acet_Deg, all_of(top_taxa$Taxon)) %>%
      pivot_longer(cols = all_of(top_taxa$Taxon), names_to = "Taxon", values_to = "CLR") %>%
      left_join(top_taxa %>% select(Taxon, Spearman_rho, p_adj), by = "Taxon") %>%
      mutate(
        Taxon_label = paste0(
          gsub("__.*", "", Taxon),
          "\nrho=", round(Spearman_rho, 3),
          ", p=", format(p_adj, digits=2, scientific=TRUE),
          ifelse(p_adj < 0.05, " *", "")
        )
      )

    unique_sites <- unique(plot_data_long$Site)
    for (site in unique_sites) {
      plot_data_site <- plot_data_long %>% filter(Site == site)
      plot_data_scaled <- plot_data_site %>%
        group_by(Taxon) %>%
        mutate(CLR_scaled = (CLR - min(CLR)) / (max(CLR) - min(CLR)),
               Acet_Deg_scaled = (Acet_Deg - min(Acet_Deg)) / (max(Acet_Deg) - min(Acet_Deg))) %>%
        pivot_longer(cols = c(CLR_scaled, Acet_Deg_scaled),
                     names_to = "Measure", values_to = "Value") %>%
        mutate(Measure = ifelse(Measure == "Acet_Deg_scaled", "Acetate Degradation", "Taxon CLR"))

      faceted_plot <- ggplot(plot_data_scaled, aes(x = as.Date(Date), y = Value, color = Measure, fill = Measure)) +
        geom_point(size = 2.5, alpha = 0.7) +
        geom_smooth(method = "loess", se = TRUE, alpha = 0.15, linewidth = 1) +
        facet_wrap(~Taxon_label, scales = "free_y", ncol = n_cols) +
        scale_color_manual(values = c("Acetate Degradation" = "darkblue", "Taxon CLR" = "darkred")) +
        scale_fill_manual(values = c("Acetate Degradation" = "darkblue", "Taxon CLR" = "darkred")) +
        theme_minimal() +
        theme(legend.position = "bottom",
              axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
              strip.text = element_text(size = 7)) +
        labs(x = "Date", y = "Scaled Value (0-1)",
             title = paste(rank_name, "- Site", site, "- Sig Correlations"),
             subtitle = "CLR + Spearman | Points with LOESS trends | * = sig correlation")

      ggsave(file.path(output_dir, paste0("faceted_site_", site, "_sig_corr.pdf")),
             faceted_plot, width = fig_width, height = fig_height)
    }

    # Combined all sites (CLR)
    plot_data_scaled_all <- plot_data_long %>%
      group_by(Taxon) %>%
      mutate(CLR_scaled = (CLR - min(CLR)) / (max(CLR) - min(CLR)),
             Acet_Deg_scaled = (Acet_Deg - min(Acet_Deg)) / (max(Acet_Deg) - min(Acet_Deg))) %>%
      pivot_longer(cols = c(CLR_scaled, Acet_Deg_scaled),
                   names_to = "Measure", values_to = "Value") %>%
      mutate(Measure = ifelse(Measure == "Acet_Deg_scaled", "Acetate Degradation", "Taxon CLR"))

    faceted_plot_all <- ggplot(plot_data_scaled_all, aes(x = as.Date(Date), y = Value, color = Measure, fill = Measure)) +
      geom_point(aes(shape = Site), size = 2.5, alpha = 0.7) +
      geom_smooth(method = "loess", se = TRUE, alpha = 0.15, linewidth = 1) +
      facet_wrap(~Taxon_label, scales = "free_y", ncol = n_cols) +
      scale_color_manual(values = c("Acetate Degradation" = "darkblue", "Taxon CLR" = "darkred")) +
      scale_fill_manual(values = c("Acetate Degradation" = "darkblue", "Taxon CLR" = "darkred")) +
      scale_shape_manual(values = c(21, 22, 23)) +
      theme_minimal() +
      theme(legend.position = "bottom",
            axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
            strip.text = element_text(size = 7)) +
      labs(x = "Date", y = "Scaled Value (0-1)",
           title = paste(rank_name, "- All Sites - Sig Correlations"),
           subtitle = "CLR + Spearman | Points with LOESS trends | * = sig correlation")

    ggsave(file.path(output_dir, "faceted_all_sites_sig_corr.pdf"),
           faceted_plot_all, width = fig_width, height = fig_height)

    # Dot plot
    top_taxa_plot <- top_taxa %>% mutate(is_sig = p_adj < 0.05)
    corr_dotplot <- ggplot(top_taxa_plot, aes(x = reorder(gsub("__.*", "", Taxon), Spearman_rho), y = Spearman_rho)) +
      geom_point(aes(size = -log10(p_adj), color = is_sig), alpha = 0.7) +
      scale_color_manual(values = c("TRUE" = "darkred", "FALSE" = "gray50"),
                         labels = c("Not sig", "Sig (FDR<0.05)"),
                         name = "Correlation") +
      scale_size_continuous(name = "-log10(p-adj)") +
      coord_flip() +
      theme_minimal() +
      theme(axis.text.y = element_text(size = max(6, 10 - n_taxa/10))) +
      labs(x = rank_name, y = "Spearman's rho (CLR)",
           title = paste(rank_name, "- Top", n_taxa, "Positive Correlations"),
           subtitle = "Sig Correlations | CLR + Spearman")

    ggsave(file.path(output_dir, "dotplot_sig_corr.pdf"),
           corr_dotplot, width = 8, height = max(6, n_taxa * 0.25))

    # Heatmap (CLR)
    heatmap_data <- plot_data %>%
      select(Date, Site, all_of(top_taxa$Taxon)) %>%
      pivot_longer(cols = all_of(top_taxa$Taxon), names_to = "Taxon", values_to = "CLR") %>%
      left_join(top_taxa %>% select(Taxon, Spearman_rho, p_adj), by = "Taxon") %>%
      mutate(
        Taxon_short = gsub("__.*", "", Taxon),
        Taxon_display = ifelse(p_adj < 0.05, paste0(Taxon_short, " *"), Taxon_short),
        Sample_label = paste(Date, Site, sep = "_")
      )
    heatmap_data$Sample_label <- factor(heatmap_data$Sample_label,
                                        levels = unique(heatmap_data$Sample_label[order(heatmap_data$Date)]))
    heatmap_data$Taxon_display <- factor(heatmap_data$Taxon_display,
                                         levels = unique(heatmap_data$Taxon_display[order(heatmap_data$Spearman_rho)]))

    heatmap_plot <- ggplot(heatmap_data, aes(x = Sample_label, y = Taxon_display, fill = CLR)) +
      geom_tile() +
      scale_fill_gradient2(low = "gray50", mid = "white", high = "darkred",
                           midpoint = median(heatmap_data$CLR), name = "CLR") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
            axis.text.y = element_text(size = max(6, 10 - n_taxa/10))) +
      labs(x = "Sample (Date_Site)", y = rank_name,
           title = paste(rank_name, "- CLR Heatmap - Sig Correlations"),
           subtitle = "* = significant correlation (FDR < 0.05)")
    ggsave(file.path(output_dir, "heatmap_sig_corr.pdf"),
           heatmap_plot, width = 14, height = max(6, n_taxa * 0.3))
  }

  # ---------------------------
  # Visualizations — SET 2 (Incubation-sig taxa)
  # ---------------------------
  if (length(incub_taxa) > 0) {
    cat(sprintf("  Looking for %d incubation-significant taxa in correlation results\n", length(incub_taxa)))
    incub_sig_results <- results_positive %>% filter(Taxon %in% incub_taxa)
    cat(sprintf("    Found %d matching taxa\n", nrow(incub_sig_results)))

    if (nrow(incub_sig_results) > 0) {
      top_taxa <- incub_sig_results %>% arrange(desc(Spearman_rho))

      # Dynamic sizing with caps
      n_taxa <- nrow(top_taxa)
      n_cols <- 5
      n_rows <- ceiling(n_taxa / n_cols)

      # Cap height at 45 inches, widen layout to 16
      fig_height <- min(45, max(8, n_rows * 2.5))
      fig_width  <- 16

      plot_data_long <- plot_data %>%
        select(Date, Site, Acet_Deg, all_of(top_taxa$Taxon)) %>%
        pivot_longer(cols = all_of(top_taxa$Taxon), names_to = "Taxon", values_to = "CLR") %>%
        left_join(top_taxa %>% select(Taxon, Spearman_rho, p_adj), by = "Taxon") %>%
        mutate(
          Taxon_label = paste0(
            gsub("__.*", "", Taxon),
            "\nrho=", round(Spearman_rho, 3),
            ", p=", format(p_adj, digits=2, scientific=TRUE),
            ifelse(p_adj < 0.05, " *", "")
          )
        )

      plot_data_long <- plot_data_long %>% filter(Spearman_rho >= 0.2)

      unique_sites <- unique(plot_data_long$Site)
      for (site in unique_sites) {
        plot_data_site <- plot_data_long %>% filter(Site == site)
        plot_data_scaled <- plot_data_site %>%
          group_by(Taxon) %>%
          mutate(CLR_scaled = (CLR - min(CLR)) / (max(CLR) - min(CLR)),
                 Acet_Deg_scaled = (Acet_Deg - min(Acet_Deg)) / (max(Acet_Deg) - min(Acet_Deg))) %>%
          pivot_longer(cols = c(CLR_scaled, Acet_Deg_scaled),
                       names_to = "Measure", values_to = "Value") %>%
          mutate(Measure = ifelse(Measure == "Acet_Deg_scaled", "Acetate Degradation", "Taxon CLR"))

        faceted_plot <- ggplot(plot_data_scaled, aes(x = as.Date(Date), y = Value, color = Measure, fill = Measure)) +
          geom_point(size = 2.5, alpha = 0.7) +
          geom_smooth(method = "loess", se = TRUE, alpha = 0.15, linewidth = 1) +
          facet_wrap(~Taxon_label, scales = "free_y", ncol = n_cols) +
          scale_color_manual(values = c("Acetate Degradation" = "darkblue", "Taxon CLR" = "darkred")) +
          scale_fill_manual(values = c("Acetate Degradation" = "darkblue", "Taxon CLR" = "darkred")) +
          theme_minimal() +
          theme(legend.position = "bottom",
                axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
                strip.text = element_text(size = 7)) +
          labs(x = "Date", y = "Scaled Value (0-1)",
               title = paste(rank_name, "- Site", site, "- Incubation Sig"),
               subtitle = "CLR + Spearman | Points with LOESS trends | * = sig correlation")
        ggsave(file.path(output_dir, paste0("faceted_site_", site, "_incub_sig.pdf")),
               faceted_plot, width = fig_width, height = fig_height)
      }

      plot_data_scaled_all <- plot_data_long %>%
        group_by(Taxon) %>%
        mutate(CLR_scaled = (CLR - min(CLR)) / (max(CLR) - min(CLR)),
               Acet_Deg_scaled = (Acet_Deg - min(Acet_Deg)) / (max(Acet_Deg) - min(Acet_Deg))) %>%
        pivot_longer(cols = c(CLR_scaled, Acet_Deg_scaled),
                     names_to = "Measure", values_to = "Value") %>%
        mutate(Measure = ifelse(Measure == "Acet_Deg_scaled", "Acetate Degradation", "Taxon CLR"))

      faceted_plot_all <- ggplot(plot_data_scaled_all, aes(x = as.Date(Date), y = Value, color = Measure, fill = Measure)) +
        geom_point(aes(shape = Site), size = 2.5, alpha = 0.7) +
        geom_smooth(method = "loess", se = TRUE, alpha = 0.15, linewidth = 1) +
        facet_wrap(~Taxon_label, scales = "free_y", ncol = n_cols) +
        scale_color_manual(values = c("Acetate Degradation" = "darkblue", "Taxon CLR" = "darkred")) +
        scale_fill_manual(values = c("Acetate Degradation" = "darkblue", "Taxon CLR" = "darkred")) +
        scale_shape_manual(values = c(21, 22, 23)) +
        theme_minimal() +
        theme(legend.position = "bottom",
              axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
              strip.text = element_text(size = 7)) +
        labs(x = "Date", y = "Scaled Value (0-1)",
             title = paste(rank_name, "- All Sites - Incubation Sig"),
             subtitle = "CLR + Spearman")
      ggsave(file.path(output_dir, "faceted_all_sites_incub_sig.pdf"),
             faceted_plot_all, width = fig_width, height = fig_height)

      # Dot plot
      top_taxa_plot <- top_taxa %>% mutate(is_sig = p_adj < 0.05)
      corr_dotplot <- ggplot(top_taxa_plot, aes(x = reorder(gsub("__.*", "", Taxon), Spearman_rho), y = Spearman_rho)) +
        geom_point(aes(size = -log10(p_adj), color = is_sig), alpha = 0.7) +
        scale_color_manual(values = c("TRUE" = "darkred", "FALSE" = "gray50"),
                           labels = c("Not sig", "Sig (FDR<0.05)"),
                           name = "Correlation") +
        scale_size_continuous(name = "-log10(p-adj)") +
        coord_flip() +
        theme_minimal() +
        theme(axis.text.y = element_text(size = max(6, 10 - n_taxa/10))) +
        labs(x = rank_name, y = "Spearman's rho (CLR)",
             title = paste(rank_name, "- Incubation Significant Taxa"),
             subtitle = "CLR + Spearman")
      ggsave(file.path(output_dir, "dotplot_incub_sig.pdf"),
             corr_dotplot, width = 8, height = max(6, n_taxa * 0.25))

      # Heatmap (CLR)
      heatmap_data <- plot_data %>%
        select(Date, Site, all_of(top_taxa$Taxon)) %>%
        pivot_longer(cols = all_of(top_taxa$Taxon), names_to = "Taxon", values_to = "CLR") %>%
        left_join(top_taxa %>% select(Taxon, Spearman_rho, p_adj), by = "Taxon") %>%
        mutate(
          Taxon_short = gsub("__.*", "", Taxon),
          Taxon_display = ifelse(p_adj < 0.05, paste0(Taxon_short, " *"), Taxon_short),
          Sample_label = paste(Date, Site, sep = "_")
        )
      heatmap_data$Sample_label <- factor(heatmap_data$Sample_label,
                                          levels = unique(heatmap_data$Sample_label[order(heatmap_data$Date)]))
      heatmap_data$Taxon_display <- factor(heatmap_data$Taxon_display,
                                           levels = unique(heatmap_data$Taxon_display[order(heatmap_data$Spearman_rho)]))

      heatmap_plot <- ggplot(heatmap_data, aes(x = Sample_label, y = Taxon_display, fill = CLR)) +
        geom_tile() +
        scale_fill_gradient2(low = "gray50", mid = "white", high = "darkred",
                             midpoint = median(heatmap_data$CLR), name = "CLR") +
        theme_minimal() +
        theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
              axis.text.y = element_text(size = max(6, 10 - n_taxa/10))) +
        labs(x = "Sample (Date_Site)", y = rank_name,
             title = paste(rank_name, "- CLR Heatmap - Incubation Sig"),
             subtitle = "* = significant correlation (FDR < 0.05)")
      ggsave(file.path(output_dir, "heatmap_incub_sig.pdf"),
             heatmap_plot, width = 14, height = max(6, n_taxa * 0.3))
    } else {
      cat("  No matching incubation-significant taxa found in correlation results\n")
    }
  }

  return(results_positive)
}

# ---------------------------
# Run for all ranks + summary
# ---------------------------
all_results <- setNames(vector("list", length(tax_ranks)), tax_ranks)

for (rank in tax_ranks) {
  tryCatch({
    output_dir <- file.path("correlations_clr", rank)
    all_results[[rank]] <- run_correlation_analysis(
      ps_final, rank, meta_extended, output_dir,
      incub_taxa = incubation_taxa[[rank]]
    )
  }, error = function(e) {
    cat(sprintf("Error processing %s: %s\n", rank, e$message))
  })
}

cat("\n=== Creating summary table ===\n")

N_Positive <- vapply(tax_ranks, function(rk) {
  x <- all_results[[rk]]
  if (is.null(x)) 0L else nrow(x)
}, integer(1))

N_Significant <- vapply(tax_ranks, function(rk) {
  x <- all_results[[rk]]
  if (is.null(x)) 0L else sum(x$p_adj < 0.05, na.rm = TRUE)
}, integer(1))

Max_rho <- vapply(tax_ranks, function(rk) {
  x <- all_results[[rk]]
  if (is.null(x) || nrow(x) == 0) NA_real_ else suppressWarnings(max(x$Spearman_rho, na.rm = TRUE))
}, numeric(1))

summary_df <- data.frame(
  Rank = tax_ranks,
  N_Positive = N_Positive,
  N_Significant = N_Significant,
  Max_rho = Max_rho,
  check.names = FALSE
)

dir.create("correlations_clr", showWarnings = FALSE)
write.table(summary_df, "correlations_clr/summary_analysis.tsv",
            sep = "\t", row.names = FALSE, quote = FALSE)
print(summary_df)

cat("\n=== Analysis complete! ===\n")
cat("Results saved in correlations_clr/\n")
cat("Method: Filter by rel-abund; correlations & plots on CLR; names aligned with incubation.\n")
