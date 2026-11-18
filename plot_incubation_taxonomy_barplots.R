# incubations_clr_no_rarefy.R
suppressPackageStartupMessages({
  library(ggplot2)
  library(reshape2)
  library(phyloseq)
  library(dplyr)
  library(RColorBrewer)
  library(tidyr)
  library(speedyseq)
  library(limma)
})

font_cache_dir <- file.path(tempdir(), "fontconfig-cache")
dir.create(font_cache_dir, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(XDG_CACHE_HOME = font_cache_dir)
options(bitmapType = "cairo")

results_dir <- normalizePath("../results", mustWork = TRUE)
setwd(results_dir)

plot_family <- "Times New Roman"
plot_text_size <- 26
plot_title_size <- 28
plot_annot_size <- 8

# Create output directory
dir.create("incubations", showWarnings = FALSE)

client_ps <- readRDS(file.path(results_dir, "phyloseq_dump", "phyloseq_rebuilt.rds"))

# ====================================================================
# FILTERING (NO RAREFACTION) — keep counts, filter using relative abundance
# ====================================================================

# Start from the loaded phyloseq
ps_counts <- client_ps

# Drop all-NA species column (do this once, early)
tax <- tax_table(ps_counts)
cn  <- tolower(colnames(tax))
if ("species" %in% cn) {
  i <- which(cn == "species")
  if (all(is.na(tax[, i]))) {
    tax <- tax[, -i, drop = FALSE]
    tax_table(ps_counts) <- tax
    cat("Removed 'species' (all NA)\n")
  }
}

# NOW subset to incubation samples
sample_ids <- c("WA5960", "WA5974", "WA5975", "WA5976")
sample_label_map <- setNames(c("WT", "T1", "T2", "T3"), sample_ids)
ps_counts <- prune_samples(sample_names(ps_counts) %in% sample_ids, ps_counts)
ps_counts <- prune_taxa(taxa_sums(ps_counts) > 0, ps_counts)  # optional

# Build a relative-abundance view for filtering thresholds
ps_rel <- transform_sample_counts(ps_counts, function(x) {
  s <- sum(x)
  if (s == 0) x else x / s
})

# Apply your final ASV filtering criteria on proportions
ps_filtered_rel <- filter_taxa(ps_rel, function(x) {
  sum(x > 0.0005) >= 3 | max(x) >= 0.005
}, prune = TRUE)

# Subset the COUNTS object to these filtered ASVs
filtered_asvs <- taxa_names(ps_filtered_rel)
ps_final <- prune_taxa(filtered_asvs, ps_counts)

cat("Final dataset (no rarefaction):", ntaxa(ps_final), "ASVs,", nsamples(ps_final), "samples\n")

# ====================================================================
# CLR helper
# ====================================================================
# Returns a matrix (samples x features) of CLR values using a global pseudocount.
clr_transform_otu <- function(otu_mat) {
  # otu_mat is samples x features (numeric)
  # global pseudocount = half of the smallest nonzero entry across the matrix (fallback 0.5)
  nz <- otu_mat[otu_mat > 0]
  pseudocount <- if (length(nz)) min(nz) / 2 else 0.5
  otu_pc <- otu_mat + pseudocount
  # geometric mean per row
  gm <- exp(rowMeans(log(otu_pc)))
  clr <- log(otu_pc / gm)
  attr(clr, "pseudocount") <- pseudocount
  clr
}

theme_incub_pub <- function(base_size = 22, rotate_x = FALSE, x_angle = 45) {
  theme_minimal(base_size = base_size, base_family = plot_family) +
    theme(
      text = element_text(family = plot_family),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      axis.text.x = element_text(
        size = plot_text_size,
        angle = if (rotate_x) x_angle else 0,
        hjust = if (rotate_x) 1 else 0.5,
        vjust = if (rotate_x) 1 else 0.5,
        color = "black",
        family = plot_family
      ),
      axis.text.y = element_text(size = plot_text_size, color = "black", family = plot_family),
      axis.title = element_text(size = plot_title_size, face = "bold", color = "black", family = plot_family),
      legend.position = "bottom",
      legend.text = element_text(size = plot_text_size, family = plot_family),
      legend.title = element_text(size = plot_title_size, face = "bold", family = plot_family),
      strip.text = element_text(size = plot_text_size, face = "bold", family = plot_family),
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      plot.margin = margin(12, 14, 12, 12)
    )
}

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

# ====================================================================
# FUNCTION: Create incubation plots at a given rank (CLR-based)
# ====================================================================
create_incubation_plots <- function(ps_obj, rank_name, sample_ids, output_dir) {

  cat(paste("\n=== Processing", rank_name, "(CLR) ===\n"))
  sig_taxa_filter <- NULL

  # -------- Aggregate at taxonomic rank or use ASVs (on COUNTS) --------
  # Helpers to find "nearest classified parent" and to build safe labels
  tax_df <- as.data.frame(tax_table(ps_obj))
  col_map <- setNames(colnames(tax_df), tolower(colnames(tax_df)))
  # Order ranks from most specific to broadest (only those present in your object)
  rank_priority <- c("species","genus","family","order","class","phylum","kingdom","domain")
  present_ranks <- tolower(colnames(tax_df))
  rank_chain <- rank_priority[rank_priority %in% present_ranks]

  nearest_parent_label <- function(row_vals, below_rank) {
    # row_vals is a named vector of taxonomy for one ASV
    # below_rank is the focal rank (tolower) where the value is NA/unclassified
    # search "upward" to broader ranks for the nearest non-NA/non-unclassified value
    idx_focal <- match(below_rank, rank_chain)
    if (is.na(idx_focal)) return("root")
    if (idx_focal == length(rank_chain)) return("root")
    for (j in seq(idx_focal + 1, length(rank_chain))) {
      rj <- rank_chain[j]
      v  <- row_vals[[col_map[[rj]]]]
      if (!is.na(v) && !grepl("^unclassified$", v, ignore.case = TRUE)) {
        return(paste0(rj, ":", v))
      }
    }
    "root"
  }

  clean_unclassified_token <- function(x) {
    ifelse(is.na(x) | grepl("^unclassified$", x, ignore.case = TRUE), "unclassified", x)
  }

  if (rank_name == "ASV") {
    ps.barplot <- ps_obj

    tx <- as.data.frame(tax_table(ps.barplot))
    orig_ids <- taxa_names(ps.barplot)                 # e.g., "sq113;size=12345;"
    clean_ids <- vapply(orig_ids, function(x) strsplit(x, ";")[[1]][1], character(1))

    # maps & rank order (specific -> broad), using only ranks present
    tax_df <- tx
    col_map <- setNames(colnames(tax_df), tolower(colnames(tax_df)))
    rank_priority <- c("species","genus","family","order","class","phylum","kingdom","domain")
    present_ranks <- tolower(colnames(tax_df))
    rank_chain <- rank_priority[rank_priority %in% present_ranks]

    build_asv_label <- function(row_vals) {
      # find deepest classified rank + its value
      deepest_rank <- NA_character_
      deepest_val  <- NA_character_
      for (r in rank_chain) {
        v <- row_vals[[col_map[[r]]]]
        if (!is.na(v) && !grepl("^unclassified$", v, ignore.case = TRUE)) {
          deepest_rank <- r
          deepest_val  <- v
          break  # rank_chain is specific->broad; first hit is deepest classified
        }
      }

      # if nothing classified at all
      if (is.na(deepest_rank)) {
        return("unclassified_root:root")
      }

      # check if there exists a more specific rank *above* deepest_rank that is unclassified
      # i.e., the immediate-more-specific rank (preceding element in rank_chain)
      idx <- match(deepest_rank, rank_chain)
      if (!is.na(idx) && idx > 1) {
        # the next-more-specific rank was unclassified (since we didn't stop earlier)
        more_specific <- rank_chain[idx - 1]
        return(paste0("unclassified_", more_specific, ":", deepest_val))
      }

      # fully classified at the deepest rank (no more-specific rank above it)
      return(deepest_val)
    }

    base_labels <- apply(tx, 1, build_asv_label)
    asv_names <- paste0(base_labels, "-", clean_ids)  # append ASV ID at the end with '-'
    taxa_names(ps.barplot) <- asv_names
    asv_label_map_incub <- setNames(asv_names, orig_ids)
    if (exists("sig_limma_asv")) {
      sig_taxa_filter <- unique(stats::na.omit(asv_label_map_incub[sig_limma_asv]))
    }

    cat(paste("  Created", length(asv_names), "ASV names (first 3):",
              paste(head(asv_names, 3), collapse = ", "), "\n"))
  } else {
    # Check that the target rank exists
    tax_table_df <- as.data.frame(tax_table(ps_obj))
    rank_lower <- tolower(rank_name)

    if (!rank_lower %in% colnames(tax_table_df)) {
      cat(paste("  Rank", rank_name, "not found in tax_table, skipping...\n"))
      return(NULL)
    }

    # Build a SAFE rank column where NAs/unclassified are replaced by
    # "unclassified_<nearest_parent_rank:parent_value>" so different parents don't mix
    safe_rank <- mapply(function(i, val) {
      v <- tax_df[i, col_map[[rank_lower]]]
      v <- as.character(v)
      if (!is.na(v) && !grepl("^unclassified$", v, ignore.case = TRUE)) {
        return(v)
      } else {
        parent_desc <- nearest_parent_label(as.list(tax_df[i, , drop = FALSE]), rank_lower)
        return(paste0("unclassified_", parent_desc))
      }
    }, i = seq_len(nrow(tax_df)), val = tax_df[[col_map[[rank_lower]]]])

    # Inject the safe labels into a temporary copy of the object, then aggregate
    tax_tmp <- tax_table(ps_obj)
    tax_tmp[, col_map[[rank_lower]]] <- safe_rank
    ps_tmp <- phyloseq(otu_table(ps_obj), sample_data(ps_obj), tax_tmp)

    # Aggregate COUNTS by the safe rank labels
    ps.barplot <- speedyseq::tax_glom(ps_tmp, taxrank = rank_lower, NArm = FALSE)

    # Make final names clean & unique (already specific by parent; still ensure uniqueness)
    rank_col <- which(tolower(colnames(tax_table(ps.barplot))) == rank_lower)
    tax_names <- as.character(tax_table(ps.barplot)[, rank_col])
    tax_names <- clean_unclassified_token(tax_names)
    taxa_names(ps.barplot) <- make.unique(tax_names, sep = "_")
    if (exists("sig_limma_asv")) {
      asv_ids <- rownames(tax_df)
      sig_safe <- unique(stats::na.omit(safe_rank[asv_ids %in% sig_limma_asv]))
      sig_taxa_filter <- taxa_names(ps.barplot)[tax_names %in% sig_safe]
    }

    # Report classification ratio at the focal rank
    n_classified <- sum(!grepl("^unclassified_", tax_names))
    pct_classified <- (n_classified / length(tax_names)) * 100
    cat(paste("  ", round(pct_classified, 1),
              "% classified at", rank_name, "after safe labeling\n"))
  }


  # -------- Build sample x feature COUNT matrix, then CLR --------
  otu_counts <- as.data.frame(t(as(object = phyloseq::otu_table(ps.barplot), Class = "matrix")))
  if (nrow(otu_counts) == 0 || ncol(otu_counts) == 0) {
    cat("  Empty OTU table; skipping.\n"); return(NULL)
  }

  # Subset to incubation samples (WT, T1, T2, T3)
  # Note: order sample_ids is crucial for timepoint labeling
  keep_samps <- rownames(otu_counts) %in% sample_ids
  if (!any(keep_samps)) {
    cat("  No overlap with incubation sample IDs; skipping.\n"); return(NULL)
  }
  otu_incub <- otu_counts[rownames(otu_counts) %in% sample_ids, , drop = FALSE]
  # Reorder rows exactly as sample_ids
  otu_incub <- otu_incub[match(sample_ids, rownames(otu_incub)), , drop = FALSE]

  # CLR transform (samples x taxa matrix)
  clr_mat <- clr_transform_otu(as.matrix(otu_incub))
  pseudocount <- attr(clr_mat, "pseudocount")
  cat("  CLR pseudocount used:", pseudocount, "\n")

  # Long format for plotting
  df_long <- as.data.frame(clr_mat)
  df_long$sample.names <- rownames(df_long)
  df_long <- df_long %>%
    pivot_longer(-sample.names, names_to = "taxon", values_to = "CLR")

  # Timepoint factor levels: WT, T1, T2, T3
  df_long$Timepoint <- factor(df_long$sample.names,
                              levels = sample_ids,
                              labels = c("WT", "T1", "T2", "T3"))

  # Keep top taxa for plotting (by absolute CLR at any timepoint)
  tax_total <- df_long %>%
    group_by(taxon) %>%
    summarize(max_abs_clr = max(abs(CLR)), .groups = "drop") %>%
    arrange(desc(max_abs_clr))
  n_top <- min(20, nrow(tax_total))
  top_taxa_names <- tax_total$taxon[seq_len(n_top)]
  cat(paste("  Found", nrow(tax_total), "unique taxa, showing top", n_top, "\n"))

  df_plot <- df_long %>%
    mutate(taxon_display = ifelse(taxon %in% top_taxa_names, taxon, "Other")) %>%
    group_by(Timepoint, sample.names, taxon_display) %>%
    summarize(CLR = mean(CLR), .groups = "drop")  # (no duplicates expected; safe)

  names(df_plot)[names(df_plot) == "taxon_display"] <- "taxon"

  # Wide for fold-change calc — from CLR diffs
  df_wide <- df_long %>%
    select(taxon, Timepoint, CLR) %>%
    pivot_wider(names_from = Timepoint, values_from = CLR)

  # Compute log2FC vs WT from CLR differences:
  # lnFC = CLR_Tx - CLR_WT  => log2FC = (CLR_Tx - CLR_WT) / log(2)
  df_fc <- df_wide %>%
    mutate(
      log2FC_T1 = (T1 - WT) / log(2),
      log2FC_T2 = (T2 - WT) / log(2),
      log2FC_T3 = (T3 - WT) / log(2),
      Significant = (log2FC_T1 > 1 | log2FC_T2 > 1 | log2FC_T3 > 1),
      Max_abs_log2FC = pmax(log2FC_T1, log2FC_T2, log2FC_T3)
    )

  # Attach significance back for plotting order
  df_plot <- df_plot %>%
    left_join(df_fc %>% select(taxon, Significant, Max_abs_log2FC), by = "taxon")

  taxon_order_fc <- df_fc %>%
    arrange(desc(Significant), desc(Max_abs_log2FC)) %>%
    pull(taxon)
  df_plot$taxon <- factor(df_plot$taxon, levels = taxon_order_fc)

  # ====================================================================
  # PLOT 1: Line plots (CLR across WT->T1->T2->T3)
  # ====================================================================
  line_plot <- ggplot(df_plot, aes(x = Timepoint, y = CLR, group = taxon)) +
    geom_line(aes(color = Significant, size = Significant), alpha = 0.85) +
    geom_point(aes(color = Significant, size = Significant), alpha = 0.9) +
    facet_wrap(~taxon, scales = "free_y", ncol = 4) +
    scale_color_manual(values = c("TRUE" = "darkred", "FALSE" = "gray50"),
                       labels = c("No 2-fold change", ">2-fold vs WT"),
                       name = "") +
    scale_size_manual(values = c("TRUE" = 1.5, "FALSE" = 0.8), guide = "none") +
    theme_incub_pub(base_size = 22, rotate_x = TRUE) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = plot_text_size, color = "black", family = plot_family),
          axis.text.y = element_text(size = plot_text_size, color = "black", family = plot_family),
          axis.title = element_text(size = plot_title_size, face = "bold", family = plot_family),
          strip.text = element_text(face = "bold", size = plot_text_size, family = plot_family),
          plot.title = element_blank()) +
    labs(x = "Timepoint", y = "CLR abundance",
         title = NULL)

  save_plot_triplet(file.path(output_dir, paste0(rank_name, "_lines")),
                    line_plot, width = 15, height = 11)

  # ====================================================================
  # PLOT 2: Heatmap of log2FC vs WT (from CLR differences)
  # ====================================================================
  plot_data_fc <- df_fc %>%
    select(taxon, log2FC_T1, log2FC_T2, log2FC_T3) %>%
    pivot_longer(cols = starts_with("log2FC"), names_to = "Comparison", values_to = "log2FC") %>%
    mutate(Comparison = gsub("log2FC_", "", Comparison),
           Significant = log2FC > 2)

  taxon_order_heatmap <- plot_data_fc %>%
    group_by(taxon) %>%
    summarize(max_abs_fc = max(abs(log2FC)), .groups = "drop") %>%
    arrange(desc(max_abs_fc)) %>%
    pull(taxon)

  plot_data_fc$taxon <- factor(plot_data_fc$taxon, levels = taxon_order_heatmap)

  heatmap_fc <- ggplot(plot_data_fc, aes(x = Comparison, y = taxon, fill = log2FC)) +
    geom_tile(color = "white", size = 1) +
    geom_text(data = dplyr::filter(plot_data_fc, Significant),
              aes(label = "*"), size = plot_annot_size, color = "white", fontface = "bold", family = plot_family) +
    scale_fill_gradient2(low = "gray50", mid = "white", high = "darkred",
                         midpoint = 0,
                         limits = c(-max(abs(plot_data_fc$log2FC)),
                                    max(abs(plot_data_fc$log2FC))),
                         name = "log2 FC\nvs WT") +
    theme_incub_pub(base_size = 22) +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5, face = "bold", size = plot_text_size, color = "black", family = plot_family),
          axis.text.y = element_text(face = "bold", size = plot_text_size, color = "black", family = plot_family),
          axis.title = element_text(size = plot_title_size, face = "bold", family = plot_family),
          panel.grid = element_blank(),
          plot.title = element_blank(),
          legend.title = element_text(size = plot_title_size, face = "bold", family = plot_family),
          legend.text = element_text(size = plot_text_size, family = plot_family)) +
    labs(x = "Treatment", y = rank_name,
         title = NULL,
         subtitle = NULL)

  save_plot_triplet(file.path(output_dir, paste0(rank_name, "_heatmap")),
                    heatmap_fc, width = 9, height = 11)

  # ====================================================================
  # PLOT 3: Slope graph (rank by CLR at WT vs T3)
  # ====================================================================
  if (length(top_taxa_names) <= 20) {
    slope_taxa_names <- top_taxa_names
    if (!is.null(sig_taxa_filter)) {
      slope_taxa_names <- intersect(top_taxa_names, sig_taxa_filter)
    }
    if (length(slope_taxa_names) == 0) {
      cat("  No limma-significant taxa available for slope plot; skipping.\n")
    } else {
    # Rank by CLR within each timepoint
    plot_data_ranks <- df_long %>%
      filter(taxon %in% slope_taxa_names) %>%
      group_by(Timepoint) %>%
      arrange(desc(CLR), .by_group = TRUE) %>%
      mutate(Rank = row_number()) %>%
      ungroup()

    if (nrow(plot_data_ranks) > 0 &&
        all(c("WT", "T3") %in% levels(plot_data_ranks$Timepoint))) {

      rank_change <- plot_data_ranks %>%
        select(taxon, Timepoint, Rank) %>%
        pivot_wider(names_from = Timepoint, values_from = Rank) %>%
        mutate(
          Improved = WT > T3,              # improved if rank number decreased
          Rank_Change = WT - T3
        )

      plot_data_ranks <- plot_data_ranks %>%
        left_join(rank_change %>% select(taxon, Improved, Rank_Change), by = "taxon")

      taxa_order_wt <- plot_data_ranks %>% filter(Timepoint == "WT") %>%
        arrange(Rank) %>% pull(taxon)
      taxa_order_t3 <- plot_data_ranks %>% filter(Timepoint == "T3") %>%
        arrange(Rank) %>% pull(taxon)

      slope_plot <- ggplot(plot_data_ranks, aes(x = Timepoint, y = Rank,
                                                group = taxon, color = Improved)) +
        geom_line(aes(linewidth = abs(Rank_Change)), alpha = 0.7) +
        geom_point(aes(size = abs(Rank_Change) * 1.5), alpha = 0.8) +
        scale_y_reverse(
          breaks = seq(1, max(plot_data_ranks$Rank)),
          labels = taxa_order_wt,
          sec.axis = sec_axis(~ ., breaks = seq(1, max(plot_data_ranks$Rank)),
                              labels = taxa_order_t3)
        ) +
        scale_color_manual(
          values = c("TRUE" = "darkred", "FALSE" = "gray50"),
          labels = c("Decreased rank", "Increased rank"),
          name = "Change WT->T3",
          guide = guide_legend(override.aes = list(linewidth = 1, size = 3))
        ) +
        scale_linewidth_continuous(range = c(0.5, 2.5), guide = "none") +
        scale_size_continuous(range = c(1, 5), guide = "none") +
        theme_incub_pub(base_size = 22) +
        theme(
          panel.grid.minor = element_blank(),
          axis.text.x = element_text(size = plot_text_size, face = "bold", color = "black", family = plot_family),
          axis.text.y = element_text(size = plot_text_size, face = "bold", hjust = 1, color = "black", family = plot_family),
          axis.text.y.right = element_text(size = plot_text_size, face = "bold", hjust = 0, color = "black", family = plot_family),
          axis.title.x = element_text(size = plot_title_size, face = "bold", family = plot_family),
          axis.title.y = element_blank(),
          plot.title = element_blank(),
          plot.subtitle = element_blank(),
          plot.margin = margin(10, 20, 10, 20)
        ) +
        labs(x = "Timepoint",
             title = NULL,
             subtitle = NULL)

      slope_width <- if (rank_name == "ASV") 15 else 12.5
      save_plot_triplet(file.path(output_dir, paste0(rank_name, "_slope")),
                        slope_plot, width = slope_width, height = max(9, length(taxa_order_wt) * 0.42))
    }
  }
  }

  # ====================================================================
  # Save summary table (CLR & CLR-derived log2FC vs WT)
  # ====================================================================
  summary_table <- df_fc %>%
    select(taxon, WT, T1, T2, T3, log2FC_T1, log2FC_T2, log2FC_T3, Max_abs_log2FC, Significant)

  write.table(summary_table,
              file.path(output_dir, paste0(rank_name, "_fold_changes.tsv")),
              sep = "\t", row.names = FALSE, quote = FALSE)

  cat(paste("  Created CLR-based plots for", rank_name, "\n"))
  return(summary_table)
}

# Incubation sample IDs (order matters: WT, T1, T2, T3)
sample_ids <- c("WA5960", "WA5974", "WA5975", "WA5976")

# ---- CONFIG: name of metadata column that holds your sample identifier ----
# If absent, we fall back to rownames(sample_data(ps_final)).
sample_id_col <- "SampleID"  # <-- change if your column is named differently

# Named mapping from sample identifier to time level
time_levels <- c("WT","T1","T2","T3")
time_lookup <- setNames(time_levels, sample_ids)  # e.g., "WA5960"->"WT", ...

# ---- Helper: build Time from metadata column (or rownames) ----
.build_time_from_meta <- function(ps_obj, sample_id_col, time_lookup, time_levels) {
  md <- as.data.frame(sample_data(ps_obj))
  # Resolve the key we map on: metadata column or rownames
  key <- if (sample_id_col %in% colnames(md)) {
    as.character(md[[sample_id_col]])
  } else {
    rownames(md)
  }
  md$.__Time <- factor(unname(time_lookup[key]), levels = time_levels)
  # Notify if any missing mappings
  if (any(is.na(md$.__Time))) {
    missing_keys <- unique(key[is.na(md$.__Time)])
    warning("Some samples could not be mapped to time levels: ",
            paste(missing_keys, collapse = ", "),
            " (check sample_id_col or time_lookup).")
  }
  sample_data(ps_obj) <- md
  return(ps_obj)
}

# ---- Core test: limma-trend on CLR with numeric time ----
test_increasing_asvs_limma_trend <- function(ps_obj, sample_ids, outdir = "incubations",
                                             sample_id_col = "sample_id") {
  suppressPackageStartupMessages({
    library(limma); library(dplyr); library(tidyr); library(tibble)
  })
  # 1) Subset to target samples & prune empty taxa
  ps_sub <- prune_samples(sample_names(ps_obj) %in% sample_ids, ps_obj)
  ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)
  if (nsamples(ps_sub) < 2 || ntaxa(ps_sub) == 0) stop("Insufficient data after subsetting.")

  # 2) Map metadata IDs -> time factor
  ps_sub <- .build_time_from_meta(ps_sub, sample_id_col, time_lookup, time_levels)
  md <- as.data.frame(sample_data(ps_sub))

  # Keep only rows with mapped time
  keep <- !is.na(md$.__Time)
  ps_sub <- prune_samples(rownames(md)[keep], ps_sub)
  md <- as.data.frame(sample_data(ps_sub))
  if (nlevels(md$.__Time) < 2) stop("Need >=2 time levels after mapping.")

  # 3) Build counts matrix as SAMPLES x ASVs, ordered WT->T1->T2->T3 (where present)
  ordered_samples <- intersect(sample_ids, rownames(md))
  if (length(ordered_samples) < 2) stop("Need >=2 mapped samples for modeling.")

  mat <- as(otu_table(ps_sub), "matrix")
  # Ensure rows = samples, cols = ASVs
  if (phyloseq::taxa_are_rows(ps_sub)) {
    mat <- t(mat)
  }
  # Keep only the ordered samples
  mat <- mat[ordered_samples, , drop = FALSE]

  # CLR-transform (samples x ASVs)
  clr_mat <- clr_transform_otu(as.matrix(mat))

  # 4) Design matrix for monotone trend (numeric time 0,1,2,3 for WT..T3)
  # Build the mapping purely from the samples we actually modeled
  time_levels <- c("WT","T1","T2","T3")

  # Ensure clr_mat rows are exactly ordered_samples
  if (!identical(rownames(clr_mat), ordered_samples)) {
    clr_mat <- clr_mat[ordered_samples, , drop = FALSE]
    rownames(clr_mat) <- ordered_samples
  }

  # Map sample names -> time levels without touching metadata
  time_fac <- factor(ordered_samples, levels = sample_ids, labels = time_levels)
  if (any(is.na(time_fac))) {
    stop(sprintf("Unmapped samples: %s",
                paste(ordered_samples[is.na(time_fac)], collapse = ", ")))
  }
  time_num <- as.numeric(time_fac) - 1  # 0,1,2,3 aligned to WT..T3

  design <- model.matrix(~ time_num)    # Intercept + slope
  colnames(design) <- c("Intercept","TimeSlope")

  # Sanity check: design rows must equal number of samples (rows of clr_mat)
  if (nrow(design) != nrow(clr_mat)) {
    stop(sprintf("Design/clr_mat mismatch: design rows = %d, clr_mat rows = %d",
                 nrow(design), nrow(clr_mat)))
  }

  # 5) Fit limma-trend (features x samples => transpose)
  fit <- lmFit(t(clr_mat), design)
  fit <- eBayes(fit, trend = TRUE, robust = TRUE)

  # 6) Extract one-sided (greater) p-values for positive slope
  tt <- topTable(fit, coef = "TimeSlope", number = nrow(fit$coefficients), sort.by = "none")
  p_two <- tt$P.Value
  est   <- tt$logFC
  p_one <- ifelse(est > 0, p_two / 2, 1 - p_two / 2)
  q_one <- p.adjust(p_one, method = "BH")

  # 7) Estimated CLR differences vs WT at each Tx from the fitted line
  est_T1 <- est * 1; est_T2 <- est * 2; est_T3 <- est * 3

  res <- tibble::tibble(
    ASV = rownames(tt),
    slope_CLR_per_step = est,
    p_greater = p_one,
    q_greater = q_one,
    CLR_diff_T1_vs_WT = est_T1,
    CLR_diff_T2_vs_WT = est_T2,
    CLR_diff_T3_vs_WT = est_T3,
    Increasing = (slope_CLR_per_step > 0 & q_greater < 0.05)
  ) %>%
    arrange(dplyr::desc(Increasing), dplyr::desc(CLR_diff_T3_vs_WT), dplyr::desc(slope_CLR_per_step))

  # Attach full taxonomy for reporting
  tax_df <- as.data.frame(tax_table(ps_sub)) %>%
    tibble::rownames_to_column("ASV")
  res <- res %>%
    left_join(tax_df, by = "ASV")

  # 8) Save
  dir.create(outdir, showWarnings = FALSE)
  out_file <- file.path(outdir, "asv_limma_trend_results.tsv")
  write.table(res, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
  cat("limma-trend results written:", out_file, "\n")

  return(res)
}

# ======== RUN THE TEST ========
dir.create("incubations", showWarnings = FALSE)
limma_trend_results <- test_increasing_asvs_limma_trend(
  ps_final,
  sample_ids = sample_ids,
  outdir = "incubations",
  sample_id_col = sample_id_col
)
print(head(limma_trend_results, 12))
sig_limma_asv <- limma_trend_results %>% filter(q_greater < 0.05) %>% pull(ASV)

# ====================================================================
# RUN FOR ALL RANKS (after limma so sig_limma_asv is available)
# ====================================================================
available_ranks <- rank_names(ps_final)
all_ranks <- c(available_ranks, "ASV")

cat("\n=== Creating incubation plots for all ranks (CLR, no rarefaction) ===\n")
cat("Ranks:", paste(all_ranks, collapse = ", "), "\n")

for (rank in all_ranks) {
  tryCatch({
    create_incubation_plots(ps_final, rank, sample_ids, "incubations")
  }, error = function(e) {
    cat(paste("Error processing", rank, ":", e$message, "\n"))
  })
}

cat("\n=== All incubation plots complete! ===\n")
cat("Results saved in: incubations/\n")
cat("Method: No rarefaction; aggregate counts by rank then CLR per sample; FC from CLR diffs\n")
# =========================
# CLASSIFY (adds Bloom vs Sustained) using OBSERVED effects; PLOTS (volcano + lollipop)
# =========================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })

# --- 0) Start from limma results; if 'res' exists, reuse; else read
res <- if (exists("res")) res else if (exists("limma_trend_results")) {
  limma_trend_results
} else {
  read.table("incubations/asv_limma_trend_results.tsv", sep = "\t",
             header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
}

# --- 1) Ensure observed Delta CLR/log2FC are available; compute if missing
need_obs <- !all(c("OBS_CLR_diff_T1","OBS_CLR_diff_T2","OBS_CLR_diff_T3",
                   "OBS_log2FC_T1","OBS_log2FC_T2","OBS_log2FC_T3") %in% colnames(res))
if (need_obs) {
  ordered_samples <- intersect(sample_ids, sample_names(ps_final))
  stopifnot(length(ordered_samples) >= 2)
  mat_all <- as(otu_table(ps_final), "matrix")
  if (phyloseq::taxa_are_rows(ps_final)) mat_all <- t(mat_all)
  mat_all <- mat_all[ordered_samples, , drop = FALSE]
  clr_mat_obs <- clr_transform_otu(as.matrix(mat_all))   # samples x ASVs
  time_fac_obs <- factor(ordered_samples, levels = sample_ids, labels = c("WT","T1","T2","T3"))

  get_row <- function(lbl) if (any(time_fac_obs == lbl)) clr_mat_obs[time_fac_obs == lbl, , drop = FALSE] else NULL
  clr_WT <- get_row("WT"); clr_T1 <- get_row("T1"); clr_T2 <- get_row("T2"); clr_T3 <- get_row("T3")
  safe_diff <- function(a,b) if (is.null(a) || is.null(b)) rep(NA_real_, ncol(clr_mat_obs)) else as.numeric(a - b)
  OBS_CLR_diff_T1 <- safe_diff(clr_T1, clr_WT)
  OBS_CLR_diff_T2 <- safe_diff(clr_T2, clr_WT)
  OBS_CLR_diff_T3 <- safe_diff(clr_T3, clr_WT)

  col_idx <- match(res$ASV, colnames(clr_mat_obs))
  ln2 <- log(2)
  res$OBS_CLR_diff_T1 <- OBS_CLR_diff_T1[col_idx]
  res$OBS_CLR_diff_T2 <- OBS_CLR_diff_T2[col_idx]
  res$OBS_CLR_diff_T3 <- OBS_CLR_diff_T3[col_idx]
  res$OBS_log2FC_T1   <- res$OBS_CLR_diff_T1 / ln2
  res$OBS_log2FC_T2   <- res$OBS_CLR_diff_T2 / ln2
  res$OBS_log2FC_T3   <- res$OBS_CLR_diff_T3 / ln2
}

# --- 2) Exploratory classification (effect-size + trajectory; no hypothesis testing)
# With 1 sample per timepoint, treat as a high-quality exploratory screen.
ln2 <- log(2)
thr_log2 <- 1  # 2x threshold

res <- res %>%
  mutate(
    # observed trajectory properties
    MonotonicInc = (
      !is.na(OBS_log2FC_T1) & !is.na(OBS_log2FC_T2) & !is.na(OBS_log2FC_T3) &
      OBS_log2FC_T1 <= OBS_log2FC_T2 & OBS_log2FC_T2 <= OBS_log2FC_T3
    ),
    max_log2FC_obs = pmax(OBS_log2FC_T1, OBS_log2FC_T2, OBS_log2FC_T3, na.rm = TRUE),
    max_time_obs   = c("T1","T2","T3")[apply(
      cbind(OBS_log2FC_T1, OBS_log2FC_T2, OBS_log2FC_T3), 1, which.max
    )],
    Pass2x = (max_log2FC_obs >= thr_log2)
  ) %>%
  mutate(
    # purely descriptive classes (no q/p gating)
    Class = dplyr::case_when(
      MonotonicInc & !is.na(OBS_log2FC_T3) & (OBS_log2FC_T3 >= thr_log2) ~ "Sustained",
      Pass2x ~ "Bloom",
      TRUE ~ "None"
    ),
    Class = factor(Class, levels = c("Sustained","Bloom","None")),
    Star  = ifelse(Class == "Sustained", "*", "")
  )

# Save the classified table
write.table(res, "incubations/asv_trend_exploratory_classified.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

# --- 3) Shared color system (lines) and point styling (fill/outline)
line_cols   <- c("Sustained"="darkred","Bloom"="darkred","None"="gray60")
fill_cols   <- c("Sustained"="darkred","Bloom"="white",  "None"="gray70")
stroke_cols <- c("Sustained"="darkred","Bloom"="darkred","None"="gray60")

# =========================
# VOLCANO — uses same red/white style for Bloom, solid darkred for Sustained
# =========================
res_vol <- res %>% mutate(neglog10_q = -log10(pmax(q_greater, .Machine$double.eps)))

p_volcano <- ggplot(res_vol, aes(x = slope_CLR_per_step, y = neglog10_q)) +
  # shape 21 supports fill + outline (stroke)
  geom_point(aes(fill = Class, color = Class), shape = 21, size = 2.5, stroke = 1.3, alpha = 0.95) +
  scale_fill_manual(values = fill_cols, name = "Class") +
  scale_color_manual(values = stroke_cols, name = "Class") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray60") +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted", color = "gray60") +
  labs(
    title = NULL,
    x = "Slope (Delta CLR per step WT->T3)", y = expression(-log[10](q[FDR]))
  ) +
  theme_incub_pub(base_size = 22) +
  theme(
    plot.title = element_blank(),
    axis.text = element_text(size = plot_text_size, color = "black", family = plot_family),
    axis.title = element_text(size = plot_title_size, face = "bold", family = plot_family)
  )

save_plot_triplet("incubations/asv_limma_volcano", p_volcano, width = 9, height = 7)
cat("Saved volcano plot to incubations/asv_limma_volcano.{pdf,png}\n")

# =========================
# LOLLIPOP — positives only, rank-style labels, star for sig; Bloom styled white w/ red border
# Ordered by baseline WT relative abundance (most abundant on top)
# =========================

# Build rank-plot-style ASV labels (deepest classified + "-ASVid")
.build_rank_style_asv_labels <- function(ps_obj) {
  tx <- as.data.frame(tax_table(ps_obj))
  if (nrow(tx) == 0) return(setNames(taxa_names(ps_obj), taxa_names(ps_obj)))
  col_map <- setNames(colnames(tx), tolower(colnames(tx)))
  rank_priority <- c("species","genus","family","order","class","phylum","kingdom","domain")
  present_ranks <- tolower(colnames(tx)); rank_chain <- rank_priority[rank_priority %in% present_ranks]
  build_asv_label <- function(row_vals) {
    deepest_rank <- NA_character_; deepest_val <- NA_character_
    for (r in rank_chain) {
      v <- row_vals[[col_map[[r]]]]
      if (!is.na(v) && !grepl("^unclassified$", v, ignore.case = TRUE)) { deepest_rank <- r; deepest_val <- v; break }
    }
    if (is.na(deepest_rank)) return("unclassified_root:root")
    idx <- match(deepest_rank, rank_chain)
    if (!is.na(idx) && idx > 1) return(paste0("unclassified_", rank_chain[idx-1], ":", deepest_val))
    deepest_val
  }
  orig_ids <- taxa_names(ps_obj)
  clean_ids <- vapply(orig_ids, function(x) strsplit(x, ";")[[1]][1], character(1))
  base_labels <- apply(tx, 1, build_asv_label)
  setNames(paste0(base_labels, "-", clean_ids), orig_ids)
}
asv_label_map <- .build_rank_style_asv_labels(ps_final)

# --- ORDER BY BASELINE WT RELATIVE ABUNDANCE ---
mat_all <- as(otu_table(ps_final), "matrix")
if (phyloseq::taxa_are_rows(ps_final)) mat_all <- t(mat_all)

wt_id <- sample_ids[1]
if (wt_id %in% rownames(mat_all)) {
  ra_wt <- mat_all[wt_id, , drop = TRUE]
  ra_wt <- ra_wt / (sum(ra_wt, na.rm = TRUE) + 1e-12)  # normalize to relative abundance
} else {
  # Fallback: mean RA across available incubation samples
  samp_keep <- intersect(sample_ids, rownames(mat_all))
  ra_mat <- sweep(mat_all[samp_keep, , drop = FALSE], 1,
                  rowSums(mat_all[samp_keep, , drop = FALSE], na.rm = TRUE) + 1e-12, "/")
  ra_wt <- colMeans(ra_mat, na.rm = TRUE)
}
ra_wt <- as.numeric(ra_wt); names(ra_wt) <- colnames(mat_all)

res_rank <- res %>%
  mutate(
    log2FC_T3_obs = OBS_log2FC_T3,
    neglog10_q    = -log10(pmax(q_greater, .Machine$double.eps)),
    SigTrend      = (q_greater < 0.05 & slope_CLR_per_step > 0),
    Label         = dplyr::coalesce(asv_label_map[ASV], ASV),
    RA_WT         = ra_wt[ASV]    # baseline WT relative abundance
  ) %>%
  filter(log2FC_T3_obs > 0) %>%
  arrange(dplyr::desc(RA_WT), dplyr::desc(log2FC_T3_obs))  # order: WT RA desc, then effect size

# keep only limma-significant ASVs if available
if (exists("sig_limma_asv")) {
  res_rank <- res_rank %>% filter(ASV %in% sig_limma_asv)
}

res_rank <- res_rank %>% filter(Class != "None")

# apply label ordering
res_rank$Label <- factor(res_rank$Label, levels = rev(res_rank$Label))

rng <- range(res_rank$log2FC_T3_obs, na.rm = TRUE)
star_offset <- 0.03 * (rng[2] - rng[1] + 1e-9)

# line_cols / fill_cols are shared with the volcano block (Bloom = white fill + darkred border)
# If they aren't defined above in your script, define them here:
if (!exists("line_cols") || !exists("fill_cols")) {
  line_cols  <- c("Sustained"="darkred","Bloom"="darkred","Early"="#CC7A00","Mid"="#B3A400","Late"="#0066A1","None"="gray60")
  fill_cols  <- c("Sustained"="darkred","Bloom"="white",  "Early"="#CC7A00","Mid"="#B3A400","Late"="#0066A1","None"="gray70")
}

p_lollipop <- ggplot(res_rank, aes(y = Label)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray70") +
  geom_vline(xintercept = 1, linetype = "dotted", color = "gray70") +  # 2× guideline
  # lines colored by class (Bloom lines also darkred)
  geom_segment(aes(x = 0, xend = log2FC_T3_obs, yend = Label, color = Class,
                   linewidth = pmin(neglog10_q, 6)), alpha = 0.9) +
  # points: shape 21 to control fill (white for Bloom) and border (darkred)
  geom_point(aes(x = log2FC_T3_obs, fill = Class, color = Class,
                 size = pmin(neglog10_q, 6)), shape = 21, stroke = 1.3, alpha = 0.98) +
  scale_color_manual(values = line_cols,  name = "Class") +
  scale_fill_manual(values = fill_cols,   name = "Class") +
  scale_linewidth(range = c(0.4, 2.2), guide = "none") +
  scale_size(range = c(1.2, 4.0), guide = "none") +
  labs(
    title = NULL,
    subtitle = NULL,
    x = "log2 Fold Change (T3 vs WT, observed)", y = NULL
  ) +
  theme_incub_pub(base_size = 22) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(size = plot_text_size, face = "bold", color = "black", family = plot_family),
    axis.title.x = element_text(size = plot_title_size, face = "bold", family = plot_family),
    plot.title = element_blank(),
    plot.subtitle = element_blank()
  )

dir.create("incubations", showWarnings = FALSE)
save_plot_triplet("incubations/asv_rank_lollipop", p_lollipop, width = 8.8,
                  height = max(8, 0.28 * nrow(res_rank)), limitsize = FALSE)
cat("Saved lollipop plot to incubations/asv_rank_lollipop.{pdf,png}\n")

# ====================================================================
# Phylum-level stacked bars + summary tables (alpha-div palette match)
# ====================================================================
cat("\n=== Phylum stacked bars (incubation) ===\n")
ranks_present <- rank_names(ps_final)
idx_phylum <- match("phylum", tolower(ranks_present))
if (is.na(idx_phylum)) {
  message("[WARN] Rank 'Phylum' not found in this phyloseq object (present ranks: ",
          paste(ranks_present, collapse = ", "), "). Skipping stacked bar export.")
} else {
  rk_phylum <- ranks_present[idx_phylum]
  ps_phylum <- tax_glom(ps_final, taxrank = rk_phylum, NArm = TRUE)
  ps_phylum_rel <- transform_sample_counts(ps_phylum, function(x) x / sum(x))
  df <- psmelt(ps_phylum_rel)
  if (!"Site" %in% colnames(df)) df$Site <- "NA"
  if (!"Date" %in% colnames(df)) df$Date <- "NA"
  smdf <- as.data.frame(sample_data(ps_final))
  smdf$Sample <- rownames(smdf)
  # build a friendly label if available
  if ("Label" %in% colnames(smdf)) {
    lab_map <- setNames(smdf$Label, smdf$Sample)
  } else if (all(sample_ids %in% smdf$Sample)) {
    lab_map <- sample_label_map
  } else if (all(c("Treatment", "Timepoint") %in% colnames(smdf))) {
    lab_map <- setNames(paste(smdf$Treatment, smdf$Timepoint), smdf$Sample)  # e.g., "WT T1"
  } else {
    lab_map <- setNames(smdf$Sample, smdf$Sample)
  }

  # build global phylum color map BEFORE recoding to "Other"
  all_phyla <- sort(unique(df[[rk_phylum]]))
  all_phyla <- all_phyla[!is.na(all_phyla)]
  pal_base <- c("#8c510a", "#bf812d", "#dfc27d", "#f6e8c3", "#c7eae5",
                "#80cdc1", "#35978f", "#01665e", "#5aae61", "#1b7837", "#d9ef8b")
  phylum_col_map <- setNames(
    grDevices::colorRampPalette(pal_base)(max(length(all_phyla), length(pal_base)))[seq_along(all_phyla)],
    all_phyla
  )
  phylum_col_map_all <- phylum_col_map

  # top 10 phyla by total abundance; rest -> Other
  tax_col <- rk_phylum
  totals_tbl <- df %>%
    group_by(across(all_of(tax_col))) %>%
    summarize(Total = sum(Abundance), .groups = "drop") %>%
    arrange(desc(Total)) %>%
    mutate(
      Percent = 100 * Total / sum(Total),
      Color = phylum_col_map[.data[[tax_col]]]
    )
  top_phy <- totals_tbl %>% slice_head(n = 10) %>% pull(all_of(tax_col))
  df[[tax_col]] <- ifelse(df[[tax_col]] %in% top_phy, df[[tax_col]], "Other")

  # palette for plotted phyla (top + Other) using the global map
  plotted_levels <- c(top_phy, if ("Other" %in% df[[tax_col]]) "Other")
  plotted_levels <- plotted_levels[plotted_levels %in% unique(df[[tax_col]])]
  pal_vals <- phylum_col_map_all[plotted_levels]
  pal_vals[is.na(pal_vals)] <- "#808080"
  if ("Other" %in% plotted_levels) pal_vals["Other"] <- "#d3d3d3"
  phylum_plot_cols <- setNames(pal_vals, plotted_levels)

  # per-sample stacked bars
  sample_order <- sample_ids  # enforce WT, T1, T2, T3
  df_summary <- df %>%
    group_by(Sample, across(all_of(tax_col))) %>%
    summarize(Abundance = sum(Abundance), .groups = "drop") %>%
    mutate(
      !!tax_col := factor(.data[[tax_col]], levels = plotted_levels),
      Sample = factor(Sample, levels = sample_order),
      SampleLabel = factor(lab_map[as.character(Sample)], levels = c("WT","T1","T2","T3"))
    ) %>%
    filter(!is.na(SampleLabel))

  p_stack <- ggplot(df_summary, aes(x = SampleLabel, y = Abundance, fill = .data[[tax_col]])) +
    geom_col(width = 0.9) +
    scale_fill_manual(values = phylum_plot_cols, breaks = plotted_levels, name = "Phylum") +
    guides(fill = guide_legend(ncol = 1, byrow = TRUE)) +
    theme_incub_pub(base_size = 22, rotate_x = TRUE, x_angle = 90) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = plot_text_size, color = "black", family = plot_family),
          axis.text.y = element_text(size = plot_text_size, color = "black", family = plot_family),
          legend.text = element_text(size = plot_text_size, family = plot_family),
          legend.title = element_text(size = plot_title_size, face = "bold", family = plot_family),
          legend.position = "right",
          legend.box.margin = margin(6, 6, 6, 6),
          legend.key.height = grid::unit(1.1, "lines"),
          plot.title = element_blank()) +
    labs(title = NULL,
         x = "Sample", y = "Relative abundance")

  dir.create("incubations", showWarnings = FALSE)
  save_plot_triplet("incubations/incubation_phylum_stack", p_stack, width = 12.5, height = 8.5)

  # tables: totals and per-sample wide matrix
  write.table(totals_tbl, "incubations/incubation_phylum_totals.tsv",
              sep = "\t", row.names = FALSE, quote = FALSE)
  wide_tbl <- df_summary %>%
    tidyr::pivot_wider(names_from = all_of(tax_col), values_from = Abundance, values_fill = 0) %>%
    arrange(Sample)
  write.table(wide_tbl, "incubations/incubation_phylum_by_sample.tsv",
              sep = "\t", row.names = FALSE, quote = FALSE)
  cat("Saved phylum stacked bar + tables to incubations/.\n")

  # ----------------------- Order-level table only (no plot) -----------------------
  idx_order <- match("order", tolower(ranks_present))
  if (is.na(idx_order)) {
    message("[WARN] Rank 'Order' not found; skipping order table build.")
  } else {
    rk_order <- ranks_present[idx_order]
    ps_order <- tax_glom(ps_final, taxrank = rk_order, NArm = TRUE)
    ps_order_rel <- transform_sample_counts(ps_order, function(x) x / sum(x))
    df_o <- psmelt(ps_order_rel)
    tax_tab_o <- as.data.frame(tax_table(ps_order))
    rk_order_col  <- colnames(tax_tab_o)[match(tolower(rk_order),  tolower(colnames(tax_tab_o)))]
    rk_phylum_col <- colnames(tax_tab_o)[match(tolower(rk_phylum), tolower(colnames(tax_tab_o)))]

    totals_order <- df_o %>%
      group_by(.data[[rk_order_col]]) %>%
      summarize(Total = sum(Abundance), .groups = "drop") %>%
      left_join(tax_tab_o %>%
                  select(Order = .data[[rk_order_col]], Phylum = .data[[rk_phylum_col]]) %>%
                  distinct(),
                by = setNames("Order", rk_order_col)) %>%
      arrange(desc(Total)) %>%
      mutate(Percent = 100 * Total / sum(Total))

    # bring phylum colors onto orders
    totals_order <- totals_order %>%
      left_join(totals_tbl %>% select(Phylum = .data[[tax_col]], Color), by = "Phylum")

    # assign unique alpha per phylum group
    totals_order <- totals_order %>%
      group_by(Phylum) %>%
      mutate(Order_alpha = seq(0.2, 1, length.out = n())) %>%
      ungroup()

    write.table(totals_order, "incubations/incubation_order_totals_with_color.tsv",
                sep = "\t", row.names = FALSE, quote = FALSE)
    cat("Saved order totals with phylum color linkage to incubations/incubation_order_totals_with_color.tsv\n")
  }
} # end phylum block


# ====================================================================
cat("\n=== Order stacked bars (incubation) ===\n")
idx_order <- match("order", tolower(ranks_present))
if (is.na(idx_order)) {
  message("[WARN] Rank 'Order' not found (present ranks: ",
          paste(ranks_present, collapse = ", "), "). Skipping order stacked bar.")
} else {
  rk_order <- ranks_present[idx_order]
  ps_order <- tax_glom(ps_final, taxrank = rk_order, NArm = TRUE)
  ps_order_rel <- transform_sample_counts(ps_order, function(x) x / sum(x))
  df_o <- psmelt(ps_order_rel)
  if (!"Site" %in% colnames(df_o)) df_o$Site <- "NA"
  if (!"Date" %in% colnames(df_o)) df_o$Date <- "NA"
  smdf <- as.data.frame(sample_data(ps_final))
  smdf$Sample <- rownames(smdf)
  if ("Label" %in% colnames(smdf)) {
    lab_map <- setNames(smdf$Label, smdf$Sample)
  } else if (all(sample_ids %in% smdf$Sample)) {
    lab_map <- sample_label_map
  } else if (all(c("Treatment", "Timepoint") %in% colnames(smdf))) {
    lab_map <- setNames(paste(smdf$Treatment, smdf$Timepoint), smdf$Sample)  # e.g., "WT T1"
  } else {
    lab_map <- setNames(smdf$Sample, smdf$Sample)
  }

  tax_col <- rk_order
  # order totals to derive alpha and colors
  tax_tab_o <- as.data.frame(tax_table(ps_order))
  rk_order_col  <- colnames(tax_tab_o)[match(tolower(rk_order),  tolower(colnames(tax_tab_o)))]
  rk_phylum_col <- colnames(tax_tab_o)[match(tolower(rk_phylum), tolower(colnames(tax_tab_o)))]

  totals_tbl_o <- df_o %>%
    group_by(.data[[tax_col]]) %>%
    summarize(Total = sum(Abundance), .groups = "drop") %>%
    left_join(tax_tab_o %>%
                select(Order = .data[[rk_order_col]], Phylum = .data[[rk_phylum_col]]) %>%
                distinct(),
              by = setNames("Order", tax_col)) %>%
    arrange(desc(Total)) %>%
    mutate(
      Percent = 100 * Total / sum(Total),
      Color = phylum_col_map_all[Phylum]
    ) %>%
    ungroup()

  # per-sample order table with colors/alpha
  sample_order <- sample_ids  # enforce WT, T1, T2, T3
  df_summary_o <- df_o %>%
    group_by(Sample, across(all_of(tax_col))) %>%
    summarize(Abundance = sum(Abundance), .groups = "drop") %>%
    filter(Abundance >= 0.005) %>%  # filter out very low RA orders
    left_join(totals_tbl_o %>% select(Order = .data[[tax_col]], Phylum, Color),
              by = setNames("Order", tax_col)) %>%
    mutate(
      Sample = factor(Sample, levels = sample_order),
      SampleLabel = factor(lab_map[as.character(Sample)], levels = c("WT","T1","T2","T3"))
    ) %>%
    filter(!is.na(SampleLabel))

  # Build a single final fill per order so the bars and legend use identical color+alpha.
  phylum_order_o <- totals_tbl_o %>%
    mutate(Phylum = ifelse(is.na(Phylum), "Unassigned", Phylum)) %>%
    group_by(Phylum) %>%
    summarize(Phylum_Total = sum(Total), .groups = "drop") %>%
    arrange(desc(Phylum_Total))

  order_style_tbl <- totals_tbl_o %>%
    filter(.data[[tax_col]] %in% df_summary_o[[tax_col]]) %>%
    mutate(
      Order = .data[[tax_col]],
      Phylum = ifelse(is.na(Phylum), "Unassigned", Phylum),
      Base_Color = phylum_col_map_all[Phylum],
      Base_Color = ifelse(is.na(Base_Color), "#808080", Base_Color)
    ) %>%
    left_join(phylum_order_o, by = "Phylum") %>%
    arrange(desc(Phylum_Total), Phylum, desc(Total)) %>%
    group_by(Phylum) %>%
    mutate(
      Order_alpha = if (dplyr::n() == 1) 1 else seq(1, 0.35, length.out = dplyr::n()),
      Fill_Color = scales::alpha(Base_Color, Order_alpha)
    ) %>%
    ungroup()

  order_levels_o <- order_style_tbl$Order
  fill_vals_o <- setNames(order_style_tbl$Fill_Color, order_style_tbl$Order)

  df_summary_o[[tax_col]] <- factor(df_summary_o[[tax_col]], levels = order_levels_o)

  p_stack_o <- ggplot(df_summary_o, aes(x = SampleLabel, y = Abundance,
                                        fill = .data[[tax_col]])) +
    geom_col(width = 0.9, color = "black", linewidth = 0.15) +
    scale_fill_manual(values = fill_vals_o, breaks = order_levels_o, name = "Order") +
    guides(fill = guide_legend(ncol = 1, byrow = TRUE)) +
    theme_incub_pub(base_size = 22, rotate_x = TRUE, x_angle = 90) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = plot_text_size, color = "black", family = plot_family),
          axis.text.y = element_text(size = plot_text_size, color = "black", family = plot_family),
          legend.text = element_text(size = plot_text_size, family = plot_family),
          legend.title = element_text(size = plot_title_size, face = "bold", family = plot_family),
          legend.position = "right",
          legend.box.margin = margin(6, 6, 6, 6),
          legend.key.height = grid::unit(1.1, "lines"),
          plot.title = element_blank()) +
    labs(title = NULL,
         x = "Sample", y = "Relative abundance")

  save_plot_triplet("incubations/incubation_order_stack", p_stack_o, width = 12.5, height = 9.5)

  # save per-sample order table with color/alpha
  write.table(df_summary_o, "incubations/incubation_order_by_sample.tsv",
              sep = "\t", row.names = FALSE, quote = FALSE)
  cat("Saved order stacked bar + per-sample table to incubations/.\n")
}
