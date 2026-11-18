# file: results/alpha_diversity/shannon_alpha_plots.R
suppressPackageStartupMessages({
  library(phyloseq)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(ggpubr)
  library(RColorBrewer)
  library(rstatix)
  library(scales)
  library(picante)  # fallback PD if phyloseq::estimate_pd not available
  library(ape)
  library(Biostrings)
})

font_cache_dir <- file.path(tempdir(), "fontconfig-cache")
dir.create(font_cache_dir, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(XDG_CACHE_HOME = font_cache_dir)
options(bitmapType = "cairo")

# ----------------------------- Config ------------------------------
results_dir <- normalizePath("../results", mustWork = TRUE)
setwd(results_dir)

out_dir <- "./alpha_diversity"
fig_dir <- file.path(out_dir, "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
tax_summary_dir <- file.path(out_dir, "taxonomy_summary")
dir.create(tax_summary_dir, recursive = TRUE, showWarnings = FALSE)

plot_text_size <- 26
plot_title_size <- 28
plot_annot_size <- 8

theme_pub <- function(base_size = 22,
                      rotate_x = FALSE,
                      legend_position = "right",
                      x_angle = 45) {
  plot_family <- "Times New Roman"
  theme_minimal(base_size = base_size, base_family = plot_family) +
    theme(
      text = element_text(family = plot_family),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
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
      plot.title = element_blank(),
      plot.subtitle = element_text(size = plot_title_size, color = "black", family = plot_family),
      legend.position = legend_position,
      legend.title = element_text(size = plot_title_size, face = "bold", family = plot_family),
      legend.text = element_text(size = plot_text_size, family = plot_family),
      plot.margin = margin(12, 16, 14, 12)
    )
}

save_pub_plot <- function(path_stub, plot, width, height, dpi = 300) {
  agg_png <- function(filename, width, height, units, dpi = 300, ...) {
    ragg::agg_png(filename = filename, width = width, height = height, units = units, res = dpi, ...)
  }
  agg_jpeg <- function(filename, width, height, units, dpi = 300, ...) {
    ragg::agg_jpeg(filename = filename, width = width, height = height, units = units, res = dpi, quality = 100, ...)
  }
  ggsave(paste0(path_stub, ".pdf"), plot, width = width, height = height,
         device = grDevices::cairo_pdf)
  ggsave(paste0(path_stub, ".png"), plot, width = width, height = height, dpi = dpi,
         device = agg_png)
  ggsave(paste0(path_stub, ".jpg"), plot, width = width, height = height, dpi = dpi,
         device = agg_jpeg)
}

client_ps <- readRDS(file.path(results_dir, "phyloseq_dump", "phyloseq_rebuilt.rds"))
ps <- client_ps

# --------------------- Taxonomy harmonization ----------------------
tx <- tax_table(ps)
cn <- tolower(colnames(tx))
if ("species" %in% cn) {
  i <- which(cn == "species")
  if (all(is.na(tx[, i]))) {
    tx <- tx[, -i, drop = FALSE]
    tax_table(ps) <- tx
    cat("Removed 'species' (all NA)\n")
  }
}

# --------------------- Sample pruning ------------------------------
drop_ids <- c("WA5971","WA5972","WA5973","WA5974","WA5975","WA5976","WA5977","WA5978","WA5979",
              "WA5980","WA5981","WA5982","WA5983","WA5984","WA5985")

ps <- prune_samples(!(sample_names(ps) %in% drop_ids), ps)

cat("After sample pruning:", ntaxa(ps), "ASVs,", nsamples(ps), "samples\n")

# --------------------------------------------------------------------
# ASV low-abundance pruning (MATCHES METHODS)
# Keep ASV if:
#  (1) relabund > 0.0005 (0.05%) in >= 3 samples  OR
#  (2) relabund > 0.005  (0.5%)  in >= 1 sample
# --------------------------------------------------------------------
otu <- as(otu_table(ps), "matrix")
if (!taxa_are_rows(ps)) otu <- t(otu)

# per-sample relative abundance
rel <- sweep(otu, 2, colSums(otu), FUN = "/")
rel[is.na(rel)] <- 0

crit1 <- rowSums(rel > 0.0005) >= 3
crit2 <- rowSums(rel > 0.005)  >= 1
keep_taxa <- names(which(crit1 | crit2))

ps_filt <- prune_taxa(keep_taxa, ps)
cat("After ASV abundance pruning:", ntaxa(ps_filt), "ASVs,", nsamples(ps_filt), "samples\n")

# --------------------- Export filtered ASV set ---------------------
picrust_inputs_dir <- file.path(out_dir, "picrust_inputs")
dir.create(picrust_inputs_dir, recursive = TRUE, showWarnings = FALSE)

# ASV table (rows = ASV, cols = samples) for downstream tools (PICRUSt2)
asv_mat <- as(otu_table(ps_filt), "matrix")
if (!taxa_are_rows(ps_filt)) asv_mat <- t(asv_mat)
asv_df <- data.frame(ASV = rownames(asv_mat), asv_mat, check.names = FALSE)
write.table(asv_df,
            file = file.path(picrust_inputs_dir, "asv_table_filtered.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Taxonomy for the filtered ASVs
tx_filt <- tax_table(ps_filt, errorIfNULL = FALSE)
if (!is.null(tx_filt)) {
  tx_df <- as.data.frame(as.matrix(tx_filt), stringsAsFactors = FALSE, optional = TRUE)
  tx_df <- tibble::rownames_to_column(tx_df, "ASV")
  write.table(tx_df,
              file = file.path(picrust_inputs_dir, "taxonomy_filtered.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
} else {
  message("[WARN] No taxonomy table present; taxonomy_filtered.tsv not written.")
}

# Representative sequences FASTA
seqs <- refseq(ps_filt, errorIfNULL = FALSE)
if (!is.null(seqs)) {
  Biostrings::writeXStringSet(seqs,
                              filepath = file.path(picrust_inputs_dir, "asv_rep_seqs_filtered.fasta"),
                              compress = FALSE, format = "fasta")
} else {
  message("[WARN] No refseq slot found; asv_rep_seqs_filtered.fasta not written.")
}

# --------------------- Taxonomy inspection plots --------------------
# Relative abundance stacked bars at Phylum/Class/Order
plot_tax_stack <- function(ps_in, rank_wanted, out_prefix) {
  rn <- rank_names(ps_in)
  if (is.null(rn) || length(rn) == 0) {
    message("[WARN] No taxonomy ranks available; skipping tax stack plots.")
    return(invisible(NULL))
  }

  # case-insensitive match (e.g., "phylum" vs "Phylum")
  idx <- match(tolower(rank_wanted), tolower(rn))
  if (is.na(idx)) {
    message(sprintf("[WARN] Rank '%s' not present (available: %s). Skipping.",
                    rank_wanted, paste(rn, collapse = ", ")))
    return(invisible(NULL))
  }
  rank <- rn[idx]

  ps_rank <- tax_glom(ps_in, taxrank = rank, NArm = TRUE)
  ps_rel  <- transform_sample_counts(ps_rank, function(x) x / sum(x))

  df <- psmelt(ps_rel)
  # metadata fallbacks
  if (!"Site" %in% colnames(df)) df$Site <- "NA"
  if (!"Date" %in% colnames(df)) df$Date <- "NA"

  # keep a copy BEFORE collapsing to "Other" for tables
  df_orig <- df

  tax_col <- rank
  # totals across all samples (for selection + exports)
  totals_tbl <- df %>%
    group_by(.data[[tax_col]]) %>%
    summarize(Total = sum(Abundance), .groups = "drop") %>%
    arrange(desc(Total))

  # top 10 by total abundance, rest -> Other (for plotting)
  top_tax <- totals_tbl %>%
    slice_head(n = 10) %>%
    pull(.data[[tax_col]])

  df[[tax_col]] <- ifelse(df[[tax_col]] %in% top_tax, df[[tax_col]], "Other")

  # aggregate by Site and Date for cleaner bars
  df_summary <- df %>%
    group_by(Site, Date, .data[[tax_col]]) %>%
    summarize(Abundance = sum(Abundance), .groups = "drop")

  # build two orderings: Date->Site and Site->Date
  if (all(!is.na(suppressWarnings(as.Date(df_summary$Date))))) {
    df_summary$Date <- as.Date(df_summary$Date)
  }

  df_date_site <- df_summary %>%
    arrange(Date, Site) %>%
    mutate(Site_Date = paste(Site, Date, sep = "_"),
           Site_Date_Label = if (inherits(Date, "Date")) {
             paste0(format(Date, "%b %d"), "\n[S", Site, "]")
           } else {
             paste0(Date, "\n[S", Site, "]")
           },
           Site_Date = factor(Site_Date, levels = unique(Site_Date)))

  df_site_date <- df_summary %>%
    arrange(Site, Date) %>%
    mutate(
      Date_Label = if (inherits(Date, "Date")) format(Date, "%m-%d-%y") else as.character(Date),
      Site = as.character(Site)
    )

  date_site_labels <- setNames(as.character(df_date_site$Site_Date_Label), as.character(df_date_site$Site_Date))
  date_site_labels <- date_site_labels[!duplicated(names(date_site_labels))]

  # earthy palette for top taxa + Other
  pal_vals <- c("#8c510a", "#bf812d", "#dfc27d", "#f6e8c3", "#c7eae5",
                "#80cdc1", "#35978f", "#01665e", "#5aae61", "#1b7837", "#d9ef8b")
  n_need <- length(unique(df_summary[[tax_col]]))
  if (n_need > length(pal_vals)) {
    pal_vals <- grDevices::colorRampPalette(pal_vals)(n_need)
  } else {
    pal_vals <- pal_vals[seq_len(n_need)]
  }

  p_date_site <- ggplot(df_date_site, aes(x = Site_Date, y = Abundance, fill = .data[[tax_col]])) +
    geom_col(width = 0.9) +
    scale_x_discrete(labels = date_site_labels) +
    scale_y_continuous(labels = label_percent(accuracy = 1)) +
    scale_fill_manual(values = pal_vals, name = rank_wanted) +
    labs(title = NULL, y = "Relative abundance", x = "Date [Site]") +
    guides(fill = guide_legend(ncol = 1, byrow = TRUE)) +
    theme_pub(base_size = 24, rotate_x = TRUE, x_angle = 90) +
    theme(axis.text.x = element_text(size = plot_text_size, lineheight = 0.95, margin = margin(t = 6), family = "Times New Roman"))

  site_levels <- unique(df_site_date$Site)
  site_plots <- lapply(seq_along(site_levels), function(i) {
    site_id <- site_levels[[i]]
    df_one <- df_site_date %>%
      filter(Site == site_id) %>%
      mutate(Date_Label = factor(Date_Label, levels = unique(Date_Label)))

    ggplot(df_one, aes(x = Date_Label, y = Abundance, fill = .data[[tax_col]])) +
      geom_col(width = 0.9) +
      scale_y_continuous(labels = label_percent(accuracy = 1), expand = expansion(mult = c(0, 0.02))) +
      scale_fill_manual(values = pal_vals, name = rank_wanted) +
      labs(x = if (i == length(site_levels)) "Date" else NULL,
           y = "Relative abundance") +
      guides(fill = guide_legend(
        ncol = 2,
        byrow = TRUE,
        keywidth = grid::unit(1.8, "lines"),
        keyheight = grid::unit(1.6, "lines")
      )) +
      theme_pub(base_size = 24, rotate_x = TRUE, x_angle = 90,
                legend_position = if (i == 1) "bottom" else "none") +
      theme(
        axis.text.x = element_text(
          size = plot_text_size,
          angle = 90,
          hjust = 0.5,
          vjust = 0.5,
          lineheight = 0.9,
          margin = margin(t = 8)
        ),
        axis.title.x = element_text(size = plot_title_size, margin = margin(t = 10), face = "bold", family = "Times New Roman"),
        axis.title.y = element_text(size = plot_title_size, face = "bold", family = "Times New Roman"),
        axis.text.y = element_text(size = plot_text_size, family = "Times New Roman"),
        plot.subtitle = element_text(size = plot_title_size, face = "bold", hjust = 0, family = "Times New Roman"),
        legend.text = element_text(size = plot_text_size, margin = margin(l = 6, r = 20), family = "Times New Roman"),
        legend.title = element_text(size = plot_title_size, face = "bold", family = "Times New Roman"),
        legend.box.margin = margin(10, 10, 10, 10),
        legend.box = "vertical",
        legend.key.width = grid::unit(1.8, "lines"),
        legend.key.height = grid::unit(1.6, "lines"),
        legend.spacing.x = grid::unit(4.0, "lines"),
        legend.spacing.y = grid::unit(1.0, "lines"),
        legend.margin = margin(8, 8, 8, 8),
        plot.margin = margin(14, 20, 10, 20)
      ) +
      labs(subtitle = paste0("[Site ", site_id, "]"))
  })

  p_site_date <- ggpubr::ggarrange(
    plotlist = site_plots,
    ncol = 1,
    nrow = length(site_plots),
    align = "v",
    heights = rep(1, length(site_plots)),
    common.legend = TRUE,
    legend = "bottom"
  )

  save_pub_plot(file.path(fig_dir, paste0(out_prefix, "_", rank_wanted, "_date_site")),
                p_date_site, width = 18, height = 8)
  save_pub_plot(file.path(fig_dir, paste0(out_prefix, "_", rank_wanted, "_site_date")),
                p_site_date, width = 22, height = 24)

  # Summary tables: top taxa + Other by Site and by Date
  meta_cols <- intersect(c("Sample", "Site", "Date"), colnames(df_orig))
  meta_df <- df_orig %>%
    select(all_of(meta_cols)) %>%
    distinct()

  # base per-sample (all taxa, no "Other" collapse)
  tab_sample <- df_orig %>%
    group_by(Sample, .data[[tax_col]]) %>%
    summarize(Abundance = sum(Abundance), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = .data[[tax_col]], values_from = Abundance, values_fill = 0) %>%
    left_join(meta_df, by = "Sample") %>%
    relocate(all_of(meta_cols), .before = everything())

  write.table(tab_sample,
              file.path(tax_summary_dir, paste0("tax_summary_", rank_wanted, "_per_sample.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  # helper to write per-sample tables given a set of taxa
  write_tax_table <- function(taxa_set, suffix) {
    taxa_set <- setdiff(taxa_set, "Other")
    if (length(taxa_set) == 0) return(invisible(NULL))
    tab_out <- tab_sample %>%
      select(any_of(meta_cols), any_of(taxa_set))
    write.table(
      tab_out,
      file.path(tax_summary_dir, paste0("tax_summary_", rank_wanted, "_", suffix, "_per_sample.tsv")),
      sep = "\t", quote = FALSE, row.names = FALSE
    )
  }

  # 1) Top 10 by total abundance (selection only; values stay per sample)
  tax_set_total <- totals_tbl %>% slice_head(n = 10) %>% pull(.data[[tax_col]])
  write_tax_table(tax_set_total, "top10_total")

  # Per-sample ranking (no prior collapse)
  rank_df <- df_orig %>%
    group_by(Sample) %>%
    arrange(desc(Abundance), .by_group = TRUE) %>%
    mutate(rank = dplyr::row_number()) %>%
    ungroup()

  # 2) Rank-frequency top 10 (core-like: most often high per sample)
  rankfreq_tbl <- rank_df %>%
    group_by(.data[[tax_col]]) %>%
    summarize(
      rank1_count = sum(rank == 1),
      top10_count = sum(rank <= 10),
      total_abundance = sum(Abundance),
      .groups = "drop"
    ) %>%
    arrange(desc(rank1_count), desc(top10_count), desc(total_abundance))
  tax_set_rankfreq <- rankfreq_tbl %>% slice_head(n = 10) %>% pull(.data[[tax_col]])
  write_tax_table(tax_set_rankfreq, "top10_rankfreq")

  # 3) Union of per-sample top 10 taxa (can exceed 10)
  union_set <- rank_df %>%
    filter(rank <= 10) %>%
    distinct(.data[[tax_col]]) %>%
    pull(.data[[tax_col]])
  write_tax_table(union_set, "top10_union")

  # ASV-level per-sample table restricted to top 10 phyla (for downstream lineage counts)
  if (rank_wanted == "Phylum" && length(top_tax) > 0) {
    ps_asv_rel <- transform_sample_counts(ps_in, function(x) x / sum(x))
    asv_df <- psmelt(ps_asv_rel)
    tax_cols_present <- intersect(rank_names(ps_in), colnames(asv_df))
    phylum_col <- tax_cols_present[tolower(tax_cols_present) == "phylum"][1]
    meta_cols_asv <- intersect(c("Sample", "Site", "Date"), colnames(asv_df))
    if (!is.na(phylum_col)) {
      asv_out <- asv_df %>%
        filter(.data[[phylum_col]] %in% top_tax) %>%
        select(c(meta_cols_asv, OTU, Abundance, all_of(tax_cols_present)))

      write.table(
        asv_out,
        file.path(tax_summary_dir, "tax_summary_Phylum_top10_ASV_per_sample.tsv"),
        sep = "\t", quote = FALSE, row.names = FALSE
      )
    } else {
      warning("Phylum column not found for ASV-level export; skipping tax_summary_Phylum_top10_ASV_per_sample.tsv")
    }
  }

  invisible(list(date_site = p_date_site, site_date = p_site_date, top_taxa = top_tax))
}

# These are your Methods inspection plots
plot_tax_stack(ps_filt, "Phylum", "taxa_inspect")
plot_tax_stack(ps_filt, "Class",  "taxa_inspect")
plot_tax_stack(ps_filt, "Order",  "taxa_inspect")

# --------------------------------------------------------------------
# Alpha diversity (MATCHES METHODS)
# - estimate_richness for Observed + Shannon
# - estimate_pd for phylogenetic diversity (if available), else picante fallback
# --------------------------------------------------------------------
alpha_df <- phyloseq::estimate_richness(ps_filt, measures = c("Observed", "Shannon")) %>%
  tibble::rownames_to_column("SampleID")

# PD: prefer phyloseq::estimate_pd if it exists
has_estimate_pd <- "estimate_pd" %in% getNamespaceExports("phyloseq")

if (has_estimate_pd) {
  message("Using phyloseq::estimate_pd() for PD (methods-consistent).")
  pd_df <- phyloseq::estimate_pd(ps_filt) %>%
    tibble::rownames_to_column("SampleID")
  # try common column names: PD / Faith_PD
  if ("PD" %in% colnames(pd_df)) {
    alpha_df <- left_join(alpha_df, pd_df %>% select(SampleID, Faith_PD = PD), by = "SampleID")
  } else if ("Faith_PD" %in% colnames(pd_df)) {
    alpha_df <- left_join(alpha_df, pd_df %>% select(SampleID, Faith_PD), by = "SampleID")
  } else {
    stop("phyloseq::estimate_pd() returned unexpected columns; inspect pd_df.")
  }
} else {
  message("phyloseq::estimate_pd() not found; using picante::pd() fallback (tree required).")
  tr <- phy_tree(ps_filt, errorIfNULL = FALSE)
  if (is.null(tr)) stop("No phy_tree found; PD requires a tree.")
  if (!ape::is.rooted(tr)) tr <- ape::root(tr, outgroup = tr$tip.label[1], resolve.root = TRUE)

  otu_pd <- as(otu_table(ps_filt), "matrix")
  if (taxa_are_rows(ps_filt)) otu_pd <- t(otu_pd)  # picante expects samples x taxa

  keep_tips <- intersect(colnames(otu_pd), tr$tip.label)
  otu_pd <- otu_pd[, keep_tips, drop = FALSE]
  tr <- ape::keep.tip(tr, keep_tips)

  pd_res <- picante::pd(otu_pd, tr, include.root = TRUE)
  alpha_df$Faith_PD <- pd_res$PD
}

# Join metadata safely (works even if sample_data is not a plain data.frame)
md <- data.frame(sample_data(ps_filt), check.names = FALSE)
md$.__SampleKey__ <- rownames(md)

# If metadata already has SampleID, rename it with base R to avoid collisions
if ("SampleID" %in% colnames(md)) {
  colnames(md)[colnames(md) == "SampleID"] <- "SampleID_meta"
}

alpha_df <- dplyr::left_join(
  alpha_df,
  md,
  by = c("SampleID" = ".__SampleKey__")
)

alpha_df$.__SampleKey__ <- NULL

# Ensure Season exists (derive from Date if missing)
if (!"Season" %in% colnames(alpha_df)) {
  if ("Date" %in% colnames(alpha_df)) {
    alpha_df$Season <- "NA"
    alpha_df$Season <- ifelse(grepl("-12-|-01-|-02-", alpha_df$Date), "Winter", alpha_df$Season)
    alpha_df$Season <- ifelse(grepl("-03-|-04-|-05-", alpha_df$Date), "Spring", alpha_df$Season)
    alpha_df$Season <- ifelse(grepl("-06-|-07-|-08-", alpha_df$Date), "Summer", alpha_df$Season)
    alpha_df$Season <- ifelse(grepl("-09-|-10-|-11-", alpha_df$Date), "Fall",   alpha_df$Season)
  } else {
    alpha_df$Season <- "NA"
  }
}

# --------------------- PD boxplot + stats (Site) --------------------
xcol <- "Site"

p_pd <- ggplot(alpha_df, aes(x = .data[[xcol]], y = Faith_PD)) +
  geom_boxplot(outlier.shape = NA, color = "black", linewidth = 0.8, median.linewidth = 0.8) +
  geom_jitter(width = 0.15, alpha = 0.6, size = 1.8) +
  labs(x = xcol, y = "Faith's PD", title = NULL) +
  theme_pub(base_size = 22, rotate_x = TRUE) +
  theme(
    axis.text.x = element_text(size = plot_text_size, angle = 45, hjust = 1, vjust = 1, color = "black"),
    axis.text.y = element_text(size = plot_text_size, color = "black"),
    axis.title = element_text(size = plot_title_size, face = "bold", color = "black")
  )

save_pub_plot(file.path(out_dir, "alpha_faith_pd_box"), p_pd, width = 10, height = 8)

# Methods stats: Kruskal-Wallis + pairwise Wilcoxon (BH) on PD by Site
pd_stats_df <- alpha_df %>%
  filter(!is.na(.data[[xcol]]), !is.na(Faith_PD)) %>%
  mutate(Site = factor(.data[[xcol]]))

kw_pd <- kruskal_test(pd_stats_df, Faith_PD ~ Site)
pw_pd <- pairwise_wilcox_test(pd_stats_df, Faith_PD ~ Site, p.adjust.method = "BH")

kw_pd_label <- sprintf("Kruskal-Wallis p = %s", format(kw_pd$p, digits = 3, scientific = TRUE))
p_pd <- p_pd +
  annotate("text", x = Inf, y = -Inf, label = kw_pd_label,
           hjust = 1.03, vjust = -0.5, size = plot_annot_size, color = "black", family = "Times New Roman")

write.table(kw_pd, file.path(out_dir, "faith_pd_kruskal_wallis.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(pw_pd, file.path(out_dir, "faith_pd_pairwise_wilcox_BH.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# --------------------- Shannon plots (keep yours) -------------------
# NOTE: Do NOT recompute alpha_df again (your old script overwrote it).
# We’ll reuse the Shannon already in alpha_df computed on counts.
# If you truly want Shannon on relative abundances, it’s identical to counts-based Shannon
# up to a constant scaling; phyloseq computes using proportions internally.

make_comparisons <- function(levels_vec) {
  levs <- as.character(levels_vec)
  if (length(levs) < 2) return(list())
  combn(levs, 2, simplify = FALSE)
}

.make_group_palette <- function(levels_chr) {
  lv <- as.character(levels_chr); n <- length(lv)
  if ("NM" %in% lv) {
    others <- setdiff(lv, "NM"); k <- length(others)
    cols_others <- if (k <= 8) brewer.pal(max(3, k), "Dark2")[seq_len(k)] else hue_pal()(k)
    pal <- setNames(rep(NA_character_, n), lv)
    pal[names(pal) == "NM"] <- "gray80"
    pal[others] <- cols_others
    pal
  } else {
    cols <- if (n <= 8) brewer.pal(max(3, n), "Dark2")[seq_len(n)] else hue_pal()(n)
    setNames(cols, lv)
  }
}

plot_shannon_by <- function(data, group_var, out_dir,
                            min_n_per_level = 3,
                            palette_map = NULL,
                            show_global_kw = TRUE) {

  stopifnot(all(c("Shannon", group_var) %in% colnames(data)))
  data <- data %>% mutate(.Group = factor(.data[[group_var]]))
  keep_levels <- names(which(table(data$.Group) >= min_n_per_level))
  data <- data %>% filter(.Group %in% keep_levels) %>% droplevels()
  if (nlevels(data$.Group) < 2) {
    message(sprintf("[INFO] '%s' has < 2 levels after filtering; skipping.", group_var))
    return(invisible(NULL))
  }

  if (!is.null(palette_map)) {
    missing_lv <- setdiff(levels(data$.Group), names(palette_map))
    if (length(missing_lv)) stop(sprintf("palette_map missing levels: %s", paste(missing_lv, collapse = ", ")))
    pal <- palette_map[levels(data$.Group)]
  } else {
    pal <- .make_group_palette(levels(data$.Group))
  }

  comps_all <- pairwise_wilcox_test(data, Shannon ~ .Group, p.adjust.method = "BH", detailed = TRUE) %>%
    mutate(p.adj.signif = p_format(p.adj, stars.only = TRUE))

  comps_sig <- comps_all %>% filter(is.finite(p.adj), p.adj < 0.05)

  kw_subtitle <- NULL
  if (show_global_kw) {
    kw <- kruskal_test(data, Shannon ~ .Group)
    kw_subtitle <- sprintf("Kruskal-Wallis p = %s", format(kw$p, digits = 3, scientific = TRUE))
  }

  base_size <- 26
  p <- ggplot(data, aes(x = .Group, y = Shannon, fill = .Group, color = .Group)) +
    geom_boxplot(width = 0.7, alpha = 0.9, outlier.shape = NA, linewidth = 0.8, color = "black", median.linewidth = 0.8) +
    geom_jitter(width = 0.12, height = 0, size = 2.6, alpha = 0.85,
                shape = 21, stroke = 0.6, fill = "white") +
    scale_fill_manual(values = pal, guide = "none") +
    scale_color_manual(values = pal, guide = "none") +
    labs(x = group_var, y = "Shannon diversity", title = NULL, subtitle = NULL) +
    theme_pub(base_size = base_size, rotate_x = FALSE) +
    theme(
      axis.text.x = element_text(size = plot_text_size, color = "black"),
      axis.text.y = element_text(size = plot_text_size, color = "black"),
      axis.title = element_text(size = plot_title_size, face = "bold", color = "black")
    )

  y_top <- max(data$Shannon, na.rm = TRUE)
  step  <- if (is.finite(y_top)) max(0.3, y_top * 0.12) else 1
  if (nrow(comps_sig) > 0) {
    comps_sig <- comps_sig %>%
      arrange(p.adj) %>%
      mutate(
        group1 = factor(group1, levels = levels(data$.Group)),
        group2 = factor(group2, levels = levels(data$.Group)),
        y.position = y_top + seq_len(n()) * step
      )

    p <- p + stat_pvalue_manual(
      comps_sig,
      label = "p.adj.signif",
      tip.length = 0.01, size = plot_annot_size, bracket.size = 0.6, step.increase = 0,
      family = "Times New Roman",
      xmin = "group1", xmax = "group2", y.position = "y.position"
    )
  }

  y_lim <- if (nrow(comps_sig) > 0) max(comps_sig$y.position) + step*0.6 else y_top + step
  p <- p + coord_cartesian(ylim = c(0, y_lim), clip = "on")

  if (!is.null(kw_subtitle)) {
    p <- p + annotate("text", x = Inf, y = -Inf, label = kw_subtitle,
                      hjust = 1.03, vjust = -0.5, size = plot_annot_size, color = "black", family = "Times New Roman")
  }

  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out_stub <- file.path(out_dir, sprintf("shannon_by_%s_boxplots", group_var))
  save_pub_plot(out_stub, p, width = 11, height = 8.75)
  out_pdf <- paste0(out_stub, ".pdf")
  message(sprintf("[OK] Saved: %s", out_pdf))
  p
}

plot_observed_by <- function(data, group_var, out_dir,
                             min_n_per_level = 3,
                             palette_map = NULL,
                             show_global_kw = TRUE) {

  stopifnot(all(c("Observed", group_var) %in% colnames(data)))
  data <- data %>% mutate(.Group = factor(.data[[group_var]]))
  keep_levels <- names(which(table(data$.Group) >= min_n_per_level))
  data <- data %>% filter(.Group %in% keep_levels) %>% droplevels()
  if (nlevels(data$.Group) < 2) {
    message(sprintf("[INFO] '%s' has < 2 levels after filtering; skipping Observed.", group_var))
    return(invisible(NULL))
  }

  if (!is.null(palette_map)) {
    missing_lv <- setdiff(levels(data$.Group), names(palette_map))
    if (length(missing_lv)) stop(sprintf("palette_map missing levels: %s", paste(missing_lv, collapse = ", ")))
    pal <- palette_map[levels(data$.Group)]
  } else {
    pal <- .make_group_palette(levels(data$.Group))
  }

  comps_all <- pairwise_wilcox_test(data, Observed ~ .Group, p.adjust.method = "BH", detailed = TRUE) %>%
    mutate(p.adj.signif = p_format(p.adj, stars.only = TRUE))
  comps_sig <- comps_all %>% filter(is.finite(p.adj), p.adj < 0.05)

  kw_subtitle <- NULL
  if (show_global_kw) {
    kw <- kruskal_test(data, Observed ~ .Group)
    kw_subtitle <- sprintf("Kruskal-Wallis p = %s", format(kw$p, digits = 3, scientific = TRUE))
  }

  base_size <- 26
  p <- ggplot(data, aes(x = .Group, y = Observed, fill = .Group, color = .Group)) +
    geom_boxplot(width = 0.7, alpha = 0.9, outlier.shape = NA, linewidth = 0.8, color = "black", median.linewidth = 0.8) +
    geom_jitter(width = 0.12, height = 0, size = 2.6, alpha = 0.85,
                shape = 21, stroke = 0.6, fill = "white") +
    scale_fill_manual(values = pal, guide = "none") +
    scale_color_manual(values = pal, guide = "none") +
    labs(x = group_var, y = "Observed richness", title = NULL, subtitle = NULL) +
    theme_pub(base_size = base_size, rotate_x = FALSE) +
    theme(
      axis.text.x = element_text(size = plot_text_size, color = "black"),
      axis.text.y = element_text(size = plot_text_size, color = "black"),
      axis.title = element_text(size = plot_title_size, face = "bold", color = "black")
    )

  y_top <- max(data$Observed, na.rm = TRUE)
  step  <- if (is.finite(y_top)) max(0.3, y_top * 0.12) else 1
  if (nrow(comps_sig) > 0) {
    comps_sig <- comps_sig %>%
      arrange(p.adj) %>%
      mutate(
        group1 = factor(group1, levels = levels(data$.Group)),
        group2 = factor(group2, levels = levels(data$.Group)),
        y.position = y_top + seq_len(n()) * step
      )

    p <- p + stat_pvalue_manual(
      comps_sig,
      label = "p.adj.signif",
      tip.length = 0.01, size = plot_annot_size, bracket.size = 0.6, step.increase = 0,
      family = "Times New Roman",
      xmin = "group1", xmax = "group2", y.position = "y.position"
    )
  }

  y_lim <- if (nrow(comps_sig) > 0) max(comps_sig$y.position) + step*0.6 else y_top + step
  p <- p + coord_cartesian(ylim = c(0, y_lim), clip = "on")

  if (!is.null(kw_subtitle)) {
    p <- p + annotate("text", x = Inf, y = -Inf, label = kw_subtitle,
                      hjust = 1.03, vjust = -0.5, size = plot_annot_size, color = "black", family = "Times New Roman")
  }

  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out_stub <- file.path(out_dir, sprintf("observed_by_%s_boxplots", group_var))
  save_pub_plot(out_stub, p, width = 11, height = 8.75)
  out_pdf <- paste0(out_stub, ".pdf")
  message(sprintf("[OK] Saved: %s", out_pdf))
  p
}

plot_pd_by <- function(data, group_var, out_dir,
                       min_n_per_level = 3,
                       palette_map = NULL,
                       show_global_kw = TRUE) {

  stopifnot(all(c("Faith_PD", group_var) %in% colnames(data)))
  data <- data %>% mutate(.Group = factor(.data[[group_var]]))
  keep_levels <- names(which(table(data$.Group) >= min_n_per_level))
  data <- data %>% filter(.Group %in% keep_levels) %>% droplevels()
  if (nlevels(data$.Group) < 2) {
    message(sprintf("[INFO] '%s' has < 2 levels after filtering; skipping PD.", group_var))
    return(invisible(NULL))
  }

  # palette: use provided mapping if given; else deterministic fallback
  if (!is.null(palette_map)) {
    missing_lv <- setdiff(levels(data$.Group), names(palette_map))
    if (length(missing_lv)) {
      stop(sprintf("palette_map missing levels: %s", paste(missing_lv, collapse = ", ")))
    }
    pal <- palette_map[levels(data$.Group)]
  } else {
    pal <- .make_group_palette(levels(data$.Group))
  }

  # pairwise stats (BH)
  comps_all <- pairwise_wilcox_test(
    data, Faith_PD ~ .Group, p.adjust.method = "BH", detailed = TRUE
  ) %>%
    mutate(p.adj.signif = p_format(p.adj, stars.only = TRUE))

  comps_sig <- comps_all %>%
    filter(is.finite(p.adj), p.adj < 0.05)

  # global KW
  kw_subtitle <- NULL
  kw <- NULL
  if (show_global_kw) {
    kw <- kruskal_test(data, Faith_PD ~ .Group)
    kw_subtitle <- sprintf("Kruskal-Wallis p = %s",
                           format(kw$p, digits = 3, scientific = TRUE))
  }

  base_size <- 26
  p <- ggplot(data, aes(x = .Group, y = Faith_PD, fill = .Group, color = .Group)) +
    geom_boxplot(width = 0.7, alpha = 0.9, outlier.shape = NA, linewidth = 0.8, color = "black", median.linewidth = 0.8) +
    geom_jitter(width = 0.12, height = 0, size = 2.6, alpha = 0.85,
                shape = 21, stroke = 0.6, fill = "white") +
    scale_fill_manual(values = pal, guide = "none") +
    scale_color_manual(values = pal, guide = "none") +
    labs(x = group_var, y = "Faith's PD", title = NULL, subtitle = NULL) +
    theme_pub(base_size = base_size, rotate_x = FALSE) +
    theme(
      axis.text.x = element_text(size = plot_text_size, color = "black"),
      axis.text.y = element_text(size = plot_text_size, color = "black"),
      axis.title = element_text(size = plot_title_size, face = "bold", color = "black")
    )

  # brackets (only significant)
  y_top <- max(data$Faith_PD, na.rm = TRUE)
  step  <- if (is.finite(y_top)) max(0.3, y_top * 0.12) else 1
  if (nrow(comps_sig) > 0) {
    comps_sig <- comps_sig %>%
      arrange(p.adj) %>%
      mutate(
        group1 = factor(group1, levels = levels(data$.Group)),
        group2 = factor(group2, levels = levels(data$.Group)),
        y.position = y_top + seq_len(n()) * step
      )

    p <- p + stat_pvalue_manual(
      comps_sig,
      label = "p.adj.signif",
      tip.length = 0.01, size = plot_annot_size, bracket.size = 0.6, step.increase = 0,
      family = "Times New Roman",
      xmin = "group1", xmax = "group2", y.position = "y.position"
    )
  }

  y_lim <- if (nrow(comps_sig) > 0) max(comps_sig$y.position) + step*0.6 else y_top + step
  p <- p + coord_cartesian(ylim = c(0, y_lim), clip = "on")

  if (!is.null(kw_subtitle)) {
    p <- p + annotate("text", x = Inf, y = -Inf, label = kw_subtitle,
                      hjust = 1.03, vjust = -0.5, size = plot_annot_size, color = "black", family = "Times New Roman")
  }

  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out_stub <- file.path(out_dir, sprintf("faithpd_by_%s_boxplots", group_var))
  save_pub_plot(out_stub, p, width = 11, height = 8.75)
  out_pdf <- paste0(out_stub, ".pdf")
  message(sprintf("[OK] Saved: %s", out_pdf))

  # write stats tables
  if (!is.null(kw)) {
    write.table(kw,
                file = file.path(out_dir, sprintf("faithpd_kw_%s.tsv", group_var)),
                sep = "\t", row.names = FALSE, quote = FALSE)
  }
  write.table(comps_all,
              file = file.path(out_dir, sprintf("faithpd_pairwise_%s_BH.tsv", group_var)),
              sep = "\t", row.names = FALSE, quote = FALSE)

  p
}



group_vars <- c("Site", "Season", "Tide_Flow")

flow_colors <- c(
  "flood" = "#1b9e77",
  "high"  = "#1b9e77",
  "ebb"   = "#d95f02",
  "low"   = "#d95f02",
  "NM"    = "#7570b3"
)

season_colors <- c("Spring" = "#66c2a5", "Summer" = "#fc8d62",
                   "Fall" = "#8da0cb", "Winter" = "#e78ac3")


invisible(plot_pd_by(alpha_df, "Tide_Flow", out_dir = fig_dir, palette_map = flow_colors))
invisible(plot_pd_by(alpha_df, "Site",      out_dir = fig_dir, palette_map = c("1"="#66A61E","2"="#7570B3","3"="#E7298A")))
invisible(plot_pd_by(alpha_df, "Season",    out_dir = fig_dir, palette_map = season_colors))

invisible(plot_shannon_by(alpha_df, "Tide_Flow", out_dir = fig_dir, palette_map = flow_colors))
invisible(plot_shannon_by(alpha_df, "Site",      out_dir = fig_dir, palette_map = c("1"="#66A61E","2"="#7570B3","3"="#E7298A")))
invisible(plot_shannon_by(alpha_df, "Season",    out_dir = fig_dir, palette_map = season_colors))
invisible(plot_observed_by(alpha_df, "Tide_Flow", out_dir = fig_dir, palette_map = flow_colors))
invisible(plot_observed_by(alpha_df, "Site",      out_dir = fig_dir, palette_map = c("1"="#66A61E","2"="#7570B3","3"="#E7298A")))
invisible(plot_observed_by(alpha_df, "Season",    out_dir = fig_dir, palette_map = season_colors))

# --------------------- Consolidated alpha-diversity stats ---------------------
metrics <- c("Observed", "Shannon", "Faith_PD")

kw_summary <- list()
pw_summary <- list()

for (m in metrics) {
  for (gv in group_vars) {
    df_sub <- alpha_df %>%
      select(SampleID, all_of(gv), all_of(m)) %>%
      filter(!is.na(.data[[m]]), !is.na(.data[[gv]]))
    if (nrow(df_sub) == 0) next
    df_sub$.Group <- factor(df_sub[[gv]])
    if (nlevels(df_sub$.Group) < 2) next

    kw <- kruskal_test(df_sub, formula = as.formula(paste(m, "~ .Group")))
    kw_summary[[length(kw_summary) + 1]] <- data.frame(
      Metric = m,
      Grouping = gv,
      n_levels = nlevels(df_sub$.Group),
      n_samples = nrow(df_sub),
      statistic = kw$statistic,
      p_value = kw$p,
      stringsAsFactors = FALSE
    )

    pw <- pairwise_wilcox_test(df_sub, formula = as.formula(paste(m, "~ .Group")),
                               p.adjust.method = "BH", detailed = TRUE)
    if (nrow(pw) > 0) {
      pw_summary[[length(pw_summary) + 1]] <- pw %>%
        mutate(Metric = m, Grouping = gv) %>%
        select(Metric, Grouping, group1, group2, n1, n2, p, p.adj, p.adj.signif, method)
    }
  }
}

kw_tbl <- if (length(kw_summary)) bind_rows(kw_summary) else data.frame()
pw_tbl <- if (length(pw_summary)) bind_rows(pw_summary) else data.frame()

if (nrow(kw_tbl) > 0) {
  write.table(kw_tbl,
              file.path(out_dir, "alpha_diversity_stats_kw.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
}
if (nrow(pw_tbl) > 0) {
  write.table(pw_tbl,
              file.path(out_dir, "alpha_diversity_stats_pairwise.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
}

alpha_out <- alpha_df %>% select(SampleID, Shannon, Observed, Faith_PD, all_of(group_vars))
write.table(alpha_out, file.path(fig_dir, "alpha_per_sample.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

message("Done.")
