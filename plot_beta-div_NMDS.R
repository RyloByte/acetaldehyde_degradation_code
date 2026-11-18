# results/beta_diversity/bray_mds_plots_clean.R
suppressPackageStartupMessages({
  library(ggplot2)
  library(vegan)
  library(phyloseq)
  library(dplyr)
  library(tidyr)
  library(ggrepel)
  library(grid)     # for unit()
  library(cowplot)
  library(ggdendro)
})

font_cache_dir <- file.path(tempdir(), "fontconfig-cache")
dir.create(font_cache_dir, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(XDG_CACHE_HOME = font_cache_dir)
options(bitmapType = "cairo")

# ----------------------------- Config ------------------------------
results_dir <- normalizePath("../results", mustWork = TRUE)
setwd(results_dir)

out_dir <- "./beta_diversity"
fig_dir <- file.path(out_dir, "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
message("[run] plot_beta-div_NMDS start")
plot_family <- "Times New Roman"
plot_text_size <- 26
plot_title_size <- 28
plot_annot_size <- 8
mds_text_pt <- plot_text_size * 2
mds_title_pt <- plot_title_size * 2
mds_text_size <- mds_text_pt / ggplot2::.pt
mds_point_size <- 12
mds_site_legend_size <- 7
mds_fill_legend_size <- 10

save_plot_triplet <- function(path_stub, plot_obj, width, height, dpi = 300, units = "in") {
  agg_png <- function(filename, width, height, units, dpi = 300, ...) {
    ragg::agg_png(filename = filename, width = width, height = height, units = units, res = dpi, ...)
  }
  agg_jpeg <- function(filename, width, height, units, dpi = 300, ...) {
    ragg::agg_jpeg(filename = filename, width = width, height = height, units = units, res = dpi, quality = 100, ...)
  }
  ggsave(paste0(path_stub, ".pdf"), plot_obj, width = width, height = height, units = units,
         device = grDevices::cairo_pdf)
  ggsave(paste0(path_stub, ".png"), plot_obj, width = width, height = height, units = units, dpi = dpi,
         device = agg_png)
  ggsave(paste0(path_stub, ".jpg"), plot_obj, width = width, height = height, units = units, dpi = dpi,
         device = agg_jpeg)
}

save_base_plot_triplet <- function(path_stub, width, height, draw_fn, dpi = 300) {
  grDevices::cairo_pdf(paste0(path_stub, ".pdf"), width = width, height = height, family = plot_family)
  draw_fn()
  dev.off()

  ragg::agg_png(paste0(path_stub, ".png"), width = width, height = height, units = "in", res = dpi)
  draw_fn()
  dev.off()

  ragg::agg_jpeg(paste0(path_stub, ".jpg"), width = width, height = height, units = "in", res = dpi,
                 quality = 100)
  draw_fn()
  dev.off()
}

client_ps <- readRDS(file.path(results_dir, "phyloseq_dump", "phyloseq_rebuilt.rds"))

# --------------------- Taxonomy harmonization ----------------------
# Drop 'species' if present and all NA (to avoid downstream noise)
tx <- tax_table(client_ps)
cn <- tolower(colnames(tx))
if ("species" %in% cn) {
  i <- which(cn == "species")
  if (all(is.na(tx[, i]))) {
    tx <- tx[, -i, drop = FALSE]
    tax_table(client_ps) <- tx
    cat("Removed 'species' (all NA)\n")
  }
}

# ---- prune samples on phyloseq before making comm/meta ----
drop_ids <- c("WA5971","WA5972","WA5973","WA5974","WA5975","WA5976","WA5977","WA5978","WA5979","WA5980","WA5981","WA5982","WA5983","WA5984","WA5985")
ps_counts <- prune_samples(!(sample_names(client_ps) %in% drop_ids), client_ps)

# Relative-abundance view for filtering thresholds (same as your pipeline)
ps_rel <- transform_sample_counts(ps_counts, function(x) {
  s <- sum(x); if (s == 0) x else x / s
})

# ASV keep rule: present >0.0005 in >=3 samples OR max >=0.005
ps_filtered_rel <- filter_taxa(
  ps_rel, function(x) { sum(x > 0.0005) >= 3 | max(x) >= 0.005 }, prune = TRUE
)

# Subset COUNTS to the filtered ASVs (beta uses counts/proportions, not CLR)
filtered_asvs <- taxa_names(ps_filtered_rel)
ps_final <- prune_taxa(filtered_asvs, ps_counts)

cat("Final dataset (no rarefaction):", ntaxa(ps_final), "ASVs,", nsamples(ps_final), "samples\n")

# ------------------------- GLOBAL SAMPLE ORDER, METADATA, TOP ASVs -------------------------
otu_asv <- as(otu_table(ps_final), "matrix")
if (taxa_are_rows(ps_final)) otu_asv <- t(otu_asv)  # rows = samples
bc_samples_asv <- vegdist(otu_asv, method = "bray")
hc_samples_global <- hclust(bc_samples_asv, method = "average")
sample_order_global <- rownames(otu_asv)[hc_samples_global$order]

# Community + metadata
comm <- as.data.frame(t(as(otu_table(client_ps), "matrix")))
comm$sample.names <- rownames(comm)

meta <- as.data.frame(as.matrix(sample_data(client_ps)))
meta$sample.names <- rownames(meta)
meta[is.na(meta)] <- "NM"

# Clean/collapse metadata values
meta$Tide_Flow <- gsub(" ", "", meta$Tide_Flow)
meta$Tide_Flow <- gsub("fllod", "flood", meta$Tide_Flow)
meta$Tide_Flow <- ifelse(meta$Tide_Flow == "low", "ebb", meta$Tide_Flow)
meta$Tide_Flow <- ifelse(meta$Tide_Flow == "high", "flood", meta$Tide_Flow)

meta$Date <- as.Date(meta$Date, format = "%Y-%m-%d")
meta$Season <- "NA"
meta$Season[grepl("-12-|-01-|-02-", meta$Date)] <- "Winter"
meta$Season[grepl("-03-|-04-|-05-", meta$Date)] <- "Spring"
meta$Season[grepl("-06-|-07-|-08-", meta$Date)] <- "Summer"
meta$Season[grepl("-09-|-10-|-11-", meta$Date)] <- "Fall"

# Align, drop any weird “t” in site if present
meta$Site <- gsub("t", "", meta$Site)

# Merge
dat <- inner_join(meta, comm, by = "sample.names")
rownames(dat) <- dat$sample.names

# Split back
meta_df <- dat[, colnames(meta), drop = FALSE]
data_df <- dat[, setdiff(colnames(dat), colnames(meta)), drop = FALSE]

# Factor levels
flow_levels <- c("flood","ebb","NM")
season_levels <- c("Spring","Summer","Fall","Winter")
site_shapes <- c("1"=21, "2"=22, "3"=23)
meta_df$Site       <- factor(meta_df$Site, levels = c("1","2","3"))
meta_df$Tide_Flow  <- factor(meta_df$Tide_Flow, levels = flow_levels)
meta_df$Season     <- factor(meta_df$Season, levels = season_levels)

meta_sub_global <- meta_df[sample_order_global, , drop = FALSE]
label_vec_global <- paste(meta_sub_global$Site, meta_sub_global$Season, meta_sub_global$Date, meta_sub_global$sample.names, sep = "_")
label_map_global <- setNames(label_vec_global, meta_sub_global$sample.names)
sample_order_global <- label_vec_global

# Top ASVs = union of per-sample top 5 (ASV level)
rel_asv <- sweep(otu_asv, 1, rowSums(otu_asv), FUN = "/")
rel_asv[is.na(rel_asv)] <- 0
top_asvs_list <- apply(rel_asv, 1, function(x) names(sort(x, decreasing = TRUE)[seq_len(min(5, length(x)))]))
top_asvs_union <- unique(unlist(top_asvs_list))

# Phylum palette map (global, consistent across ranks)
tax_all <- as.data.frame(tax_table(ps_final))
phyla_all <- sort(unique(tax_all$Phylum))
phyla_all <- phyla_all[!is.na(phyla_all)]
base_pal <- c("#8c510a", "#bf812d", "#dfc27d", "#f6e8c3", "#c7eae5",
              "#80cdc1", "#35978f", "#01665e", "#5aae61", "#1b7837", "#d9ef8b")
phylum_palette_global <- setNames(rep(base_pal, length.out = length(phyla_all)), phyla_all)
other_col <- "#d3d3d3"

# ------------------------- GLOBAL SAMPLE ORDER & TOP ASVs -------------------------
otu_asv <- as(otu_table(ps_final), "matrix")
if (taxa_are_rows(ps_final)) otu_asv <- t(otu_asv)  # rows = samples
bc_samples_asv <- vegdist(otu_asv, method = "bray")
hc_samples_global <- hclust(bc_samples_asv, method = "average")
sample_order_global <- rownames(otu_asv)[hc_samples_global$order]
meta_sub_global <- meta_df[sample_order_global, , drop = FALSE]
label_vec_global <- paste(meta_sub_global$Site, meta_sub_global$Season, meta_sub_global$Date, meta_sub_global$sample.names, sep = "_")
label_map_global <- setNames(label_vec_global, meta_sub_global$sample.names)
sample_order_global <- label_vec_global

# Top ASVs = union of per-sample top 5 (ASV level)
rel_asv <- sweep(otu_asv, 1, rowSums(otu_asv), FUN = "/")
rel_asv[is.na(rel_asv)] <- 0
top_asvs_list <- apply(rel_asv, 1, function(x) names(sort(x, decreasing = TRUE)[seq_len(min(5, length(x)))]))
top_asvs_union <- unique(unlist(top_asvs_list))

# ------------------------- GLOBAL SAMPLE ORDER & TOP ASVs -------------------------
otu_asv <- as(otu_table(ps_final), "matrix")
if (taxa_are_rows(ps_final)) otu_asv <- t(otu_asv)  # rows = samples
bc_samples_asv <- vegdist(otu_asv, method = "bray")
hc_samples_global <- hclust(bc_samples_asv, method = "average")
sample_order_global <- rownames(otu_asv)[hc_samples_global$order]
meta_sub_global <- meta_df[sample_order_global, , drop = FALSE]
label_vec_global <- paste(meta_sub_global$Site, meta_sub_global$Season, meta_sub_global$Date, meta_sub_global$sample.names, sep = "_")
label_map_global <- setNames(label_vec_global, meta_sub_global$sample.names)
sample_order_global <- label_vec_global

# Top ASVs = union of per-sample top 5 (ASV level)
rel_asv <- sweep(otu_asv, 1, rowSums(otu_asv), FUN = "/")
rel_asv[is.na(rel_asv)] <- 0
top_asvs_list <- apply(rel_asv, 1, function(x) names(sort(x, decreasing = TRUE)[seq_len(min(5, length(x)))]))
top_asvs_union <- unique(unlist(top_asvs_list))

# ------------------------- DIST & MDS -------------------------
BC_dist <- vegdist(data_df, method = "bray", na.rm = TRUE)

# Classical MDS (PCoA-like); you can swap to vegan::metaMDS if desired
mds <- cmdscale(BC_dist, eig = TRUE, k = 2)
mds_coords <- as.data.frame(mds$points)
colnames(mds_coords) <- c("Dim1", "Dim2")
mds_coords$sample.names <- rownames(mds_coords)

mds_coords <- left_join(mds_coords, meta_df, by = "sample.names")
mds_coords$label <- paste0(mds_coords$sample.names, " (", mds_coords$Sample_Num, ")")
mds_eigs <- mds$eig
mds_var <- mds_eigs / sum(mds_eigs[mds_eigs > 0])
mds_var_pct <- round(mds_var[1:2] * 100, 1)

# ------------------------- PLOT HELPERS -------------------------
# Compute nice limits with padding so ellipses/text don’t clip
pad_limits <- function(x, mult = 0.08) {
  r <- range(x, na.rm = TRUE)
  span <- diff(r)
  if (span == 0) span <- abs(r[1]) + 1
  r + c(-1, 1) * span * mult
}

xlim_pad <- pad_limits(mds_coords$Dim1, mult = 0.3)
ylim_pad <- pad_limits(mds_coords$Dim2, mult = 0.3)
base_theme <- theme_minimal(base_size = mds_text_pt, base_family = plot_family) +
  theme(
    text = element_text(family = plot_family),
    legend.position = "bottom",
    legend.key.height = unit(1.2, "cm"),
    legend.key.width  = unit(3.0, "cm"),
    legend.spacing.x = unit(0.9, "cm"),
    legend.spacing.y = unit(0.35, "cm"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    axis.text = element_text(color = "black", size = mds_text_pt, family = plot_family, lineheight = 1.08, margin = margin(6, 6, 6, 6)),
    axis.title = element_text(face = "bold", size = mds_title_pt, family = plot_family, lineheight = 1.05, margin = margin(14, 14, 14, 14)),
    legend.text = element_text(size = mds_text_pt, family = plot_family, lineheight = 1.08, margin = margin(4, 18, 4, 18)),
    legend.title = element_text(size = mds_title_pt, face = "bold", family = plot_family, lineheight = 1.05, margin = margin(0, 0, 8, 0)),
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    plot.margin = margin(24, 32, 24, 32),
    # allow geoms outside panel (labels) to show
    plot.background = element_rect(fill = "white", color = NA)
  )

# keep ellipses and labels inside the panel, with a gentle buffer
coord_clean <- coord_cartesian(
  xlim = xlim_pad, ylim = ylim_pad, expand = TRUE, clip = "on"
)

# A safe color palette (muted, colorblind-friendly-ish) for Tide_Flow / Season
flow_colors   <- c("flood" = "#1b9e77", "ebb" = "#d95f02", "NM" = "#7570b3")
season_colors <- c("Spring" = "#66c2a5", "Summer" = "#fc8d62",
                   "Fall" = "#8da0cb", "Winter" = "#e78ac3")

# ------------------------- PLOTS -------------------------
# Legend helpers to keep groupings together
site_levels <- levels(meta_df$Site)
flow_levels <- levels(meta_df$Tide_Flow)
season_levels <- levels(meta_df$Season)
legend_clean <- list(title.position = "top", nrow = 1)

# build separate legends for Site, Tide_Flow, Season
build_legends <- function() {
  site_df <- data.frame(Site = site_levels)
  flow_df <- data.frame(Tide_Flow = flow_levels)
  season_df <- data.frame(Season = season_levels)

  lg_site <- cowplot::get_legend(
    ggplot(site_df, aes(x = 1, y = Site, shape = Site)) +
      geom_point(size = mds_point_size, stroke = 1, color = "black", fill = "white") +
      scale_shape_manual(values = site_shapes, drop = FALSE) +
      guides(shape = guide_legend(title = "Site", nrow = 1, title.position = "top")) +
      theme_void(base_family = plot_family) +
      theme(legend.position = "bottom",
            legend.text = element_text(size = mds_text_pt, family = plot_family, lineheight = 1.08, margin = margin(4, 18, 4, 18)),
            legend.title = element_text(size = mds_title_pt, face = "bold", family = plot_family, lineheight = 1.05, margin = margin(0, 0, 8, 0)),
            legend.box.margin = margin(t = 2, r = 8, b = 2, l = 8),
            legend.direction = "horizontal")
  )

  lg_flow <- cowplot::get_legend(
    ggplot(flow_df, aes(x = 1, y = Tide_Flow, fill = Tide_Flow)) +
      geom_point(size = mds_point_size, shape = 21, stroke = 1, color = "black") +
      scale_fill_manual(values = flow_colors, drop = FALSE) +
      guides(fill = guide_legend(title = "Tide_Flow", nrow = 1, title.position = "top")) +
      theme_void(base_family = plot_family) +
      theme(legend.position = "bottom",
            legend.text = element_text(size = mds_text_pt, family = plot_family, lineheight = 1.08, margin = margin(4, 18, 4, 18)),
            legend.title = element_text(size = mds_title_pt, face = "bold", family = plot_family, lineheight = 1.05, margin = margin(0, 0, 8, 0)),
            legend.box.margin = margin(t = 2, r = 8, b = 2, l = 8),
            legend.direction = "horizontal")
  )

  lg_season <- cowplot::get_legend(
    ggplot(season_df, aes(x = 1, y = Season, fill = Season)) +
      geom_point(size = mds_point_size, shape = 21, stroke = 1, color = "black") +
      scale_fill_manual(values = season_colors, drop = FALSE) +
      guides(fill = guide_legend(title = "Season", nrow = 1, title.position = "top")) +
      theme_void(base_family = plot_family) +
      theme(legend.position = "bottom",
            legend.text = element_text(size = mds_text_pt, family = plot_family, lineheight = 1.08, margin = margin(4, 18, 4, 18)),
            legend.title = element_text(size = mds_title_pt, face = "bold", family = plot_family, lineheight = 1.05, margin = margin(0, 0, 8, 0)),
            legend.box.margin = margin(t = 2, r = 8, b = 2, l = 8),
            legend.direction = "horizontal")
  )

  list(site = lg_site, flow = lg_flow, season = lg_season)
}

legends <- build_legends()

# 1) Label plot (repelled labels)
plt_labels <- ggplot(mds_coords, aes(Dim1, Dim2)) +
  geom_point(aes(shape = Site), size = mds_point_size, stroke = 1,
             color = "black", fill = "white") +
  scale_shape_manual(values = site_shapes, name = "Site") +
  geom_text(
    aes(label = label),
    family = plot_family, size = mds_text_size, vjust = -0.75, lineheight = 1.05, check_overlap = TRUE
  ) +
  coord_clean +
  base_theme +
  labs(title = NULL,
       subtitle = NULL,
       x = sprintf("MDS1 (%.1f%%)", mds_var_pct[1]),
       y = sprintf("MDS2 (%.1f%%)", mds_var_pct[2]))

# 2) Site ellipses + Tide_Flow fill on points
plt_site <- ggplot(mds_coords, aes(Dim1, Dim2)) +
  stat_ellipse(aes(linetype = Site), type = "t", level = 0.80, linewidth = 2) +
  geom_point(aes(fill = Tide_Flow, shape = Site), color = "black", size = mds_point_size, stroke = 1) +
  scale_shape_manual(values = site_shapes, name = "Site", breaks = site_levels) +
  scale_fill_manual(values = flow_colors, name = "Tide_Flow", breaks = flow_levels) +
  guides(
    shape = guide_legend(order = 1, override.aes = list(fill = "white", size = mds_site_legend_size),
                         title.position = legend_clean$title.position, nrow = legend_clean$nrow),
    fill  = guide_legend(order = 2, override.aes = list(shape = 21, size = mds_fill_legend_size, color = "black"),
                         title.position = legend_clean$title.position, nrow = legend_clean$nrow)
  ) +
  coord_clean +
  base_theme +
  labs(title = NULL,
       subtitle = NULL,
       x = sprintf("MDS1 (%.1f%%)", mds_var_pct[1]),
       y = sprintf("MDS2 (%.1f%%)", mds_var_pct[2]))
plt_site_leg <- plot_grid(plt_site + theme(legend.position = "none"),
                          plot_grid(legends$site, legends$flow, ncol = 1, rel_heights = c(1, 1)),
                          ncol = 1, rel_heights = c(1, 0.26))

# 3) Flow ellipses
plt_flow <- ggplot(mds_coords, aes(Dim1, Dim2)) +
  stat_ellipse(aes(color = Tide_Flow), type = "t", level = 0.80, linewidth = 2) +
  geom_point(aes(fill = Tide_Flow, shape = Site), color = "black", size = mds_point_size, stroke = 1) +
  scale_shape_manual(values = site_shapes, name = "Site", breaks = site_levels) +
  scale_fill_manual(values = flow_colors,  name = "Tide_Flow", breaks = flow_levels) +
  scale_color_manual(values = flow_colors, name = "Tide_Flow", breaks = flow_levels) +
  guides(
    shape = guide_legend(order = 1, override.aes = list(fill = "white", size = mds_site_legend_size),
                         title.position = legend_clean$title.position, nrow = legend_clean$nrow),
    fill  = guide_legend(order = 2, override.aes = list(shape = 21, size = mds_fill_legend_size, color = "black"),
                         title.position = legend_clean$title.position, nrow = legend_clean$nrow),
    color = guide_legend(order = 2, title.position = legend_clean$title.position, nrow = legend_clean$nrow)
  ) +
  coord_clean +
  base_theme +
  labs(title = NULL,
       subtitle = NULL,
       x = sprintf("MDS1 (%.1f%%)", mds_var_pct[1]),
       y = sprintf("MDS2 (%.1f%%)", mds_var_pct[2]))
plt_flow_leg <- plot_grid(plt_flow + theme(legend.position = "none"),
                          plot_grid(legends$site, legends$flow, ncol = 1, rel_heights = c(1, 1)),
                          ncol = 1, rel_heights = c(1, 0.26))

# 4) Date gradient (ordered)
mds_coords_grad <- mds_coords %>%
  filter(!is.na(Date)) %>%
  arrange(Date)

plt_date <- ggplot(mds_coords_grad, aes(Dim1, Dim2)) +
  geom_point(aes(fill = Date, shape = Site),
             color = "black", size = mds_point_size, stroke = 1, show.legend = TRUE) +
  scale_shape_manual(values = site_shapes, name = "Site", breaks = site_levels) +
  scale_fill_date(name = "Date", low = "white", high = "black") +
  guides(shape = guide_legend(override.aes = list(fill = "white", size = mds_site_legend_size),
                              title.position = legend_clean$title.position, nrow = legend_clean$nrow),
         fill  = guide_colorbar(title.position = legend_clean$title.position)) +
  coord_clean +
  base_theme +
  labs(title = NULL,
       subtitle = NULL,
       x = sprintf("MDS1 (%.1f%%)", mds_var_pct[1]),
       y = sprintf("MDS2 (%.1f%%)", mds_var_pct[2]))

# 5) Season ellipses
plt_season <- ggplot(mds_coords_grad, aes(Dim1, Dim2)) +
  stat_ellipse(aes(color = Season), type = "t", level = 0.80, linewidth = 2) +
  geom_point(aes(fill = Season, shape = Site),
             color = "black", size = mds_point_size, stroke = 1, show.legend = TRUE) +
  scale_shape_manual(values = site_shapes, name = "Site", breaks = site_levels) +
  scale_fill_manual(values = season_colors,  name = "Season", breaks = season_levels) +
  scale_color_manual(values = season_colors, name = "Season", breaks = season_levels) +
  guides(
    shape = guide_legend(order = 1, override.aes = list(fill = "white", size = mds_site_legend_size),
                         title.position = legend_clean$title.position, nrow = legend_clean$nrow),
    fill  = guide_legend(order = 2, override.aes = list(shape = 21, size = mds_fill_legend_size, color = "black"),
                         title.position = legend_clean$title.position, nrow = legend_clean$nrow),
    color = guide_legend(order = 2, title.position = legend_clean$title.position, nrow = legend_clean$nrow)
  ) +
  coord_clean +
  base_theme +
  labs(title = NULL,
       subtitle = NULL,
       x = sprintf("MDS1 (%.1f%%)", mds_var_pct[1]),
       y = sprintf("MDS2 (%.1f%%)", mds_var_pct[2]))
plt_season_leg <- plot_grid(plt_season + theme(legend.position = "none"),
                            plot_grid(legends$site, legends$season, ncol = 1, rel_heights = c(1, 1)),
                            ncol = 1, rel_heights = c(1, 0.26))

# ------------------------- STATS: PERMANOVA + DISPERSION -------------------------
stats_dir <- file.path(out_dir, "stats")
dir.create(stats_dir, showWarnings = FALSE, recursive = TRUE)

# align metadata to the distance ordering (rownames of data_df == rownames of BC_dist)
meta_for_tests <- meta_df[rownames(data_df), , drop = FALSE]

run_permanova <- function(dist_obj, meta_tbl, group_var, outfile) {
  if (!group_var %in% colnames(meta_tbl)) {
    message("[WARN] Skipping PERMANOVA (missing): ", group_var)
    return(invisible(NULL))
  }
  grp <- meta_tbl[[group_var]]
  keep <- !is.na(grp)
  grp <- factor(grp[keep])
  if (nlevels(grp) < 2) {
    message("[WARN] Skipping PERMANOVA (need >=2 levels): ", group_var)
    return(invisible(NULL))
  }
  # subset distance to kept samples
  dist_mat <- as.matrix(dist_obj)
  dist_sub <- as.dist(dist_mat[keep, keep])

  mod <- adonis2(dist_sub ~ grp, permutations = 999, by = "margin")
  out_path <- file.path(stats_dir, outfile)
  write.table(as.data.frame(mod),
              file = out_path,
              sep = "\t", quote = FALSE, col.names = NA)
  message("[OK] PERMANOVA written: ", out_path)
  mod
}

run_betadisper <- function(dist_obj, groups, outfile_prefix) {
  keep <- !is.na(groups)
  groups <- factor(groups[keep])
  if (nlevels(groups) < 2) {
    message("[WARN] Skipping betadisper (need >=2 levels): ", outfile_prefix)
    return(invisible(NULL))
  }
  dist_mat <- as.matrix(dist_obj)
  dist_sub <- as.dist(dist_mat[keep, keep])

  bd <- betadisper(dist_sub, groups)
  bt <- permutest(bd, permutations = 999)

  bd_tab <- as.data.frame(bt$tab)
  write.table(bd_tab,
              file = file.path(stats_dir, paste0(outfile_prefix, "_permutest.tsv")),
              sep = "\t", quote = FALSE, col.names = NA)

  dist_tab <- data.frame(Group = bd$group, Distance_to_centroid = bd$distances)
  write.table(dist_tab,
              file = file.path(stats_dir, paste0(outfile_prefix, "_distances.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  message("[OK] Beta-dispersion written: ", outfile_prefix)
  list(bd = bd, bt = bt)
}

# PERMANOVA tests (Bray-Curtis) by single factors
permanova_site   <- run_permanova(BC_dist, meta_for_tests, "Site",      "permanova_site.tsv")
permanova_flow   <- run_permanova(BC_dist, meta_for_tests, "Tide_Flow", "permanova_tide_flow.tsv")
permanova_season <- run_permanova(BC_dist, meta_for_tests, "Season",    "permanova_season.tsv")

# Homogeneity of dispersion (assumption check)
if ("Site" %in% colnames(meta_for_tests))       run_betadisper(BC_dist, meta_for_tests$Site,       "betadisper_site")
if ("Tide_Flow" %in% colnames(meta_for_tests))  run_betadisper(BC_dist, meta_for_tests$Tide_Flow,  "betadisper_tide_flow")
if ("Season" %in% colnames(meta_for_tests))     run_betadisper(BC_dist, meta_for_tests$Season,     "betadisper_season")

# ------------------------- HIERARCHICAL CLUSTERING -------------------------
hca <- hclust(BC_dist, method = "average")
save_base_plot_triplet(
  file.path(fig_dir, "bray_hclust"),
  width = 12,
  height = 9,
  draw_fn = function() {
    par(family = plot_family, cex.main = 2.1, cex.lab = 2.0, cex.axis = 1.9)
    plot(hca, labels = meta_df$sample.names, main = "")
  }
)

# ------------------------- CLEAN DENDROGRAM + METADATA TILESTRIP -------------------------
# Even-height branches (normalize heights to merge order) and use ggdendro
hca_even <- hca
hca_even$height <- seq_len(length(hca_even$height)) / length(hca_even$height)
dend <- as.dendrogram(hca_even)
dend_data <- ggdendro::dendro_data(dend, type = "rectangle")

# sample order from dendrogram (use ggdendro labels explicitly)
dend_order <- dend_data$labels$label
message(sprintf("[debug] dendrogram leaves: %d", length(dend_order)))
message("[debug] dend_order head: ", paste(head(dend_order), collapse = ", "))
meta_heat <- meta_df[dend_order, c("Site", "Season", "Tide_Flow"), drop = FALSE]
meta_heat$Sample <- factor(rownames(meta_heat), levels = dend_order)

meta_long <- meta_heat %>%
  tibble::rownames_to_column("SampleID") %>%
  pivot_longer(cols = c("Site", "Season", "Tide_Flow"),
               names_to = "Variable", values_to = "Value") %>%
  mutate(
    SampleID = as.character(SampleID),
    Value = ifelse(is.na(Value), "NM", as.character(Value)),
    FillKey = paste(Variable, Value, sep = "__")
  )

# map dendrogram x positions for alignment
lab_pos <- dend_data$labels %>% select(label, x)
message(sprintf("[debug] lab_pos rows: %d", nrow(lab_pos)))
meta_long <- meta_long %>%
  left_join(lab_pos, by = c("SampleID" = "label")) %>%
  mutate(
    SampleID = factor(SampleID, levels = dend_order),
    Xpos = x
  )
message("[debug] meta_long head:\n", capture.output(head(meta_long)))

# color mapping
site_cols   <- c("1"="#66A61E","2"="#7570B3","3"="#E7298A","NM"="gray80")
flow_colors <- c("flood" = "#1b9e77", "ebb" = "#d95f02", "NM" = "#7570b3")
season_colors <- c("Spring" = "#66c2a5", "Summer" = "#fc8d62",
                   "Fall" = "#8da0cb", "Winter" = "#e78ac3", "NM"="gray80")
# combined mapping keyed by Variable__Value to avoid NM conflicts
fill_map <- c(
  setNames(site_cols, paste("Site", names(site_cols), sep = "__")),
  setNames(flow_colors, paste("Tide_Flow", names(flow_colors), sep = "__")),
  setNames(season_colors, paste("Season", names(season_colors), sep = "__"))
)
# add fallback for any unexpected keys
extra_vals <- setdiff(unique(meta_long$FillKey), names(fill_map))
if (length(extra_vals)) {
  fill_map <- c(fill_map, setNames(rep("gray70", length(extra_vals)), extra_vals))
}

dend_plot <- ggplot() +
  geom_segment(data = segment(dend_data),
               aes(x = x, y = y, xend = xend, yend = yend),
               linewidth = 0.6) +
  scale_x_continuous(expand = c(0, 0),
                     limits = range(lab_pos$x) + c(-0.5, 0.5)) +
  theme_minimal(base_size = 26, base_family = plot_family) +
  theme(text = element_text(family = plot_family),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = plot_text_size, color = "black", family = plot_family),
        axis.title.y = element_text(size = plot_title_size, face = "bold", family = plot_family),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.grid = element_blank(),
        plot.margin = margin(5, 18, 0, 18)) +
  labs(title = NULL, y = "Height", x = NULL)

heat_plot <- ggplot(meta_long, aes(x = Xpos, y = Variable, fill = FillKey)) +
  geom_tile(color = "white", linewidth = 0.2) +
  scale_fill_manual(values = fill_map, drop = FALSE, na.value = "gray90") +
  scale_x_continuous(expand = c(0, 0),
                     limits = range(lab_pos$x) + c(-0.5, 0.5)) +
  scale_y_discrete(expand = expansion(add = 0.2)) +
  theme_minimal(base_size = 26, base_family = plot_family) +
  theme(text = element_text(family = plot_family),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = plot_text_size, face = "bold", color = "black", family = plot_family),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.grid = element_blank(),
        legend.position = "none",
        plot.margin = margin(0, 18, 12, 18)) +
  labs(y = NULL, fill = "Metadata")

# separate legends for Site / Tide_Flow / Season (for the heatmap)
legend_heat_site <- cowplot::get_legend(
  ggplot(data.frame(Site = site_levels), aes(x = 1, y = Site, fill = Site)) +
    geom_tile() +
    scale_fill_manual(values = site_cols, drop = FALSE) +
    guides(fill = guide_legend(title = "Site", nrow = 1, title.position = "top")) +
    theme_void(base_family = plot_family) +
    theme(legend.position = "bottom",
          legend.text = element_text(size = mds_text_pt, family = plot_family, lineheight = 1.08, margin = margin(4, 18, 4, 18)),
          legend.title = element_text(size = mds_title_pt, face = "bold", family = plot_family, lineheight = 1.05, margin = margin(0, 0, 8, 0)),
          legend.direction = "horizontal",
          legend.box.margin = margin(t = 0, r = 4, b = 0, l = 4))
)

legend_heat_flow <- cowplot::get_legend(
  ggplot(data.frame(Tide_Flow = flow_levels), aes(x = 1, y = Tide_Flow, fill = Tide_Flow)) +
    geom_tile() +
    scale_fill_manual(values = flow_colors, drop = FALSE) +
    guides(fill = guide_legend(title = "Tide_Flow", nrow = 1, title.position = "top")) +
    theme_void(base_family = plot_family) +
    theme(legend.position = "bottom",
          legend.text = element_text(size = mds_text_pt, family = plot_family, lineheight = 1.08, margin = margin(4, 18, 4, 18)),
          legend.title = element_text(size = mds_title_pt, face = "bold", family = plot_family, lineheight = 1.05, margin = margin(0, 0, 8, 0)),
          legend.direction = "horizontal",
          legend.box.margin = margin(t = 0, r = 4, b = 0, l = 4))
)

legend_heat_season <- cowplot::get_legend(
  ggplot(data.frame(Season = season_levels), aes(x = 1, y = Season, fill = Season)) +
    geom_tile() +
    scale_fill_manual(values = season_colors, drop = FALSE) +
    guides(fill = guide_legend(title = "Season", nrow = 1, title.position = "top")) +
    theme_void(base_family = plot_family) +
    theme(legend.position = "bottom",
          legend.text = element_text(size = mds_text_pt, family = plot_family, lineheight = 1.08, margin = margin(4, 18, 4, 18)),
          legend.title = element_text(size = mds_title_pt, face = "bold", family = plot_family, lineheight = 1.05, margin = margin(0, 0, 8, 0)),
          legend.direction = "horizontal",
          legend.box.margin = margin(t = 0, r = 4, b = 0, l = 4))
)

legend_row_heat <- plot_grid(legend_heat_site, legend_heat_flow, legend_heat_season,
                             nrow = 1, rel_widths = c(1, 1, 1))

combined <- plot_grid(dend_plot, heat_plot, ncol = 1, align = "v", rel_heights = c(2, 1))
combined_with_leg <- plot_grid(combined, legend_row_heat, ncol = 1, rel_heights = c(1, 0.18))

save_plot_triplet(file.path(fig_dir, "bray_hclust_with_metadata"), combined_with_leg, width = 14, height = 11)

# ------------------------- CLUSTERED TAXON BAR PLOTS -------------------------
make_cluster_barplot <- function(ps_obj, rank_wanted, out_prefix) {
  message("[cluster] start ", rank_wanted)
  rn <- rank_names(ps_obj)
  idx <- match(tolower(rank_wanted), tolower(rn))
  if (is.na(idx)) {
    message("[WARN] Rank ", rank_wanted, " not found; skipping.")
    return(invisible(NULL))
  }
  rank <- rn[idx]

  ps_rank <- tax_glom(ps_obj, taxrank = rank, NArm = TRUE)
  ps_rel  <- transform_sample_counts(ps_rank, function(x) x / sum(x))
  tax_tab <- as.data.frame(tax_table(ps_rank))
  tax_tab$.__id__ <- rownames(tax_tab)
  phylum_col <- which(tolower(colnames(tax_tab)) == "phylum")
  phylum_col <- if (length(phylum_col)) phylum_col[1] else NA

  df <- psmelt(ps_rel)
  # construct Site_Date label
  df$Site <- if ("Site" %in% colnames(df)) df$Site else "NA"
  df$Date_chr <- if ("Date" %in% colnames(df)) as.character(df$Date) else "NA"
  df$Site_Date <- paste(df$Site, df$Date_chr, sep = "_")

  tax_col <- rank
  df[[tax_col]] <- ifelse(df$OTU %in% top_asvs_union, df[[tax_col]], "Other")

  df_summary <- df %>%
    group_by(Sample = Sample, Site_Date, .data[[tax_col]]) %>%
    summarize(Abundance = sum(Abundance), .groups = "drop")

  # order x-axis by clustered sample order
  df_summary$SampleLabel <- label_map_global[as.character(df_summary$Sample)]
  sample_order <- intersect(sample_order_global, unique(df_summary$SampleLabel))
  df_summary$SampleLabel <- factor(df_summary$SampleLabel, levels = sample_order)
  df_summary <- df_summary %>%
    arrange(match(SampleLabel, sample_order))

  # earthy base palette with phylum inheritance; consistent Other color
  taxa_levels <- unique(as.character(df_summary[[tax_col]]))
  taxa_levels <- setdiff(taxa_levels, NA_character_)

  phylum_colname <- if (!is.na(phylum_col)) colnames(tax_tab)[phylum_col] else NULL
  if (!is.null(phylum_colname) && phylum_colname %in% colnames(df)) {
    phy_map_df <- df %>% select(taxon_level = .data[[tax_col]], Phylum = .data[[phylum_colname]]) %>% distinct()
  } else {
    phy_map_df <- data.frame(taxon_level = taxa_levels, Phylum = NA_character_, stringsAsFactors = FALSE)
  }

  phyla_in_use <- unique(na.omit(phy_map_df$Phylum))
  if (length(phylum_palette_global) > 0) {
    phyla_cols <- phylum_palette_global
  } else {
    phyla_cols <- setNames(rep(base_pal, length.out = length(phyla_in_use)), phyla_in_use)
  }

  taxa_cols <- list()
  for (tx in taxa_levels) {
    phy <- phy_map_df$Phylum[phy_map_df$taxon_level == tx]
    phy <- if (length(phy)) phy[1] else NA_character_
    if (!is.na(phy) && phy %in% names(phyla_cols)) {
      taxa_cols[[tx]] <- phyla_cols[[phy]]
    } else {
      taxa_cols[[tx]] <- other_col
    }
  }
  taxa_cols["Other"] <- other_col
  pal_vals <- unlist(taxa_cols)



  p <- ggplot(df_summary, aes(x = SampleLabel, y = Abundance, fill = .data[[tax_col]])) +
    geom_col(width = 0.9) +
    scale_fill_manual(values = pal_vals, name = rank_wanted) +
    theme_minimal(base_size = 26, base_family = plot_family) +
    theme(text = element_text(family = plot_family),
          axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = plot_text_size, color = "black", family = plot_family),
          axis.text.y = element_text(size = plot_text_size, color = "black", family = plot_family),
          axis.title = element_text(size = plot_title_size, face = "bold", family = plot_family),
          legend.text = element_text(size = mds_text_pt, family = plot_family, lineheight = 1.08, margin = margin(4, 18, 4, 18)),
          legend.title = element_text(size = mds_title_pt, face = "bold", family = plot_family, lineheight = 1.05, margin = margin(0, 0, 8, 0)),
          plot.title = element_blank()) +
    labs(title = NULL,
         x = "Sample (clustered by Bray-Curtis)", y = "Relative abundance")

  save_plot_triplet(file.path(fig_dir, paste0(out_prefix, '_', rank_wanted, '_clustered')), p,
                    width = 16, height = 7)
  message('[cluster] done ', rank_wanted)
  invisible(p)
}


make_cluster_barplot(ps_final, "Phylum", "taxa_cluster")
make_cluster_barplot(ps_final, "Class",  "taxa_cluster")
make_cluster_barplot(ps_final, "Order",  "taxa_cluster")

# ------------------------- SAVE CLEAN FIGURES -------------------------
# Wider, taller pages so legends/ellipses/labels don’t clip
save_plot_triplet(file.path(fig_dir, "mds_labels"), plt_labels, width = 16, height = 12.5)
save_plot_triplet(file.path(fig_dir, "mds_site-ellipses"), plt_site_leg, width = 16, height = 15)
save_plot_triplet(file.path(fig_dir, "mds_flow-ellipses"), plt_flow_leg, width = 16, height = 15)
save_plot_triplet(file.path(fig_dir, "mds_date-ellipses"), plt_date, width = 16, height = 12.5)
save_plot_triplet(file.path(fig_dir, "mds_season-ellipses"), plt_season_leg, width = 16, height = 15)
