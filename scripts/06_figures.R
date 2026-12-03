# Publication figures use computed tables; plotting does not fit statistical models.
source("scripts/common.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
})
fig <- file.path(output, "figures", "panels")
rd <- function(n) {
  path <- file.path(tables, n)
  if (!file.exists(path)) path <- file.path(intermediate, n)
  read_tsv(path)
}
set.seed(config$seed)
base_theme <- function(size = 18, family = "Times New Roman") {
  theme_minimal(base_size = size, base_family = family) +
    theme(
      axis.title = element_text(face = "bold"), axis.text = element_text(colour = "black"),
      panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(colour = "grey92", linewidth = .4),
      legend.title = element_text(face = "bold"), legend.position = "bottom",
      strip.text = element_text(face = "bold", hjust = 0), plot.margin = margin(12, 16, 12, 12)
    )
}
saveplot <- function(n, p, w = 10, h = 7) {
  ggsave(file.path(fig, paste0(n, ".pdf")), p, width = w, height = h, device = cairo_pdf, bg = "white")
  ggsave(file.path(fig, paste0(n, ".png")), p, width = w, height = h, dpi = 240, bg = "white")
}
meta <- rd("alpha_diversity.tsv")
meta$Date <- as.Date(meta$Date)
phylum_palette <- read.delim("assets/style/incubation_phyla.tsv")
phcols <- setNames(phylum_palette$Color, phylum_palette$phylum)
for (n in c("Figure_5_environmental_phyla", "Figure_7_incubation_phyla", "Figure_8_incubation_orders")) {
  source_table <- c(
    Figure_5_environmental_phyla = "environmental_phyla.tsv",
    Figure_7_incubation_phyla = "incubation_phyla.tsv",
    Figure_8_incubation_orders = "incubation_orders.tsv"
  )
  d <- rd(source_table[[n]])
  r <- as.matrix(d[, -c(1, 2)])
  rownames(r) <- d$Taxon
  ii <- head(order(rowMeans(r), decreasing = TRUE), 10)
  r <- r[ii, , drop = FALSE]
  if (length(ii) < nrow(d)) r <- rbind(r, Other = pmax(0, 1 - colSums(r)))
  levels <- rownames(r)
  long <- as.data.frame(as.table(r))
  names(long) <- c("Taxon", "Sample", "Abundance")
  long$Taxon <- factor(long$Taxon, levels = levels)
  cols <- phcols[levels]
  names(cols) <- levels
  if (grepl("orders", n)) {
    o <- read.delim("assets/style/incubation_orders.tsv")
    cols <- setNames(o$Color[match(levels, o$order)], levels)
    for (ph in unique(o$Phylum)) {
      lev <- intersect(levels, o$order[o$Phylum == ph])
      if (length(lev) > 1) {
        cols[lev] <- vapply(seq_along(lev), function(j) {
          rgb(colorRamp(c(cols[lev[1]], "#FFFFFF"))((j - 1) / length(lev) * .65), maxColorValue = 255)
        }, character(1))
      }
    }
  }
  cols[is.na(cols)] <- "#808080"
  cols["Other"] <- "#d3d3d3"
  if (n == "Figure_5_environmental_phyla") {
    palette <- read_tsv("assets/style/environmental_phyla.tsv")
    cols <- setNames(palette$Color, palette$phylum)[levels]
    names(cols) <- levels
    cols[is.na(cols)] <- "#808080"
    long$Taxon <- factor(long$Taxon, levels = sort(levels))
    m <- meta[match(long$Sample, meta$SampleID), ]
    long$Site <- factor(m$Site, levels = 1:3, labels = paste0("[Site ", 1:3, "]"))
    long$Date <- m$Date
    ss <- meta$SampleID[order(meta$Site, meta$Date)]
    long$Sample <- factor(long$Sample, levels = ss)
    labels <- setNames(format(meta$Date, "%m-%d-%y"), meta$SampleID)
    p <- ggplot(long, aes(Sample, Abundance, fill = Taxon)) +
      geom_col(width = .92, colour = "white", linewidth = .1) +
      facet_wrap(~Site, ncol = 1, scales = "free_x") +
      scale_x_discrete(labels = labels) +
      scale_y_continuous(labels = label_percent(), breaks = seq(0, 1, .25), expand = c(0, 0)) +
      scale_fill_manual(values = cols, name = "Phylum") +
      labs(x = "Date", y = "Relative abundance") +
      base_theme(15, "Arial") +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, size = 11), panel.border = element_rect(fill = NA, colour = "grey60"), panel.spacing = grid::unit(1.3, "lines")) +
      guides(fill = guide_legend(ncol = 3))
    saveplot(n, p, 13, 12)
  } else {
    long$Sample <- factor(long$Sample, levels = colnames(r), labels = c("WT", "T1", "T2", "T3"))
    p <- ggplot(long, aes(Sample, Abundance, fill = Taxon)) +
      geom_col(width = .9, colour = "black", linewidth = .12) +
      scale_y_continuous(breaks = seq(0, 1, .25), expand = c(0, 0)) +
      scale_fill_manual(values = cols, name = if (grepl("orders", n)) "Order" else "Phylum") +
      labs(x = "Sample", y = "Relative abundance") +
      base_theme(21) +
      theme(legend.position = "right", axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5)) +
      guides(fill = guide_legend(ncol = 1))
    saveplot(n, p, 12, 8)
  }
}
flow <- c(ebb = "#d95f02", flood = "#1b9e77")
season <- c(Spring = "#66c2a5", Summer = "#fc8d62", Fall = "#8da0cb", Winter = "#e78ac3")
site <- c("1" = "#1b9e77", "2" = "#d95f02", "3" = "#7570b3")
o <- rd("ordination.tsv")
o$Site <- factor(o$Site)
for (g in c("Tide_Flow", "Site", "Season")) {
  z <- if (g == "Tide_Flow") o[o$Tide_Flow %in% c("ebb", "flood"), ] else o
  z$Group <- factor(z[[g]])
  pal <- switch(g,
    Tide_Flow = flow,
    Site = site,
    Season = season
  )
  p <- ggplot(z, aes(X1, X2, fill = Group, shape = Site))
  if (g == "Site") {
    p <- p + stat_ellipse(aes(x = X1, y = X2, group = Group, colour = Group, linetype = Group),
      inherit.aes = FALSE, type = "t", level = config$mds_ellipse_level, linewidth = 1.1, show.legend = FALSE
    ) +
      scale_linetype_manual(values = c("1" = "solid", "2" = "dotted", "3" = "dashed"))
  } else {
    p <- p + stat_ellipse(aes(x = X1, y = X2, group = Group, colour = Group),
      inherit.aes = FALSE, type = "t", level = config$mds_ellipse_level, linewidth = 1.1, show.legend = FALSE
    )
  }
  p <- p + geom_point(size = 4, colour = "black", stroke = .5) +
    scale_colour_manual(values = pal, guide = "none") +
    scale_shape_manual(values = c("1" = 21, "2" = 22, "3" = 23)) +
    scale_fill_manual(values = pal, name = gsub("_", " ", g)) +
    labs(x = "MDS1", y = "MDS2") +
    theme_minimal(base_size = 22, base_family = "Times New Roman") +
    theme(
      axis.title = element_text(face = "bold"), axis.text = element_text(colour = "black"),
      panel.grid = element_blank(), legend.title = element_text(face = "bold"),
      legend.position = "bottom", legend.box = if (g == "Season") "vertical" else "horizontal",
      plot.margin = margin(12, 16, 12, 12)
    ) +
    guides(fill = guide_legend(nrow = 1, override.aes = if (g == "Site") list(size = 4) else list(shape = 21, size = 4)))
  saveplot(paste0("Figure_6_", g), p, 9, 7)
  ellipse_data <- ggplot_build(p)$data[[1]]
  stopifnot(length(unique(ellipse_data$group)) == length(unique(z$Group)))
  write_tsv(ellipse_data, paste0("ellipse_", g, ".tsv"), diagnostics)
  for (v in c("Observed", "Shannon", "Faith_PD")) {
    a <- if (g == "Tide_Flow") meta[meta$Tide_Flow %in% c("ebb", "flood"), ] else meta
    a$Group <- factor(a[[g]], levels = if (g == "Season") c("Fall", "Winter", "Spring", "Summer") else names(pal))
    a$Value <- a[[v]]
    p <- ggplot(a, aes(Group, Value, fill = Group)) +
      geom_boxplot(width = .6, outlier.shape = NA, colour = "black", linewidth = .5) +
      geom_jitter(width = .12, height = 0, size = 1.7, alpha = .7) +
      scale_fill_manual(values = pal) +
      labs(x = gsub("_", " ", g), y = switch(v,
        Observed = "Observed ASVs",
        Shannon = "Shannon diversity",
        Faith_PD = "Faith's PD"
      )) +
      base_theme(17) +
      theme(legend.position = "none", axis.text.x = element_text(angle = if (g == "Season") 35 else 0, hjust = if (g == "Season") 1 else .5))
    saveplot(paste0("Figure_S2_", g, "_", v), p, 5, 4)
  }
}
ar <- rd("Table_S3_incubation_ASV.tsv")
fr <- rd("Table_S4_incubation_family.tsv")
selection <- rd("incubation_display_selection.tsv")
sel <- match(selection$ASV[selection$BH < .05 & selection$slope > 0], ar$ID)
sel <- sel[order(ar$WT[sel], decreasing = TRUE)]
red <- "#a00000"
traj <- function(dat, labels) {
  d <- do.call(rbind, lapply(seq_len(nrow(dat)), function(i) data.frame(Label = labels[i], Day = config$incubation_days, Abundance = 100 * as.numeric(dat[i, c("WT", "T1", "T2", "T3")]), Direction = if (dat$T3[i] >= dat$WT[i]) "Increase" else "Decrease")))
  d$Label <- factor(d$Label, levels = labels)
  d
}
p <- ggplot(traj(ar[sel, ], ar$Label[sel]), aes(Day, Abundance, colour = Direction)) +
  geom_line(linewidth = .7) +
  geom_point(size = 2) +
  facet_wrap(~Label, ncol = 4, scales = "free_y", labeller = label_wrap_gen(28)) +
  scale_colour_manual(values = c(Increase = red, Decrease = "#999999")) +
  scale_x_continuous(breaks = config$incubation_days) +
  labs(x = "Reported day", y = "Relative abundance (%)") +
  base_theme(13, "Arial") +
  theme(strip.text = element_text(size = 10, face = "bold"))
saveplot("Figure_9_descriptive_trajectories", p, 14, 10)
x <- ar[sel, ]
x$Label <- factor(x$Label, levels = rev(x$Label))
p <- ggplot(x, aes(delta_CLR_log2_T3, Label)) +
  geom_vline(xintercept = 0, colour = "grey70", linetype = "dashed") +
  geom_vline(xintercept = 1, colour = "grey70", linetype = "dotted") +
  geom_segment(aes(x = 0, xend = delta_CLR_log2_T3, yend = Label), colour = red, linewidth = .6) +
  geom_point(aes(shape = Class), colour = red, fill = "white", size = 3.3) +
  scale_shape_manual(values = c(Sustained = 16, Bloom = 1)) +
  labs(x = "Change in CLR / ln(2), T3 versus WT", y = NULL) +
  base_theme(17, "Arial") +
  theme(panel.grid = element_blank(), axis.text.y = element_text(face = "bold"))
saveplot("Figure_10_descriptive_CLR", p, 13, 9)
top <- head(order(apply(fr[, c("WT", "T1", "T2", "T3")], 1, max), decreasing = TRUE), 12)
labs <- fr$Label[top]
labs[grepl("PeM15", labs)] <- "Unassigned family (PeM15)"
p <- ggplot(traj(fr[top, ], labs), aes(Day, Abundance, colour = Direction)) +
  geom_line(linewidth = .7) +
  geom_point(size = 2) +
  facet_wrap(~Label, ncol = 3, scales = "free_y", labeller = label_wrap_gen(30)) +
  scale_colour_manual(values = c(Increase = red, Decrease = "#999999")) +
  scale_x_continuous(breaks = config$incubation_days) +
  labs(x = "Reported day", y = "Relative abundance (%)") +
  base_theme(14, "Arial")
saveplot("Figure_S6_family_trajectories", p, 12, 10)
p <- ggplot(ar, aes(100 * WT, delta_CLR_log2_T3, colour = Class)) +
  geom_hline(yintercept = 1, linetype = "dotted", colour = "grey65") +
  geom_point(size = 2.5, alpha = .8) +
  scale_colour_manual(values = c(Sustained = red, Bloom = "#d95f02", None = "#999999")) +
  labs(x = "Baseline relative abundance (%)", y = "Change in CLR / ln(2), T3 versus WT") +
  base_theme(20, "Arial")
saveplot("Figure_S4_all_incubation", p)
models <- readRDS(file.path(intermediate, "uptake_models.rds"))
a <- models$results$primary
baseline <- rd("unadjusted_62.tsv")
baseline <- baseline[match(colnames(models$CLR), baseline$ASV), ]
for (panel in c("S3", "S5")) {
  ii <- if (panel == "S3") head(order(baseline$BH_unadjusted, -baseline$rho_unadjusted), 20) else which(a$incubation_candidate)
  if (panel == "S5") ii <- ii[order(a$partial_rho[ii], decreasing = TRUE)]
  x <- a[ii, ]
  labels <- paste(ifelse(is.na(x$order), "Unassigned order", x$order), x$ASV)
  x$Label <- factor(labels, levels = rev(labels))
  p <- ggplot(x, aes(partial_rho, Label)) +
    geom_vline(xintercept = 0, colour = "grey65", linetype = "dashed") +
    geom_segment(aes(x = block_CI_low, xend = block_CI_high, yend = Label), colour = "grey45", linewidth = .65) +
    geom_point(colour = red, size = 2.8) +
    coord_cartesian(xlim = c(-1, 1)) +
    labs(x = "Rank association adjusted for site, temperature and salinity", y = NULL) +
    base_theme(17, "Arial") +
    theme(panel.grid = element_blank(), axis.text.y = element_text(face = "bold"))
  saveplot(paste0("Figure_", panel, if (panel == "S3") "_environmental_sensitivity" else "_candidate_sensitivity"), p, 13, 9)
}

record_session("figures")
