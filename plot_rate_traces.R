# Plot rate traces vs metadata (CLARK)
suppressPackageStartupMessages({
  library(phyloseq)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(lubridate)
})

setwd("/home/ryan/Projects/PI/Clark/R-code")

ps_path <- "./results/phyloseq_dump/phyloseq_rebuilt.rds"
rate_path <- "./rate_metadata.tsv"
out_dir <- "./results/rate_traces"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

ps <- readRDS(ps_path)
md <- as.data.frame(sample_data(ps))
md$SampleID <- rownames(md)

rate <- read.table(rate_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)

# Parse date (format like 31-Mar-22)
rate$Rate_Date <- suppressWarnings(dmy(rate$Rate_Date))

# Join rate metadata to phyloseq metadata by Sample_Num if present
merge_key <- NULL
if ("Sample_Num" %in% colnames(md) && "Sample_Num" %in% colnames(rate)) {
  merge_key <- "Sample_Num"
  md$Sample_Num <- as.numeric(md$Sample_Num)
} else {
  stop("Sample_Num not found in sample_data or rate_metadata.tsv")
}

merged <- rate %>%
  left_join(md, by = merge_key)

# Keep plotting columns
rate_cols <- setdiff(colnames(rate), c("Sample_Num", "Rate_Date"))
rate_long <- merged %>%
  pivot_longer(all_of(rate_cols), names_to = "Metric", values_to = "Value")

# Order by date for traces
rate_long <- rate_long %>% arrange(Rate_Date)

# Plot traces colored by Site; facet as single column for aligned time
if (!"Site" %in% colnames(rate_long)) rate_long$Site <- "NA"

p <- ggplot(rate_long, aes(x = Rate_Date, y = Value, group = Sample_Num, color = Site)) +
  geom_line(alpha = 0.6, linewidth = 0.8, na.rm = TRUE) +
  geom_point(size = 2.8, stroke = 0.7, na.rm = TRUE) +
  facet_wrap(~Metric, scales = "free_y", ncol = 1) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(face = "bold")
  ) +
  labs(x = "Rate date", y = "Value",
       color = "Site",
       title = "Rate measurements over time")

ggsave(file.path(out_dir, "rate_traces.pdf"), p, width = 10, height = 8)
ggsave(file.path(out_dir, "rate_traces.png"), p, width = 10, height = 8, dpi = 300)

write.table(merged, file.path(out_dir, "rate_metadata_merged.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

message("Done. Outputs in: ", out_dir)
