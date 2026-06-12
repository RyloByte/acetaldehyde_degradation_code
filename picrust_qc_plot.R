# scripts/picrust2_qc_plots.R
suppressPackageStartupMessages({
  library(ggplot2)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(purrr)
  library(forcats)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript picrust2_qc_plots.R <top_level_picrust2_dir>")
}
top <- normalizePath(args[1], mustWork = TRUE)

outdir <- file.path(top, "qc_plots")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

message("Top dir: ", top)
message("Output : ", outdir)

# ---------- helpers ----------
read_tsv_maybe_gz <- function(path_no_ext) {
  p1 <- paste0(path_no_ext, ".tsv")
  p2 <- paste0(path_no_ext, ".tsv.gz")
  if (file.exists(p1)) return(suppressMessages(readr::read_tsv(p1, show_col_types = FALSE)))
  if (file.exists(p2)) return(suppressMessages(readr::read_tsv(p2, show_col_types = FALSE)))
  NULL
}

read_any_tsv <- function(path) {
  suppressMessages(readr::read_tsv(path, show_col_types = FALSE))
}

# small util: first matching column name (case-insensitive) from candidates
first_matching_col <- function(existing_names, candidates) {
  idx <- match(tolower(existing_names), tolower(candidates))
  hit <- which(!is.na(idx))[1]
  if (is.na(hit)) return(NA_character_)
  existing_names[hit]
}

# ---------- locate ASV-level NSTI tables ----------
paths_candidates <- c(
  file.path(top, "combined_marker_predicted_and_nsti.tsv"),
  file.path(top, "combined_marker_predicted_and_nsti.tsv.gz")
)
has_combined <- any(file.exists(paths_candidates))

asv_nsti <- NULL
if (has_combined) {
  asv_nsti <- read_any_tsv(paths_candidates[which(file.exists(paths_candidates))[1]])
} else {
  bac_path <- if (file.exists(file.path(top, "bac_marker_predicted_and_nsti.tsv"))) {
    file.path(top, "bac_marker_predicted_and_nsti.tsv")
  } else if (file.exists(file.path(top, "bac_marker_predicted_and_nsti.tsv.gz"))) {
    file.path(top, "bac_marker_predicted_and_nsti.tsv.gz")
  } else NULL

  arc_path <- if (file.exists(file.path(top, "arc_marker_predicted_and_nsti.tsv"))) {
    file.path(top, "arc_marker_predicted_and_nsti.tsv")
  } else if (file.exists(file.path(top, "arc_marker_predicted_and_nsti.tsv.gz"))) {
    file.path(top, "arc_marker_predicted_and_nsti.tsv.gz")
  } else NULL

  tbls <- list()
  if (!is.null(bac_path)) tbls$bac <- read_any_tsv(bac_path) %>% mutate(best_domain = "bac")
  if (!is.null(arc_path)) tbls$arc <- read_any_tsv(arc_path) %>% mutate(best_domain = "arc")
  if (length(tbls)) asv_nsti <- bind_rows(tbls)
}

if (is.null(asv_nsti)) stop("Could not find ASV-level NSTI tables under: ", top)

# ---- STANDARDIZE ASV-LEVEL COLUMNS (robust, case-insensitive) ----
# utilities
first_matching_col <- function(existing_names, candidates) {
  idx <- match(tolower(existing_names), tolower(candidates))
  hit <- which(!is.na(idx))[1]
  if (is.na(hit)) return(NA_character_)
  existing_names[hit]
}

cn_raw <- names(asv_nsti)

# Identify columns (case-insensitive) that may exist in *any* PICRUSt2 variant
seq_col_raw  <- first_matching_col(cn_raw, c("sequence","asv","feature","id"))
nsti_col_raw <- first_matching_col(cn_raw, c("metadata_nsti","nsti","metadata.nsti"))
dom_col_raw  <- first_matching_col(cn_raw, c("best_domain","domain"))
ref_col_raw  <- first_matching_col(cn_raw, c("closest_reference_genome","closest_genome","ref_genome","reference_genome"))

# Must-have: sequence + NSTI; reference genome is optional but strongly expected
if (is.na(seq_col_raw) || is.na(nsti_col_raw)) {
  stop("Missing required columns after flexible matching.\n",
       "Need at least: sequence & metadata_NSTI (or synonyms).\n",
       "Found: ", paste(cn_raw, collapse=", "))
}

# If domain column is missing (common in 'combined_*' output), try to infer it by
# checking which per-domain marker table each ASV appears in. Fallback to 'unknown'.
if (is.na(dom_col_raw)) {
  message("No domain column detected; inferring domain via bac/arc marker tables (if present)...")

  dom_map <- tibble::tibble(sequence = character(), best_domain = character())

  infer_from <- list(
    list(path = "bac_marker_predicted_and_nsti.tsv",     dom = "bac"),
    list(path = "bac_marker_predicted_and_nsti.tsv.gz",  dom = "bac"),
    list(path = "arc_marker_predicted_and_nsti.tsv",     dom = "arc"),
    list(path = "arc_marker_predicted_and_nsti.tsv.gz",  dom = "arc")
  )

  for (spec in infer_from) {
    f <- file.path(top, spec$path)
    if (!file.exists(f)) next
    t <- suppressMessages(readr::read_tsv(f, show_col_types = FALSE))
    if (!nrow(t)) next
    t_seq_col <- first_matching_col(names(t), c("sequence","asv","feature","id"))
    if (is.na(t_seq_col)) next
    dom_map <- dplyr::bind_rows(
      dom_map,
      t %>% dplyr::transmute(sequence = !!rlang::sym(t_seq_col),
                             best_domain = spec$dom)
    )
  }

  # Attach inferred domain if we found anything; else mark as unknown
  if (nrow(dom_map)) {
    asv_nsti <- asv_nsti %>%
      dplyr::left_join(dom_map %>% dplyr::distinct(sequence, best_domain),
                       by = dplyr::join_by(!!rlang::sym(seq_col_raw) == sequence))
    dom_col_raw <- "best_domain"
  } else {
    asv_nsti$best_domain <- "unknown"
    dom_col_raw <- "best_domain"
  }
}

# If closest_reference_genome missing, create a placeholder to keep plotting code happy
if (is.na(ref_col_raw)) {
  asv_nsti$closest_reference_genome <- "unknown_reference"
  ref_col_raw <- "closest_reference_genome"
}

# Now do the canonical rename to standard column names used downstream
asv_nsti <- asv_nsti %>%
  dplyr::rename(
    sequence                 = dplyr::all_of(seq_col_raw),
    metadata_NSTI            = dplyr::all_of(nsti_col_raw),
    best_domain              = dplyr::all_of(dom_col_raw),
    closest_reference_genome = dplyr::all_of(ref_col_raw)
  ) %>%
  dplyr::mutate(
    metadata_NSTI = suppressWarnings(as.numeric(.data$metadata_NSTI)),
    best_domain   = tolower(as.character(.data$best_domain))
  )

# ---------- locate sample-weighted NSTI ----------
sample_nsti <- NULL
cand_dirs <- c(file.path(top, "EC_metagenome_out"), file.path(top, "KO_metagenome_out"))
for (d in cand_dirs) {
  if (dir.exists(d)) {
    w <- read_tsv_maybe_gz(file.path(d, "weighted_nsti"))
    if (!is.null(w)) { sample_nsti <- w; break }
  }
}
if (is.null(sample_nsti)) {
  warning("No weighted_nsti.tsv found in EC_metagenome_out/ or KO_metagenome_out/. Sample-level plots will be skipped.")
} else {
  cn2_raw <- names(sample_nsti)
  samp_col  <- first_matching_col(cn2_raw, c("sample","sample_name","#SampleID","#sampleid","id"))
  wnsti_col <- first_matching_col(cn2_raw, c("weighted_nsti","NSTI","nsti","metadata_nsti"))

  if (any(is.na(c(samp_col, wnsti_col)))) {
    stop("Missing required columns in weighted NSTI table. Found: ", paste(cn2_raw, collapse=", "))
  }

  sample_nsti <- sample_nsti %>%
    dplyr::rename(
      sample        = dplyr::all_of(samp_col),
      weighted_nsti = dplyr::all_of(wnsti_col)
    ) %>%
    dplyr::mutate(weighted_nsti = suppressWarnings(as.numeric(.data$weighted_nsti)))
}

# ---------- thresholds & labels ----------
cuts <- c(0.05, 0.15, 0.30)
label_quality <- function(x) {
  dplyr::case_when(
    x <= cuts[1] ~ "Excellent (≤0.05)",
    x <= cuts[2] ~ "Good (≤0.15)",
    x <= cuts[3] ~ "Moderate (≤0.30)",
    TRUE ~ "Poor (>0.30)"
  )
}

# ---------- PLOT 1: NSTI distribution by domain ----------
p1 <- asv_nsti %>%
  mutate(best_domain = factor(best_domain, levels = c("bac","arc"))) %>%
  ggplot(aes(x = metadata_NSTI, fill = best_domain)) +
  geom_histogram(binwidth = 0.05, color = "black", alpha = 0.85) +
  facet_wrap(~ best_domain, scales = "free_y") +
  geom_vline(xintercept = 0.15, linetype = "dashed") +
  annotate("text", x = 0.17, y = Inf, label = "~0.15 threshold", vjust = 2, size = 3.8) +
  labs(
    title = "ASV-level NSTI distribution by domain",
    x = "NSTI (Nearest Sequenced Taxon Index)", y = "ASV count", fill = "Domain"
  ) +
  theme_minimal(base_size = 14)
ggsave(file.path(outdir, "01_nsti_hist_by_domain.pdf"), p1, width = 10, height = 6)

# ---------- PLOT 2: NSTI by closest reference genome ----------
topN <- 30
ref_counts <- asv_nsti %>% count(closest_reference_genome, sort = TRUE)
n_to_keep <- min(topN, nrow(ref_counts))
keep_refs <- ref_counts %>% slice_head(n = n_to_keep) %>% pull(closest_reference_genome)

p2 <- asv_nsti %>%
  filter(closest_reference_genome %in% keep_refs) %>%
  mutate(closest_reference_genome = forcats::fct_reorder(closest_reference_genome, metadata_NSTI, .fun = median, .desc = TRUE)) %>%
  ggplot(aes(x = closest_reference_genome, y = metadata_NSTI, color = best_domain)) +
  geom_jitter(width = 0.2, height = 0, alpha = 0.8, size = 2.5) +
  coord_flip() +
  labs(
    title = paste0("NSTI per closest reference genome (top ", length(keep_refs), " by ASV count)"),
    x = "Closest reference genome", y = "NSTI", color = "Domain"
  ) +
  theme_minimal(base_size = 13)
ggsave(file.path(outdir, "02_nsti_by_reference_genome.pdf"), p2, width = 10, height = 12)

# ---------- PLOT 3: Sample-level weighted NSTI ----------
if (!is.null(sample_nsti)) {
  p3 <- sample_nsti %>%
    mutate(sample = reorder(sample, weighted_nsti)) %>%
    ggplot(aes(x = sample, y = weighted_nsti)) +
    geom_col() +
    coord_flip() +
    geom_hline(yintercept = 0.15, linetype = "dashed") +
    labs(
      title = "Weighted NSTI per sample",
      x = "Sample", y = "Weighted NSTI"
    ) +
    theme_minimal(base_size = 13)
  ggsave(file.path(outdir, "03_weighted_nsti_per_sample.pdf"), p3, width = 10, height = 12)
}

# ---------- STATS & “best reps” subsets ----------
asv_quality <- asv_nsti %>%
  mutate(quality_band = label_quality(metadata_NSTI)) %>%
  group_by(best_domain, quality_band) %>%
  summarise(n_ASVs = n(), .groups = "drop")
readr::write_tsv(asv_quality, file.path(outdir, "asv_quality_band_counts.tsv"))

best_asv_per_ref <- asv_nsti %>%
  group_by(closest_reference_genome) %>%
  slice_min(order_by = metadata_NSTI, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(quality_band = label_quality(metadata_NSTI)) %>%
  filter(metadata_NSTI <= cuts[2]) %>%   # ≤ 0.15
  arrange(metadata_NSTI)
readr::write_tsv(best_asv_per_ref, file.path(outdir, "best_asv_per_reference_genome.tsv"))

top_asvs <- asv_nsti %>%
  arrange(metadata_NSTI) %>%
  mutate(quality_band = label_quality(metadata_NSTI)) %>%
  slice_head(n = 200)
readr::write_tsv(top_asvs, file.path(outdir, "top200_lowest_nsti_asvs.tsv"))

if (!is.null(sample_nsti)) {
  sample_quality <- sample_nsti %>%
    mutate(quality_band = label_quality(weighted_nsti)) %>%
    arrange(weighted_nsti)
  readr::write_tsv(sample_quality, file.path(outdir, "sample_weighted_nsti_with_bands.tsv"))

  good_samples <- sample_quality %>% filter(weighted_nsti <= cuts[2])
  readr::write_tsv(good_samples, file.path(outdir, "samples_good_or_better.tsv"))
}

# ---------- Compact text summary ----------
summ <- asv_nsti %>%
  summarise(
    n_asvs = n(),
    median_nsti = median(metadata_NSTI, na.rm = TRUE),
    p25 = quantile(metadata_NSTI, 0.25, na.rm = TRUE),
    p75 = quantile(metadata_NSTI, 0.75, na.rm = TRUE),
    frac_good = mean(metadata_NSTI <= cuts[2], na.rm = TRUE)
  )
capture.output({
  cat("PICRUSt2 NSTI QC summary\n")
  print(summ)
  cat("\nASV quality counts by domain & band:\n")
  print(asv_quality)
}, file = file.path(outdir, "QC_summary.txt"))

message("Done. Plots and tables written to: ", outdir)
