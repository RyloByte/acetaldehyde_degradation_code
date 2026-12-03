source("scripts/common.R")
data <- prepared()
m <- data$matched
m$Site <- factor(m$Site)
m$Season <- factor(m$Season)
e <- data$environmental
r <- relative_abundance(e)[, m$SampleID]
Xall <- t(clr(r))
selection <- read_tsv(file.path(intermediate, "incubation_display_selection.tsv"))
candidate_ids <- selection$ASV[selection$BH < 0.05 & selection$slope > 0]
candidate <- colnames(Xall) %in% candidate_ids
stopifnot(nrow(m) == 62, ncol(Xall) == 888, sum(candidate) == 14)
covariates <- c(config$response, "Temperature_C", "Salinity")
correlations <- cor(m[, covariates], method = "spearman", use = "pairwise.complete.obs")
write_tsv(data.frame(variable = rownames(correlations), correlations),
          "covariate_correlations.tsv", diagnostics)

permutation_p <- function(xr, yr) {
  # Batches bound memory without changing the seeded sequence of permutations.
  set.seed(config$seed)
  xn <- scale(xr)
  rho <- as.vector(cor(xr, yr))
  extreme <- numeric(ncol(xr))
  remaining <- config$permutations
  while (remaining > 0) {
    batch <- min(1000, remaining)
    yp <- scale(replicate(batch, sample(yr)))
    simulated <- crossprod(xn, yp) / (length(yr) - 1)
    extreme <- extreme + rowSums(abs(simulated) >= abs(rho) - 1e-12)
    remaining <- remaining - batch
  }
  (1 + extreme) / (config$permutations + 1)
}
rank_matrix <- function(x) apply(x, 2, rank)
unadjusted <- function(x, y) {
  xr <- rank_matrix(x)
  yr <- rank(y)
  p <- permutation_p(xr, yr)
  ans <- data.frame(
    ASV = colnames(x), n = length(y), rho_unadjusted = as.vector(cor(xr, yr)),
    p_perm = p, BH_unadjusted = p.adjust(p, "BH"), incubation_candidate = candidate
  )
  ans$BH_candidate_unadjusted <- NA_real_
  ans$BH_candidate_unadjusted[candidate] <- p.adjust(p[candidate], "BH")
  ans
}
complete <- which(complete.cases(m[, c("Temperature_C", "Salinity")]))
cat("Unadjusted associations: 62 and 61 samples\n")
baseline62 <- unadjusted(Xall, m[[config$response]])
baseline61 <- unadjusted(Xall[complete, ], m[[config$response]][complete])
write_tsv(baseline62, "unadjusted_62.tsv")
write_tsv(baseline61, "unadjusted_61.tsv")

models <- list(
  primary = list(form = ~ Site + Temperature_C + Salinity, idx = complete),
  temperature_all62 = list(form = ~ Site + Temperature_C, idx = seq_len(nrow(m))),
  temperature_same61 = list(form = ~ Site + Temperature_C, idx = complete),
  season_extended = list(form = ~ Site + Season + Temperature_C + Salinity, idx = complete)
)
results <- list()
summaries <- list()
designs <- list()
for (name in names(models)) {
  cat("Adjusted model:", name, "\n")
  flush.console()
  spec <- models[[name]]
  d <- m[spec$idx, ]
  x <- Xall[spec$idx, ]
  y <- d[[config$response]]
  n <- length(y)
  Z <- model.matrix(spec$form, d)
  Q <- qr(Z)
  stopifnot(Q$rank == ncol(Z), all(colSums(e[, d$SampleID]) > 0))
  xr <- rank_matrix(x)
  yr <- rank(y)
  yr_residual <- qr.resid(Q, yr)
  xr_residual <- qr.resid(Q, xr)
  rho <- as.vector(cor(xr, yr))
  partial <- as.vector(cor(xr_residual, yr_residual))
  df <- n - Q$rank - 1
  baseline <- if (n == 62) baseline62 else baseline61
  stopifnot(max(abs(rho - baseline$rho_unadjusted)) < 1e-12)

  # Exhaust all independent within-site circular shifts, including identity.
  # Chronological visit order is preserved, not equal elapsed time.
  groups <- split(seq_len(n), d$Site)
  combinations <- expand.grid(lapply(groups, function(ii) 0:(length(ii) - 1)))
  shifted <- matrix(NA_real_, n, nrow(combinations))
  for (k in seq_len(nrow(combinations))) {
    index <- seq_len(n)
    for (g in seq_along(groups)) {
      ii <- groups[[g]]
      index[ii] <- ii[(seq_along(ii) - 1 + combinations[k, g]) %% length(ii) + 1]
    }
    shifted[, k] <- yr_residual[index]
  }
  shifted <- qr.resid(Q, shifted)
  xn <- sweep(xr_residual, 2, sqrt(colSums(xr_residual^2)), "/")
  yn <- sweep(shifted, 2, sqrt(colSums(shifted^2)), "/")
  p_cyclic <- rowMeans(abs(crossprod(xn, yn)) >= abs(partial) - 1e-12)
  rm(shifted, xn, yn)

  # Resample covariates and observations together, rerank and refit every draw.
  set.seed(config$seed)
  bootstrap <- matrix(NA_real_, ncol(x), config$bootstrap_draws)
  for (k in seq_len(config$bootstrap_draws)) {
    index <- unlist(lapply(groups, function(ii) {
      count <- length(ii)
      starts <- sample.int(count, ceiling(count / config$block_visits), replace = TRUE)
      offsets <- 0:(config$block_visits - 1)
      ii[head(unlist(lapply(starts, function(s) (s - 1 + offsets) %% count + 1)), count)]
    }))
    qb <- qr(Z[index, , drop = FALSE])
    if (qb$rank < ncol(Z)) next
    yb <- qr.resid(qb, rank(y[index]))
    xb <- qr.resid(qb, rank_matrix(x[index, , drop = FALSE]))
    bootstrap[, k] <- suppressWarnings(as.vector(cor(xb, yb)))
  }
  ci <- t(apply(bootstrap, 1, quantile, c(0.025, 0.975), na.rm = TRUE))
  p_t <- 2 * pt(-abs(partial * sqrt(df / (1 - partial^2))), df)
  a <- data.frame(
    ASV = colnames(x), n = n, rho_unadjusted = rho, p_perm = baseline$p_perm,
    BH_unadjusted = baseline$BH_unadjusted, partial_rho = partial,
    partial_t_p = p_t, BH_partial_t = p.adjust(p_t, "BH"),
    p_cyclic = p_cyclic, BH_cyclic = p.adjust(p_cyclic, "BH"),
    block_CI_low = ci[, 1], block_CI_high = ci[, 2],
    n_boot_valid = rowSums(is.finite(bootstrap)), incubation_candidate = candidate
  )
  a$BH_candidate_cyclic <- NA_real_
  a$BH_candidate_cyclic[candidate] <- p.adjust(p_cyclic[candidate], "BH")
  a$BH_candidate_unadjusted <- baseline$BH_candidate_unadjusted
  taxcols <- c("domain", "phylum", "class", "order", "family", "genus", "species")
  a <- cbind(a, data$taxonomy[a$ASV, taxcols, drop = FALSE])
  results[[name]] <- a
  write_tsv(a, paste0("associations_", name, ".tsv"))
  vif <- sapply(2:ncol(Z), function(j) {
    1 / (1 - summary(lm(Z[, j] ~ Z[, -c(1, j), drop = FALSE]))$r.squared)
  })
  summaries[[name]] <- data.frame(
    model = name, n = n, nuisance_formula = paste(deparse(spec$form), collapse = ""),
    nuisance_rank = Q$rank, ASV_model_residual_df = df, cyclic_combinations = nrow(combinations),
    bootstrap_valid_min = min(a$n_boot_valid), bootstrap_valid_max = max(a$n_boot_valid),
    min_VIF = min(vif), max_VIF = max(vif),
    positive_unadjusted_BH = sum(rho > 0 & a$BH_unadjusted < 0.05),
    positive_adjusted_BH = sum(partial > 0 & a$BH_cyclic < 0.05),
    negative_adjusted_BH = sum(partial < 0 & a$BH_cyclic < 0.05),
    positive_candidate_BH = sum(partial[candidate] > 0 & a$BH_candidate_cyclic[candidate] < 0.05)
  )
  designs[[name]] <- data.frame(SampleID = d$SampleID, Z, check.names = FALSE)
  write_tsv(designs[[name]], paste0("design_", name, ".tsv"), diagnostics)
  print(summaries[[name]])
}
write_table(results$primary, "Table_S6_environmental_associations.tsv")
write_table(do.call(rbind, summaries), "Table_S7_adjustment_model_summary.tsv")
write_table(do.call(rbind, lapply(names(results), function(name) {
  cbind(model = name, results[[name]])
})), "Table_S7_adjustment_model_comparison.tsv")
saveRDS(
  list(metadata = m, CLR = Xall, models = models, designs = designs, results = results),
  file.path(intermediate, "uptake_models.rds")
)
record_session("uptake")
