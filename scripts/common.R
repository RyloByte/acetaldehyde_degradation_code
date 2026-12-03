# Shared input, transformation and output helpers. Run scripts from the repo root.
suppressPackageStartupMessages(library(jsonlite))
config <- fromJSON("config.json")
output <- Sys.getenv("ACETALDEHYDE_OUTPUT", "output")
tables <- file.path(output, "tables")
intermediate <- file.path(output, "intermediate")
diagnostics <- file.path(output, "diagnostics")
for (directory in c(tables, intermediate, diagnostics, file.path(output, "figures", "panels"))) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}
read_tsv <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
write_tsv <- function(x, name, directory = intermediate) {
  write.table(x, file.path(directory, name),
    sep = "\t", quote = FALSE,
    row.names = FALSE, na = "NA"
  )
}
write_table <- function(x, name) write_tsv(x, name, tables)
read_matrix <- function(path) {
  x <- read_tsv(path)
  ids <- x[[1]]
  stopifnot(!anyDuplicated(ids))
  x <- as.matrix(x[, -1, drop = FALSE])
  rownames(x) <- ids
  x
}
relative_abundance <- function(x) sweep(x, 2, colSums(x), "/")
clr <- function(x, pseudocount = min(x[x > 0]) / 2) {
  z <- log(x + pseudocount)
  sweep(z, 2, colMeans(z), "-")
}
abundance_rule <- function(x) {
  r <- relative_abundance(x)
  rowSums(r > config$abundance$prevalence_threshold) >= config$abundance$minimum_samples |
    apply(r, 1, max) >= config$abundance$maximum_threshold
}
season <- function(date) {
  labels <- c(
    "Winter", "Winter", "Spring", "Spring", "Spring", "Summer",
    "Summer", "Summer", "Fall", "Fall", "Fall", "Winter"
  )
  labels[as.integer(format(as.Date(date), "%m"))]
}
prepared <- function() readRDS(file.path(intermediate, "prepared_data.rds"))
record_session <- function(stage) {
  capture.output(sessionInfo(), file = file.path(diagnostics, paste0(stage, "_session.txt")))
}
