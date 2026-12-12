# =============================================================================
# Machine Learning Classification of NSCLC vs Normal Lung Tissue (GSE19804)
# R analysis — run from the project root:  Rscript R/analysis.R
# Author: Ayandiran Abdul-Waliyy
# =============================================================================

suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
})

raw_dir  <- "data/raw"
proc_dir <- "data/processed"

# -----------------------------------------------------------------------------
# STEP 2: Understanding the dataset
# -----------------------------------------------------------------------------
gse  <- getGEO(filename = file.path(raw_dir, "GSE19804_series_matrix.txt.gz"),
               getGPL = FALSE)
expr <- exprs(gse)
pd   <- pData(gse)

cat("\n=== Expression matrix ===\n")
cat("Dimensions (probes x samples):", dim(expr), "\n")
cat("Value range:", round(range(expr, na.rm = TRUE), 2),
    "| median:", round(median(expr, na.rm = TRUE), 2), "\n")
cat("Missing values:", sum(is.na(expr)), "\n")

cat("\n=== Data processing ===\n")
print(unique(pd$data_processing))

# Extract patient ID and condition from sample titles, e.g. "Lung Cancer 2T"
m  <- regmatches(pd$title, regexec("(\\d+)([TN])$", pd$title))
id <- sapply(m, `[`, 2)
tn <- sapply(m, `[`, 3)

meta_r <- data.frame(
  sample_id  = pd$geo_accession,
  title      = pd$title,
  source     = pd$source_name_ch1,
  patient_id = sprintf("P%03d", as.integer(id)),
  condition  = ifelse(tn == "T", "tumour", "normal"),
  stringsAsFactors = FALSE
)
meta_r$label <- as.integer(meta_r$condition == "tumour")

# Sanity checks
stopifnot(identical(colnames(expr), meta_r$sample_id))
stopifnot(all(table(meta_r$patient_id) == 2))
cat("\n=== Condition vs GEO source ===\n")
print(table(meta_r$condition, meta_r$source))

# Cross-check against the Python-generated metadata
meta_py <- read.csv(file.path(proc_dir, "sample_metadata.csv"), stringsAsFactors = FALSE)
stopifnot(isTRUE(all.equal(meta_py, meta_r, check.attributes = FALSE)))
cat("\nPython and R sample metadata are IDENTICAL.\n")