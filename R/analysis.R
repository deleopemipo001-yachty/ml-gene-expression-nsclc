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

# -----------------------------------------------------------------------------
# STEP 3: Preprocessing
# -----------------------------------------------------------------------------
cat("\n\n=== STEP 3: Preprocessing ===\n")
cat("Non-finite values:", sum(!is.finite(expr)), "\n")
cat("Duplicate probe IDs:", sum(duplicated(rownames(expr))), "\n")
cat("Duplicate samples:", sum(duplicated(t(expr))), "\n")

# 3.3 Map probes to gene symbols
annot_lines <- readLines(gzfile(file.path(raw_dir, "GPL570.annot.gz")), warn = FALSE)
b <- grep("^!platform_table_begin", annot_lines, useBytes = TRUE)
e <- grep("^!platform_table_end",   annot_lines, useBytes = TRUE)
annot <- read.delim(text = annot_lines[(b + 1):(e - 1)], quote = "",
                    colClasses = "character", na.strings = "", check.names = FALSE)

symbol  <- annot[["Gene symbol"]][match(rownames(expr), annot$ID)]
is_affx <- startsWith(rownames(expr), "AFFX")
no_sym  <- is.na(symbol)
multi   <- !no_sym & grepl("///", symbol, fixed = TRUE)
keep    <- !(is_affx | no_sym | multi)
cat("Probes kept:", sum(keep), "of", nrow(expr), "\n")

expr_m   <- expr[keep, ]
symbol_m <- symbol[keep]

# 3.4 Collapse to one probe per gene (highest mean expression)
probe_mean <- round(rowMeans(expr_m), 10)
o <- order(symbol_m, -probe_mean, rownames(expr_m), method = "radix")
ranking <- data.frame(probe = rownames(expr_m)[o], symbol = symbol_m[o],
                      stringsAsFactors = FALSE)
best <- ranking[!duplicated(ranking$symbol), ]
gene_expr <- expr_m[best$probe, ]
rownames(gene_expr) <- best$symbol
cat("Genes after collapsing:", nrow(gene_expr), "\n")

# 3.6 Unsupervised filtering
gene_mean <- round(rowMeans(gene_expr), 10)
mean_cut  <- quantile(gene_mean, 0.25)
expressed <- gene_expr[gene_mean >= mean_cut, ]
gene_var  <- round(apply(expressed, 1, var), 10)
o2 <- order(-gene_var, rownames(expressed), method = "radix")
top_genes <- sort(rownames(expressed)[o2][1:5000], method = "radix")
gene_filt <- expressed[top_genes, ]
cat("Genes after expression filter:", nrow(expressed), "\n")
cat("Genes after variance filter:", nrow(gene_filt), "\n")

# 3.7 Samples x genes, and cross-check against Python
X_r  <- t(gene_filt)
X_py <- read.csv(gzfile(file.path(proc_dir, "expression_filtered.csv.gz")),
                 row.names = 1, check.names = FALSE)
stopifnot(identical(rownames(X_py), rownames(X_r)))
stopifnot(identical(colnames(X_py), colnames(X_r)))
stopifnot(isTRUE(all.equal(unname(as.matrix(X_py)), unname(X_r), tolerance = 1e-6)))
cat("Python and R preprocessed matrices are IDENTICAL (same genes, same values).\n")