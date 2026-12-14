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

# -----------------------------------------------------------------------------
# STEP 4: Exploratory data analysis
# -----------------------------------------------------------------------------
cat("\n\n=== STEP 4: Exploratory data analysis ===\n")
suppressPackageStartupMessages({
  library(ggplot2); library(pheatmap); library(limma); library(Rtsne)
})
fig_dir <- "results/figures"
tab_dir <- "results/tables"
COLS <- c(normal = "#257de0", tumour = "#f47230")

X4 <- as.matrix(read.csv(gzfile(file.path(proc_dir, "expression_filtered.csv.gz")),
                         row.names = 1, check.names = FALSE))
meta4 <- read.csv(file.path(proc_dir, "sample_metadata.csv"), stringsAsFactors = FALSE)
meta4 <- meta4[match(rownames(X4), meta4$sample_id), ]
stopifnot(identical(meta4$sample_id, rownames(X4)))

# 4.3 PCA
Z4  <- scale(X4)
pca <- prcomp(Z4, center = FALSE, scale. = FALSE)
evr <- pca$sdev^2 / sum(pca$sdev^2)
cat(sprintf("Variance explained: PC1 %.1f%%, PC2 %.1f%%\n", 100 * evr[1], 100 * evr[2]))
evr_py <- read.csv(file.path(tab_dir, "04_pca_variance.csv"))$variance_ratio
stopifnot(isTRUE(all.equal(evr[1:20], evr_py, tolerance = 1e-6)))
cat("PCA variance explained matches Python.\n")

pc_df <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2],
                    condition = meta4$condition, patient = meta4$patient_id)
p <- ggplot(pc_df, aes(PC1, PC2)) +
  geom_line(aes(group = patient), colour = "grey80", linewidth = 0.3) +
  geom_point(aes(colour = condition), size = 2.5) +
  scale_colour_manual(values = COLS) +
  labs(x = sprintf("PC1 (%.1f%%)", 100 * evr[1]), y = sprintf("PC2 (%.1f%%)", 100 * evr[2]),
       title = "PCA — each patient's tumour and normal joined (R)") +
  theme_minimal()
ggsave(file.path(fig_dir, "04_R_pca.png"), p, width = 7, height = 5.5, dpi = 150)

# 4.6 Paired t-test (vectorised; identical to t.test(paired = TRUE))
tum <- meta4$condition == "tumour"
Tm <- X4[tum, ];  rownames(Tm) <- meta4$patient_id[tum]
Nm <- X4[!tum, ]; rownames(Nm) <- meta4$patient_id[!tum]
Nm <- Nm[rownames(Tm), ]
D  <- Tm - Nm
n  <- nrow(D)
log2fc <- colMeans(D)
tstat  <- log2fc / (apply(D, 2, sd) / sqrt(n))
pval   <- 2 * pt(-abs(tstat), df = n - 1)
fdr    <- p.adjust(pval, method = "BH")
dir_r  <- ifelse(fdr < 0.05 & log2fc >= 1, "up",
                 ifelse(fdr < 0.05 & log2fc <= -1, "down", "ns"))
cat("Paired t-test calls:\n"); print(table(dir_r))

de_py <- read.csv(file.path(tab_dir, "04_paired_ttest.csv"), row.names = 1, check.names = FALSE)
de_py <- de_py[colnames(X4), ]
stopifnot(isTRUE(all.equal(unname(tstat), de_py$t, tolerance = 1e-6)))
stopifnot(identical(unname(dir_r), de_py$direction))
cat("Paired t-test results match Python.\n")

# Extra: limma paired analysis (moderated t-statistics)
patient   <- factor(meta4$patient_id)
condition <- factor(meta4$condition, levels = c("normal", "tumour"))
design <- model.matrix(~ patient + condition)
fit <- eBayes(lmFit(t(X4), design))
tt  <- topTable(fit, coef = "conditiontumour", number = Inf, sort.by = "none")
lim_dir <- ifelse(tt$adj.P.Val < 0.05 & tt$logFC >= 1, "up",
                  ifelse(tt$adj.P.Val < 0.05 & tt$logFC <= -1, "down", "ns"))
cat("limma paired calls:\n"); print(table(lim_dir))
cat(sprintf("Agreement between limma and paired t-test calls: %.2f%%\n", 100 * mean(lim_dir == dir_r)))
write.csv(cbind(tt[, c("logFC", "t", "P.Value", "adj.P.Val")], direction = lim_dir),
          file.path(tab_dir, "04_R_limma_paired.csv"))

# Volcano plot
vdf <- data.frame(log2FC = log2fc, nlp = -log10(pmax(pval, 1e-300)), direction = dir_r)
p <- ggplot(vdf, aes(log2FC, nlp, colour = direction)) +
  geom_point(size = 0.8) +
  scale_colour_manual(values = c(up = "#f47230", down = "#257de0", ns = "grey80"),
                      labels = c(up = "Higher in tumour", down = "Lower in tumour", ns = "Not significant")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey50") +
  labs(x = "log2 fold change (tumour - normal)", y = "-log10(p)", colour = NULL,
       title = "Paired t-test: tumour vs normal (R)") +
  theme_minimal()
ggsave(file.path(fig_dir, "04_R_volcano.png"), p, width = 7, height = 5.5, dpi = 150)

# 4.7 Heatmap of top 50 genes
top50 <- names(sort(pval))[1:50]
ord   <- order(meta4$condition, meta4$patient_id)
Hm    <- t(Z4[ord, top50])
Hm    <- Hm[order(log2fc[top50]), ]
Hm[Hm > 3] <- 3; Hm[Hm < -3] <- -3
ann   <- data.frame(condition = meta4$condition[ord], row.names = rownames(Z4)[ord])
pheatmap(Hm, cluster_rows = FALSE, cluster_cols = FALSE, show_colnames = FALSE,
         annotation_col = ann, annotation_colors = list(condition = COLS),
         color = colorRampPalette(c("#2166ac", "#f7f7f7", "#b2182b"))(101),
         breaks = seq(-3, 3, length.out = 102), fontsize_row = 6,
         main = "Top 50 differential genes (R)",
         filename = file.path(fig_dir, "04_R_top50_heatmap.png"), width = 10, height = 9)

# 4.8 t-SNE
set.seed(42)
ts <- Rtsne(pca$x[, 1:50], dims = 2, perplexity = 30, pca = FALSE, check_duplicates = FALSE)
ts_df <- data.frame(tSNE1 = ts$Y[, 1], tSNE2 = ts$Y[, 2], condition = meta4$condition)
p <- ggplot(ts_df, aes(tSNE1, tSNE2, colour = condition)) +
  geom_point(size = 2.5) + scale_colour_manual(values = COLS) +
  labs(title = "t-SNE (top 50 PCs, perplexity 30) (R)") + theme_minimal()
ggsave(file.path(fig_dir, "04_R_tsne.png"), p, width = 7, height = 5.5, dpi = 150)
cat("Step 4 R figures saved.\n")

# -----------------------------------------------------------------------------
# STEP 5: Feature selection (same folds as Python)
# -----------------------------------------------------------------------------
cat("\n\n=== STEP 5: Feature selection ===\n")
suppressPackageStartupMessages(library(glmnet))

folds <- read.csv(file.path(proc_dir, "cv_folds.csv"), stringsAsFactors = FALSE)
folds <- folds[match(rownames(X4), folds$sample_id), ]
stopifnot(identical(folds$sample_id, rownames(X4)))
y4 <- meta4$label
k_chosen <- as.integer(readLines(file.path(tab_dir, "05_chosen_k.txt"), warn = FALSE))
sel_py <- read.csv(file.path(tab_dir, "05_selected_genes_primary_folds.csv"), stringsAsFactors = FALSE)
cat("Chosen k (from Python):", k_chosen, "\n")

# Two-group ANOVA F = (pooled-variance t)^2, the same statistic as sklearn's f_classif
f_stat <- function(Xm, yv) {
  a <- Xm[yv == 1, , drop = FALSE]; b <- Xm[yv == 0, , drop = FALSE]
  n1 <- nrow(a); n0 <- nrow(b)
  sp <- ((n1 - 1) * apply(a, 2, var) + (n0 - 1) * apply(b, 2, var)) / (n1 + n0 - 2)
  ((colMeans(a) - colMeans(b)) / sqrt(sp * (1 / n1 + 1 / n0)))^2
}

bal_acc <- function(truth, pred) mean(c(mean(pred[truth == 1] == 1), mean(pred[truth == 0] == 0)))

lasso_rows <- list()
lasso_genes <- list()
for (f in 1:5) {
  tr <- folds$fold != f
  te <- !tr

  # (a) Filter selection: must match Python exactly
  Fv  <- f_stat(X4[tr, ], y4[tr])
  top <- names(sort(Fv, decreasing = TRUE))[1:k_chosen]
  stopifnot(setequal(top, sel_py$gene[sel_py$fold == f]))

  # (b) LASSO with lambda tuned by inner CV grouped by patient
  pid <- folds$patient_id[tr]
  up  <- unique(pid)
  set.seed(42)
  fmap   <- setNames(sample(rep(1:5, length.out = length(up))), up)
  foldid <- unname(fmap[pid])
  cvfit  <- cv.glmnet(X4[tr, ], y4[tr], family = "binomial", alpha = 1, foldid = foldid)
  cf     <- coef(cvfit, s = "lambda.1se")
  nz     <- setdiff(rownames(cf)[as.numeric(cf) != 0], "(Intercept)")
  pred   <- as.integer(predict(cvfit, X4[te, ], s = "lambda.1se", type = "class"))
  lasso_genes[[f]] <- nz
  lasso_rows[[f]]  <- data.frame(fold = f, n_genes = length(nz), test_bal_acc = bal_acc(y4[te], pred))
}
cat("Filter-selected genes match Python in all 5 folds.\n")

lasso_r <- do.call(rbind, lasso_rows)
print(lasso_r, row.names = FALSE)
lasso_tab <- sort(table(unlist(lasso_genes)), decreasing = TRUE)
cat("R LASSO genes kept in all 5 folds:", sum(lasso_tab == 5), "\n")
write.csv(data.frame(gene = names(lasso_tab), folds_selected = as.integer(lasso_tab)),
          file.path(tab_dir, "05_R_lasso_genes.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# STEP 6: Clustering (same PC input as Python)
# -----------------------------------------------------------------------------
cat("\n\n=== STEP 6: Clustering ===\n")
suppressPackageStartupMessages(library(cluster))

P6 <- as.matrix(read.csv(file.path(proc_dir, "pcs_for_clustering.csv"),
                         row.names = 1, check.names = FALSE))
stopifnot(identical(rownames(P6), rownames(X4)))
cl_py <- read.csv(file.path(tab_dir, "06_cluster_assignments.csv"),
                  row.names = 1, check.names = FALSE)[rownames(P6), ]
truth6 <- meta4$condition

# Adjusted Rand Index
ari <- function(a, b) {
  tab <- table(a, b); n <- sum(tab)
  sc <- sum(choose(tab, 2))
  sa <- sum(choose(rowSums(tab), 2)); sb <- sum(choose(colSums(tab), 2))
  expct <- sa * sb / choose(n, 2); mx <- (sa + sb) / 2
  (sc - expct) / (mx - expct)
}

# Silhouette for k = 2..8 (k-means)
sil <- sapply(2:8, function(k) {
  set.seed(42)
  km <- kmeans(P6, centers = k, nstart = 50)
  mean(silhouette(km$cluster, dist(P6))[, "sil_width"])
})
cat("Mean silhouette, k = 2..8:", round(sil, 3), "\n")

# K-means k = 2
set.seed(42)
km_r <- kmeans(P6, centers = 2, nstart = 50)
cat(sprintf("K-means: ARI vs truth %.3f | agreement with Python (ARI) %.3f\n",
            ari(km_r$cluster, truth6), ari(km_r$cluster, cl_py$kmeans_k2)))

# Ward (deterministic: must match Python exactly)
hw <- hclust(dist(P6), method = "ward.D2")
ward_r <- cutree(hw, k = 2)
cat(sprintf("Ward:    ARI vs truth %.3f | agreement with Python (ARI) %.3f\n",
            ari(ward_r, truth6), ari(ward_r, cl_py$ward_k2)))
stopifnot(abs(ari(ward_r, cl_py$ward_k2) - 1) < 1e-9)
cat("Ward clusters are IDENTICAL to Python.\n")

# Average linkage, correlation distance on z-scored genes
ha <- hclust(as.dist(1 - cor(t(scale(X4)))), method = "average")
avg_r <- cutree(ha, k = 2)
cat(sprintf("Avg-cor: ARI vs truth %.3f | agreement with Python (ARI) %.3f\n",
            ari(avg_r, truth6), ari(avg_r, cl_py$avgcor_k2)))

png(file.path(fig_dir, "06_R_ward_dendrogram.png"), width = 1400, height = 600, res = 120)
plot(hw, labels = FALSE, hang = -1, xlab = "", sub = "",
     main = "Ward hierarchical clustering on PC1-PC10 (R)")
rect.hclust(hw, k = 2, border = "grey40")
dev.off()
cat("Step 6 R figure saved.\n")

# -----------------------------------------------------------------------------
# STEP 7: Supervised models (same folds and same per-fold gene selection as Python)
# -----------------------------------------------------------------------------
cat("\n\n=== STEP 7: Supervised models ===\n")
suppressPackageStartupMessages({
  library(e1071); library(randomForest); library(rpart); library(class); library(pROC)
})

auc_r  <- function(truth, score) as.numeric(auc(truth, score, levels = c(0, 1),
                                                direction = "<", quiet = TRUE))
dv_pos <- function(p) {   # SVM decision value oriented so that higher = tumour
  dv <- attr(p, "decision.values")
  if (colnames(dv)[1] == "0/1") -dv[, 1] else dv[, 1]
}

model_keys <- c("logreg", "knn", "svm_linear", "svm_rbf", "rf", "tree", "nb")
res7 <- list()
for (f in 1:5) {
  tr <- folds$fold != f; te <- !tr
  Fv    <- f_stat(X4[tr, ], y4[tr])
  genes <- names(sort(Fv, decreasing = TRUE))[1:k_chosen]
  mu    <- colMeans(X4[tr, genes]); sdv <- apply(X4[tr, genes], 2, sd)
  Xtr   <- scale(X4[tr, genes], mu, sdv); Xte <- scale(X4[te, genes], mu, sdv)
  ytr   <- y4[tr]; yte <- y4[te]; ytr_f <- factor(ytr, levels = c(0, 1))

  s <- list()
  lr <- glmnet(Xtr, ytr, family = "binomial", alpha = 0, lambda = 1 / nrow(Xtr),
               standardize = FALSE, control = list(thresh = 1e-10))          # = sklearn L2 logistic, C = 1
  s$logreg <- as.numeric(predict(lr, Xte, type = "response"))
  set.seed(42)
  kn <- knn(Xtr, Xte, ytr_f, k = 5, prob = TRUE)
  s$knn <- ifelse(kn == "1", attr(kn, "prob"), 1 - attr(kn, "prob"))
  sv <- svm(Xtr, ytr_f, kernel = "linear", cost = 1, scale = FALSE)
  s$svm_linear <- dv_pos(predict(sv, Xte, decision.values = TRUE))
  sr <- svm(Xtr, ytr_f, kernel = "radial", cost = 1, gamma = 1 / ncol(Xtr), scale = FALSE)
  s$svm_rbf <- dv_pos(predict(sr, Xte, decision.values = TRUE))
  set.seed(42)
  rf <- randomForest(Xtr, ytr_f, ntree = 500)
  s$rf <- predict(rf, Xte, type = "prob")[, "1"]
  rt <- rpart(y ~ ., data = data.frame(y = ytr_f, Xtr), method = "class")
  s$tree <- predict(rt, data.frame(Xte), type = "prob")[, "1"]
  nb <- naiveBayes(Xtr, ytr_f)
  s$nb <- predict(nb, Xte, type = "raw")[, "1"]

  for (m in model_keys) {
    thr  <- if (m %in% c("svm_linear", "svm_rbf")) 0 else 0.5
    pred <- as.integer(s[[m]] > thr)
    res7[[length(res7) + 1]] <- data.frame(key = m, fold = f,
                                           bal_acc = bal_acc(yte, pred), auc = auc_r(yte, s[[m]]))
  }
}
res7 <- do.call(rbind, res7)
write.csv(res7, file.path(tab_dir, "07_R_cv_per_fold.csv"), row.names = FALSE)

sum_r <- aggregate(cbind(bal_acc, auc) ~ key, data = res7, FUN = mean)
py7   <- read.csv(file.path(tab_dir, "07_cv_summary.csv"), stringsAsFactors = FALSE)
cmp   <- merge(py7[, c("key", "model", "bal_acc_mean", "auc_mean")], sum_r, by = "key")
names(cmp) <- c("key", "model", "Py_bal_acc", "Py_auc", "R_bal_acc", "R_auc")
cmp <- cmp[order(-cmp$Py_bal_acc), ]
cat("Mean over the 5 shared folds (Python vs R):\n")
print(cmp[, -1], digits = 3, row.names = FALSE)

# -----------------------------------------------------------------------------
# STEP 8: Nested CV in R (logistic regression and random forest), same outer folds
# -----------------------------------------------------------------------------
cat("\n\n=== STEP 8: Nested cross-validation ===\n")

inner_folds <- function(pid, seed = 42) {      # 5 inner folds, grouped by patient
  up <- unique(pid); set.seed(seed)
  m <- setNames(sample(rep(1:5, length.out = length(up))), up)
  unname(m[pid])
}

fit_predict <- function(method, Xtr, ytr, Xte, par) {
  k  <- par$k
  Fv <- f_stat(Xtr, ytr)
  g  <- names(sort(Fv, decreasing = TRUE))[1:k]
  mu <- colMeans(Xtr[, g]); s <- apply(Xtr[, g], 2, sd)
  A  <- scale(Xtr[, g], mu, s); B <- scale(Xte[, g, drop = FALSE], mu, s)
  if (method == "logreg") {
    fit <- glmnet(A, ytr, family = "binomial", alpha = 0, lambda = 1 / (par$C * nrow(A)),
                  standardize = FALSE, control = list(thresh = 1e-10))
    as.numeric(predict(fit, B, type = "response"))
  } else {
    mtry <- if (par$mtry == "sqrt") max(1, floor(sqrt(k))) else max(1, floor(k / 2))
    set.seed(42)
    rf <- randomForest(A, factor(ytr, levels = c(0, 1)), ntree = 300,
                       mtry = mtry, nodesize = par$nodesize)
    predict(rf, B, type = "prob")[, "1"]
  }
}

nested_cv <- function(method, grid) {
  rows <- list(); pred_all <- integer(nrow(X4))
  for (f in 1:5) {
    tr <- folds$fold != f; te <- !tr
    Xo <- X4[tr, ]; yo <- y4[tr]; fid <- inner_folds(folds$patient_id[tr])
    inner_score <- sapply(seq_len(nrow(grid)), function(i) {
      par <- grid[i, , drop = FALSE]
      mean(sapply(1:5, function(j) {
        itr <- fid != j
        sc  <- fit_predict(method, Xo[itr, ], yo[itr], Xo[!itr, , drop = FALSE], par)
        bal_acc(yo[!itr], as.integer(sc > 0.5))
      }))
    })
    best <- grid[which.max(inner_score), , drop = FALSE]
    sc   <- fit_predict(method, Xo, yo, X4[te, , drop = FALSE], best)
    pred <- as.integer(sc > 0.5)
    pred_all[te] <- pred
    rows[[f]] <- data.frame(fold = f, best, inner_best = max(inner_score),
                            bal_acc = bal_acc(y4[te], pred), auc = auc_r(y4[te], sc))
  }
  list(res = do.call(rbind, rows), pred = pred_all)
}

lr_grid <- expand.grid(k = c(5, 10, 20, 50, 100), C = c(0.01, 0.1, 1, 10))
rf_grid <- expand.grid(k = c(5, 10, 20, 50, 100), mtry = c("sqrt", "half"),
                       nodesize = c(1, 3, 5), stringsAsFactors = FALSE)

py8 <- read.csv(file.path(tab_dir, "08_nested_cv_per_fold.csv"), stringsAsFactors = FALSE)
for (m in c("logreg", "rf")) {
  out_r <- nested_cv(m, if (m == "logreg") lr_grid else rf_grid)
  cat(sprintf("\n%s - nested CV (R): balanced accuracy %.3f ± %.3f | AUC %.3f | Python: %.3f\n",
              m, mean(out_r$res$bal_acc), sd(out_r$res$bal_acc), mean(out_r$res$auc),
              mean(py8$bal_acc[py8$key == m])))
  print(out_r$res, digits = 3, row.names = FALSE)
  cat("Confusion matrix (rows = true, columns = predicted; 0 = normal, 1 = tumour):\n")
  print(table(true = y4, predicted = out_r$pred))
  write.csv(out_r$res, file.path(tab_dir, paste0("08_R_nested_", m, ".csv")), row.names = FALSE)
}

# -----------------------------------------------------------------------------
# STEP 9: Interpretation - gene-level cross-checks
# -----------------------------------------------------------------------------
cat("\n\n=== STEP 9: Gene-level cross-checks ===\n")

# (a) Final model refitted in R with Python's chosen settings
fp    <- read.csv(file.path(tab_dir, "08_final_model_params.csv"), row.names = 1)
k_fin <- as.integer(fp["select__k", "value"])
C_fin <- as.numeric(fp["clf__C", "value"])
n     <- nrow(X4)
Fv    <- f_stat(X4, y4)
gfin  <- names(sort(Fv, decreasing = TRUE))[1:k_fin]
mu    <- colMeans(X4[, gfin])
s_pop <- apply(X4[, gfin], 2, sd) * sqrt((n - 1) / n)      # population SD, as in sklearn
A     <- scale(X4[, gfin], mu, s_pop)
fin   <- glmnet(A, y4, family = "binomial", alpha = 0, lambda = 1 / (C_fin * n),
                standardize = FALSE, control = list(thresh = 1e-12))
coef_r  <- setNames(as.numeric(coef(fin))[-1], gfin)
py_coef <- read.csv(file.path(tab_dir, "08_final_model_genes.csv"), row.names = 1)
cmp9 <- data.frame(gene = gfin, R = round(coef_r, 3), Python = round(py_coef[gfin, "coefficient"], 3))
cat("Final model coefficients (R vs Python):\n")
print(cmp9[order(cmp9$R), ], row.names = FALSE)

# (b) Random forest Gini importance across the same 5 folds
imp_list <- list()
for (f in 1:5) {
  tr <- folds$fold != f
  gg <- names(sort(f_stat(X4[tr, ], y4[tr]), decreasing = TRUE))[1:k_chosen]
  set.seed(42)
  rf <- randomForest(X4[tr, gg], factor(y4[tr], levels = c(0, 1)), ntree = 500)
  g_imp <- importance(rf)[, "MeanDecreaseGini"]
  imp_list[[f]] <- g_imp / sum(g_imp)                         # normalised like sklearn
}
all_g   <- unique(unlist(lapply(imp_list, names)))
imp_mat <- sapply(imp_list, function(v) { o <- setNames(rep(0, length(all_g)), all_g); o[names(v)] <- v; o })
imp_r   <- sort(rowMeans(imp_mat), decreasing = TRUE)
cons_py <- read.csv(file.path(tab_dir, "09_gene_consensus.csv"), row.names = 1)
top_r   <- head(names(imp_r), 10)
cat("\nRandom forest Gini importance, top 10 (R vs Python):\n")
print(data.frame(gene = top_r, R = round(imp_r[top_r], 3),
                 Python = round(cons_py[top_r, "rf_gini_importance"], 3)), row.names = FALSE)
cat(sprintf("Spearman correlation of R and Python importances: %.2f\n",
            cor(imp_r[all_g], cons_py[all_g, "rf_gini_importance"], method = "spearman")))
write.csv(data.frame(gene = names(imp_r), rf_gini_importance = imp_r),
          file.path(tab_dir, "09_R_rf_importance.csv"), row.names = FALSE)
cat("\nR analysis complete.\n")                     