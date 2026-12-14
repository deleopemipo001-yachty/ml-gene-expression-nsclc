# Machine Learning Classification of NSCLC vs Normal Lung Tissue (GSE19804)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25174558.svg)](https://doi.org/10.5281/zenodo.25174558)

A complete, reproducible and leakage-safe machine-learning workflow for human gene expression data, implemented in **Python** and **R** with matching results.

**Key result:** a 5-gene logistic regression (SPOCK2, RTKN2, CA4, NCKAP5, GOLM1) classifies non-small cell lung cancer (NSCLC) tumour vs paired adjacent normal lung tissue with a **nested cross-validated balanced accuracy of 0.958 ± 0.029 (ROC-AUC 0.989)**, significantly better than chance (permutation p = 0.005).

---

## Dataset

| Property | Value |
|---|---|
| Source | NCBI GEO [GSE19804](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE19804) |
| Original study | Lu TP *et al.* (2010). *Cancer Epidemiol. Biomarkers Prev.* 19(10):2590–2597. [doi:10.1158/1055-9965.EPI-10-0332](https://doi.org/10.1158/1055-9965.EPI-10-0332) |
| Organism | *Homo sapiens* |
| Platform | Affymetrix Human Genome U133 Plus 2.0 (GPL570), 54,675 probe sets |
| Samples | 120 = 60 tumour + 60 paired adjacent normal, from 60 non-smoking women (Taiwan) |
| Values | RMA/quantile-normalised by the authors, log2 scale, no missing values |

The raw data are **not** stored in the repository. They are downloaded by a script and verified with MD5 checksums (see [`data/README.md`](data/README.md)).

## Workflow

| Step | What was done |
|---|---|
| 1. Data | Scripted download from GEO; checksums recorded |
| 2. Understanding | Labels and patient IDs extracted from sample titles; pairing verified (60 × 2) |
| 3. Preprocessing | Probe → gene mapping, removal of control/unannotated/multi-gene probes, max-mean probe per gene (20,848 genes), unsupervised expression and variance filters (5,000 genes). No re-normalisation (data already RMA/log2) |
| 4. EDA | PCA, t-SNE, correlation heatmap, outlier check, paired t-tests and limma (descriptive only) |
| 5. Feature selection | ANOVA F-test filter inside a pipeline, refitted in every fold; one-standard-error rule chose 10 genes; LASSO comparison; random-label leakage experiment |
| 6. Clustering | K-means and hierarchical clustering on PC1–PC10; agreement with labels (ARI) |
| 7. Models | Baseline, logistic regression, k-NN, linear/RBF SVM, random forest, decision tree, Naive Bayes; 10 × 5-fold patient-grouped CV |
| 8. Evaluation | Confusion matrices, hard-sample analysis, nested-CV tuning, permutation test, final model |
| 9. Interpretation | Gene importance from three lines of evidence, coefficient/correlation analysis, literature context, limitations |

**Leakage control:** both samples from a patient are always in the same fold, and scaling, gene selection and tuning are fitted on training samples only. Selecting genes on all samples before cross-validation produced 0.64 balanced accuracy on *random* labels, versus 0.51 when done correctly.

## Main results

| Analysis | Result |
|---|---|
| PCA | PC1 (23.9%) separates tumour from normal without labels; 57/60 patients shift the same way |
| Differential expression | 3,911 / 5,000 genes at FDR < 0.05; 776 lower and 343 higher in tumour (\|log2FC\| ≥ 1) |
| Clustering | 90–92% agreement with labels (ARI 0.64–0.69; Ward best) |
| Classification (10 × 5-fold CV) | Six models tied at 0.954–0.960 balanced accuracy; decision tree 0.925; baseline 0.500 |
| Tuning (nested CV) | Changed the main models by ≤ 1 sample; decision tree improved 0.892 → 0.925 |
| Final model | 5-gene L2 logistic regression: balanced accuracy 0.958 ± 0.029, ROC-AUC 0.989 |
| Permutation test | Real 0.958 vs null mean 0.500 (max 0.642); p = 0.005 |
| Hard samples | 5 samples (P097T, P152T, P139N, P103N, P189N) misclassified by most models; all were also misclustered without labels |
| Python vs R | Identical labels, matrices, selected genes, clusterings and DE results; near-identical models (coefficients within 0.01) |

![PCA](results/figures/04_pca_panels.png)
![Model comparison](results/figures/07_model_comparison.png)
![Gene importance](results/figures/09_gene_importance.png)

### Key genes

| Gene | Direction in tumour | Selected (of 50 training sets) | Final-model coefficient |
|---|---|---|---|
| SPOCK2 | lower | 100% | −3.50 |
| RTKN2 | lower | 100% | −1.00 |
| GOLM1 | higher | 80% | +2.63 |
| NCKAP5 | lower | 100% | +0.12 |
| CA4 | lower | 100% | +0.07 |
| COL10A1 | higher | 74% | – |

The top genes are strongly correlated (|r| = 0.75–0.94), so individual coefficients describe each gene's contribution *given the others* (CA4 and NCKAP5 are negative when used alone). Classification performance does not imply that these genes cause cancer or are clinical biomarkers.

## Repository structure

```
data/
  README.md                 dataset source, citation, checksums
  CHECKSUMS.md5
  raw/                      downloaded files (not committed)
  processed/                sample metadata, filtered expression matrix, CV folds
scripts/01_download_data.sh
notebooks/01_analysis.ipynb Python analysis (Steps 2-9) with explanations
R/analysis.R                corresponding R analysis and cross-checks
results/figures/            all figures (Python: NN_*.png, R: NN_R_*.png)
results/tables/             all tables (metrics, genes, predictions)
report/                     short report and presentation
environment.yml             conda environment (Python 3.11 + R 4.3)
```

## How to reproduce

Requires conda/mamba (tested on Ubuntu 22.04 under WSL2).

```bash
git clone https://github.com/deleopemipo001-yachty/ml-gene-expression-nsclc.git
cd ml-gene-expression-nsclc
mamba env create -f environment.yml
conda activate ml-geneexp

bash scripts/01_download_data.sh          # downloads GSE19804 + GPL570 annotation (~30 MB)
md5sum -c data/CHECKSUMS.md5              # both files should print OK

jupyter lab                               # open notebooks/01_analysis.ipynb -> Kernel > Restart Kernel and Run All Cells
Rscript R/analysis.R                      # run AFTER the notebook; it cross-checks against the Python outputs
```

The full notebook takes about 10–15 minutes (nested CV and the permutation test are the slowest parts). All random steps use fixed seeds.

## Limitations

One cohort (non-smoking Taiwanese women, mostly stage I); no independent validation; 120 samples; older microarray platform; the gene list is one of several equally accurate choices; the five hard samples remain unexplained. See Step 9 of the notebook and the report for details.

## Citation

Abdul-Waliyy, A. (2026). *Machine Learning Classification of NSCLC vs Normal Lung Tissue (GSE19804)* (v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25174558

If you use this work, please cite it using the metadata in [`CITATION.cff`](CITATION.cff), and cite the original dataset (Lu *et al.*, 2010).

## Author

Ayandiran Abdul-Waliyy — ORCID [0009-0008-1530-1726](https://orcid.org/0009-0008-1530-1726)

## Licence

MIT — see [`LICENSE`](LICENSE).
