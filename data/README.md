# Data

## Source
- **Dataset:** GSE19804 — *Genome-wide screening of transcriptional modulation in non-smoking female lung cancer in Taiwan*
- **Repository:** NCBI Gene Expression Omnibus (GEO) — https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE19804
- **Platform:** GPL570 — Affymetrix Human Genome U133 Plus 2.0 Array
- **Organism:** *Homo sapiens*
- **Samples:** 120 (60 NSCLC tumour + 60 paired adjacent normal lung tissue, from 60 non-smoking women)
- **Original study:** Lu TP, Tsai MH, Lee JM, Hsu CP, Chen PC, et al. (2010). Identification of a novel biomarker, SEMA5A, for non-small cell lung carcinoma in nonsmoking women. *Cancer Epidemiology, Biomarkers & Prevention*, 19(10), 2590–2597. PMID: 20802022. DOI: [10.1158/1055-9965.EPI-10-0332](https://doi.org/10.1158/1055-9965.EPI-10-0332). Follow-up / Secondary study: Lu TP, Hsiao CK, Lai LC, Tsai MH, Hsu CP, Lee JM, Chuang EY. (2015). Identification of regulatory SNPs associated with genetic modifications in lung adenocarcinoma. BMC Research Notes, 8, 92. PMID: 25889623. DOI: 10.1186/s13104-015-1053-8

## Files (in `data/raw/`, not committed — regenerate with the script)
| File | Description |
|---|---|
| `GSE19804_series_matrix.txt.gz` | Processed expression values + sample metadata |
| `GPL570.annot.gz` | Probe-to-gene annotation for GPL570 |

Download with:

    bash scripts/01_download_data.sh

File integrity can be verified with `md5sum -c data/CHECKSUMS.md5`.

## Sample structure
- 60 patients, each with one tumour (`Lung Cancer <ID>T`) and one adjacent normal (`Lung Normal <ID>N`) sample — confirmed paired.

## Date downloaded
2026-12-12
