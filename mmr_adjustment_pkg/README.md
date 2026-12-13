# Covariate adjustment of the panel鈥揗MR association in GSE39582

This folder contains the code and outputs for the analysis requested during peer
review: whether the association between the 20-gene panel score and mismatch
repair (MMR) status survives adjustment for the clinicopathological features that
co-occur with dMMR, in particular tumour location and molecular status.

Histological grade and mucinous histology are **not reported at the sample level
in any of the three cohorts** used in this study, so they could not be tested.
Tumour location, TNM stage, adjuvant chemotherapy, BRAF, KRAS, CIMP and CIN status
are available in GSE39582, which is the only one of the three cohorts that carries
these annotations.

## What the script does

The panel score is computed exactly as in the main analysis of the manuscript:

* GEO series matrix, GPL570, probes annotated to the 20 panel genes
* `log2(x + 1)` applied when the value range exceeds 50
* per gene, the probe with the highest mean expression is kept
* per gene z-score across samples, then `panel = mean(z[17 UP]) - mean(z[3 DOWN])`

Five nested logistic models are then fitted for the outcome **dMMR versus pMMR**,
with pMMR as the reference level, so an odds ratio above 1 means a higher score is
associated with a higher probability of dMMR:

| model | covariates |
|-------|------------|
| M1 | panel |
| M2 | panel + age + sex + TNM stage + adjuvant chemotherapy |
| M3 | M2 + tumour location (proximal vs distal) |
| M4 | M3 + BRAF mutation + KRAS mutation |
| M5 | M4 + CIMP status + CIN status |

The odds ratio for the panel score is expressed **per standard deviation**.

## Panel definition

```
UP   (17 genes): FXYD3 CD55 TSPAN1 CYP3A5 GSN PDZK1IP1 AGR3 MUC1 PLAC8 CEACAM1
                 EMP1 SDCBP2 F3 REG4 FCGBP DUOX2 KLK10
DOWN ( 3 genes): BCL11A PABPC1L CPNE7
```

## Requirements

R >= 4.2 and the following packages:

```r
install.packages("BiocManager")
BiocManager::install(c("pROC", "AnnotationDbi", "hgu133plus2.db"))
```

The script stops with an installation hint if any of these are missing, and it
writes `session_info.txt` on every run.

## Input

The GSE39582 series matrix, which is not bundled here because of its size:

```bash
wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE39nnn/GSE39582/matrix/GSE39582_series_matrix.txt.gz
```

## Running the script

```bash
Rscript mmr_covariate_adjustment.R \
    --gse39582 /path/to/GSE39582_series_matrix.txt.gz \
    --output   /path/to/output_directory
```

`--output` defaults to `./mmr_adjustment_output`.

## Outputs

| file | content |
|------|---------|
| `mmr_adjustment_models.csv` | for each model: n, number of dMMR cases, odds ratio per SD of the panel score, 95% CI, P value |
| `mmr_adjustment_crosstabs.csv` | each covariate crossed with MMR status |
| `mmr_adjustment_descriptives.csv` | covariate distributions in the analysed tumours |
| `mmr_adjustment_log.txt` | console log of the run |
| `session_info.txt` | `sessionInfo()` of the run |

## Expected results

| model | n | dMMR | OR per SD | 95% CI | P |
|-------|---|------|-----------|--------|---|
| M1 panel only | 519 | 75 | 2.83 | 2.09鈥?.82 | 1.4e-11 |
| M2 + age, sex, stage, chemo | 501 | 73 | 2.82 | 2.04鈥?.90 | 3.7e-10 |
| M3 + tumour location | 501 | 73 | 2.40 | 1.72鈥?.35 | 3.1e-07 |
| M4 + BRAF, KRAS | 445 | 70 | 1.95 | 1.33鈥?.86 | 6.4e-04 |
| M5 + CIMP, CIN | 396 | 62 | 1.56 | 1.00鈥?.45 | 0.052 |

Tumour location and the molecular covariates are strongly associated with dMMR in
GSE39582 and by themselves separate the two groups: dMMR accounts for 27.0% of
proximal and 5.8% of distal tumours, and for 68.9% of BRAF-mutant and 10.0% of
BRAF-wild-type tumours. Adjusting for them attenuates the panel association but
does not abolish it; only in the most fully adjusted model does the confidence
interval reach unity.

## Reference

Yan P, Tian F. A 20-gene transcriptomic panel derived from quiescent cancer stem
cell models captures an epithelial differentiation state rather than stemness in
colorectal cancer. Manuscript under review.
