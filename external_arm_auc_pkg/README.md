# Arm-level decomposition of the 20-gene panel in the two external cohorts

This folder contains the code and outputs for the analysis requested during peer
review: whether the three downregulated genes of the panel discriminate
mismatch repair (MMR) status as well as, or better than, the full 20-gene panel
in the external validation cohorts **GSE13294** and **GSE13067**.

GSE39582 is not re-scored here. It is the cohort in which the observation was
originally made and it is analysed with the pipeline already described in the
manuscript; the question under review concerns the two external cohorts.

## What the script does

For each cohort the script computes three scores:

| score | definition |
|-------|------------|
| `panel` | `mean(UP) - mean(DOWN)` |
| `up_arm` | `+mean(UP)` |
| `down_arm` | `-mean(DOWN)` |

The sign of the downregulated arm is flipped exactly once. `BCL11A`, `PABPC1L`
and `CPNE7` are expressed at **lower** levels in MSI tumours, so the raw mean of
those three genes points in the opposite direction to the panel. After the flip
every score has the same orientation: a higher value means a higher probability
of MSI/dMMR. Without the flip the downregulated arm would report an AUC of
roughly `1 - AUC`.

The script then reports, for each score, the AUC with its DeLong 95% confidence
interval, and runs DeLong tests for the comparisons *down arm vs panel*,
*up arm vs panel* and *down arm vs up arm*.

## Panel definition

```
UP   (17 genes): TSPAN1 MUC1 REG4 EMP1 FXYD3 SDCBP2 PDZK1IP1 GSN F3 CEACAM1
                 CD55 AGR3 PLAC8 FCGBP CYP3A5 KLK10 DUOX2
DOWN ( 3 genes): BCL11A PABPC1L CPNE7
```

## Data sources and processing

| cohort | input | processing |
|--------|-------|------------|
| GSE13294 | `curatedCRCData::GSE13294_eset` | gene symbols in rownames, log scale; no probe mapping, no further normalisation |
| GSE13067 | `curatedCRCData::GSE13067_eset` | as GSE13294 |

These are the same gene-level objects used in the original external validation.
Scores are the plain difference between the mean expression of the up genes and
the mean expression of the down genes, so the full-panel AUCs reproduce the
published values exactly (0.703 for GSE13294, 0.742 for GSE13067). The script
also prints the names of any panel gene that is absent from a cohort; all 17 up
genes and all 3 down genes are present in both cohorts.

## Requirements

R >= 4.2 and the following packages:

```r
install.packages("BiocManager")
BiocManager::install(c("pROC", "curatedCRCData", "Biobase"))
```

The script stops with an installation hint if any of these are missing, and it
writes `session_info.txt` on every run so that versions can be verified.

## Running the script

```bash
Rscript external_arm_auc.R --output /path/to/output_directory
```

`--output` defaults to `./external_arm_auc_output` in the current working
directory. No input files need to be downloaded: both cohorts are read from the
`curatedCRCData` Bioconductor package.

## Outputs

| file | content |
|------|---------|
| `external_arm_auc_by_cohort.csv` | one row per cohort: n, MSI/MSS counts, AUC and 95% CI for the panel and for each arm, the three DeLong P values, and the logical flag `down_gt_panel` |
| `external_arm_auc_genes.csv` | per cohort and per gene: mean expression in MSI and in MSS tumours, the difference, and which group is higher |
| `external_arm_auc_scores.csv` | per sample: `mean_up`, `mean_down`, `up_arm`, `down_arm`, `panel` |
| `session_info.txt` | `sessionInfo()` from the run |
| `external_arm_auc_log.txt` | console log of the run |

## Expected results

| cohort | n (MSI/MSS) | panel AUC | up arm AUC | down arm AUC | down vs panel (DeLong P) | down higher than panel |
|--------|-------------|-----------|------------|--------------|--------------------------|------------------------|
| GSE13294 | 155 (78/77) | 0.703 | 0.668 | 0.693 | 0.72 | no |
| GSE13067 | 74 (11/63) | 0.742 | 0.609 | 0.823 | 0.030 | yes |

Across the two external cohorts the downregulated arm lies between 0.694 and 0.823
and the upregulated arm between 0.609 and 0.668. The downregulated arm reaches a
higher AUC than the full panel in GSE13067 and a slightly lower one in GSE13294;
neither difference at the level of the full panel is large, but in both cohorts
the downregulated arm clearly exceeds the upregulated arm.

## Reference

Yan P, Tian F. A 20-gene transcriptomic panel derived from quiescent cancer stem
cell models captures an epithelial differentiation state rather than stemness in
colorectal cancer. Manuscript under review.
