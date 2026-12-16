# blood-methylation-comorbidity

R functions, analysis code, run logs and figure source data for the study

**Calibrated concordance analysis for cross-disorder comparison of blood DNA methylation: positive controls, permutation nulls and validated detection limits**

Calibrated concordance analysis compares the genome-wide case-control effect vectors of two cohorts by Spearman correlation against a label-permutation null that preserves the structure of the permuted cohort. Every comparison reports a critical value and a detection limit, and a spike-in experiment checks both. In the study the framework is applied to peripheral-blood DNA methylation in Parkinson's disease, schizophrenia, Alzheimer's disease, major depressive disorder and inflammatory bowel disease. Each disorder is represented by two independent public cohorts, so that within-disease replication calibrates every cross-disease comparison.

| Disorder | Cohorts (GEO) |
|---|---|
| Parkinson's disease | GSE145361, GSE111629 |
| Schizophrenia | GSE84727, GSE80417 |
| Alzheimer's disease | GSE338167, GSE144858 |
| Major depressive disorder | GSE198904, GSE273970 |
| Inflammatory bowel disease | GSE87648, GSE112611 |

## Using the framework on other cohorts

`R/calibrated_concordance.R` contains three functions in base R:

| Function | Purpose |
|---|---|
| `cc_effects()` | effect vector of an exposure in one cohort (one coefficient per feature) |
| `cc_test()` | concordance of a cohort with the effect vector of another cohort: Spearman correlation, permutation null, one-sided P value, critical value and detection limit |
| `cc_spikein()` | spike-in experiment for a comparison made with `cc_test()`: type I error, power at the detection limit and empirical detection limit |

Inputs are a numeric matrix (features in rows, samples in columns, with row names), the model matrix of the cohort with the exposure column and all covariates, and the named effect vector of the other cohort. `examples/example_simulated.R` runs the three steps on simulated data in a few seconds and lists the expected output:

```
Rscript examples/example_simulated.R
```

## Contents

| Path | Content |
|---|---|
| `R/` | the functions of the framework |
| `examples/` | worked example on simulated data |
| `scripts/` | 74 R scripts and 1 shell script: the complete analysis of the study |
| `output/logs/` | run logs: the last run of every script that writes a log |
| `output/53_figures/` | CSV files with the plotted values of all figures |
| `output/58_spikein/` | result tables of the spike-in validation and the concordance of every replicate (`replicates_<cohort>.rds`) |

Raw data are not included. All data sets are public and are downloaded from GEO by the download scripts (`03_download_data.R`, `03b_download_panel2.R`, `03c_fix_gse198904.R`).

## Figures of the article and their source data

The figure files keep the numbers under which the scripts write them. In the article the figures are numbered in order of citation:

| Article | Written as | Source data in `output/53_figures/` |
|---|---|---|
| Fig. 1 | Fig1 | `source_data_Fig1.csv` |
| Fig. 2 | Fig7 | `source_data_Fig7a.csv`, `source_data_Fig7b.csv` |
| Fig. 3 | Fig4 | `source_data_Fig4.csv` |
| Fig. 4 | Fig2 | `source_data_Fig2.csv`, `source_data_Fig2a_trend.csv` |
| Fig. 5 | Fig3 | `source_data_Fig3.csv` |
| Fig. 6 | Fig5 | `source_data_Fig5.csv`, `source_data_Fig5_pairs.csv`, `source_data_Fig5b.csv` |
| Fig. 7 | Fig6 | `source_data_Fig6.csv` |
| Supplementary Fig. S1 | FigS1 | `source_data_FigS1.csv` |
| Supplementary Fig. S2 | FigS2 | `source_data_FigS2.csv` |
| Supplementary Fig. S3 | FigS6 | `source_data_FigS6.csv` |
| Supplementary Fig. S4 | FigS5 | `source_data_FigS5.csv` |
| Supplementary Fig. S5 | FigS3 | `source_data_FigS3.csv`, `source_data_FigS3_quality.csv` |
| Supplementary Fig. S6 | FigS4 | `source_data_FigS4.csv`, `source_data_FigS4_sex.csv` |

## Environment

R 4.4.1 in RStudio on Windows 11. The versions of the key packages are listed at the end of the logs. The functions in `R/` and the example need base R only.

## How the scripts are organised

1. Scripts are numbered in the order in which they were written and run. Files starting with `00_` are shared components (logging, matrix reader, plotting).
2. Scripts 30-59 are the analyses of the ten-cohort, five-disorder panel reported in the article. The header of `55_run_after_dedup.R` lists the final order of the downstream steps (54, 39-47, 50-53) and their dependencies. `53_manuscript_figures.R` produces the figures written as Fig1-Fig6 and FigS1-FigS6 and their source data.
3. Scripts 56 and 57 are two sensitivity analyses: exclusion of the six sex-discordant samples of GSE87648 (56), and the forty cross-disease comparisons under models that include the sample-quality index (57).
4. Script 58 is the spike-in validation of the permutation test and of the detection limits in all 45 cohort pairings; script 59 draws its figure (written as Fig7). The permutation, concordance and spike-in code of scripts 39, 45, 46 and 58 is what `R/calibrated_concordance.R` provides as functions.
5. Scripts 00-17 cover data acquisition, quality control, covariates and the cohort-level models of the first set of cohorts. Four of these cohorts (GSE145361, GSE111629, GSE87648, GSE112611) are part of the final panel, and their models originate from these steps (re-determined in 37, 38 and 54).
6. Scripts 18 and 20-28 belong to an earlier, exploratory stage restricted to Parkinson's disease and inflammatory bowel disease (with schizophrenia as a negative control); scripts 19-19e and 29 document the search for and selection of additional cohorts. Their results are not reported in the article. They are retained so that the repository is the complete record of the project.
7. The log of `21_composition_probe.R` ends with an error; the cause is described and corrected in `22_compositional.R`.

## Language and paths

The analyses up to step 55 were run with comments, messages and labels in Chinese. For this repository:

- Comments and character strings containing Chinese text, and one quoted argument name in `50_overlap_screen.R`, were translated into English. All other code tokens are identical to the versions that produced the results (compared token by token with the R parser). The translated scripts were not re-run. Scripts 56 to 59 were written in English.
- The logs are the logs of the original runs. Their text was translated with the message templates of the translated scripts; no number was altered, and lines without Chinese text are unchanged.
- The text labels in three source data files (Fig2, FigS4, FigS4_sex) were translated in the same way.
- Local directory names were replaced by neutral ones. Before re-running, set `PROJ_ROOT` (`"C:/blood_methylation_project"`) and `DATA_ROOT` (`"D:/blood_methylation_data"`) at the top of each script to existing directories. The three download scripts write to their own `DATA_ROOT` (`"C:/blood_methylation_download"`).

## Citation

Please cite the archived release of this repository (see `CITATION.cff`). The reference to the article will be added on publication.

## License

MIT, see `LICENSE`.
