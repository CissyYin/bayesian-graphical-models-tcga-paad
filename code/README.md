# Code

| File | Purpose |
|---|---|
| `pxg_gw_functions.R` | Model functions: `PxG_GW()`, `CovOnly_GW()`, `GraphOnly_GW()`, `GraphEst()` and helpers |
| `01_simulation_study.R` | Simulation study (thesis Chapter 5): data generation, model fitting, ARI / F1, figures |
| `02_real_data_analysis.R` | TCGA PAAD analysis (thesis Chapter 4): DIC, cluster sizes, heatmaps, networks |

## Where this code comes from

All three files are transcribed line by line from the code screenshots in the thesis appendix. Nothing was added to the code. The only changes are:

- file paths: the original paths pointed to folders on the authors' computer (`/Users/pei/Desktop/FYP/...`); they are now relative paths (`pxg_gw_functions.R`, `data/...`);
- the original R Markdown file is split into `pxg_gw_functions.R` and `02_real_data_analysis.R` (in the original, the functions came directly before the real-data code);
- comments written in Chinese are translated into English.

The model functions are **adapted from the supplementary code of Niu, Ni, Pati & Mallick (2024), JASA** ([doi:10.1080/01621459.2023.2233744](https://doi.org/10.1080/01621459.2023.2233744)), and the simulation set-up replicates the 3-variable example in their Section 4.1. Our additions are the evaluation framework (ARI, per-regime precision / recall / F1, true-vs-inferred heatmaps), the post-hoc graph estimate for the covariate-only model, the TCGA PAAD pipeline and model comparison, and the network figures.

## Lines not visible in the thesis

Some lines fall between two screenshots and are marked `## [... not visible ...]` in the code:

- first lines of each file (headers / library calls) and lines 111–117 of the simulation script;
- **line 106 of `pxg_gw_functions.R`**: the last line of `LogMarginG()`;
- **the definition of `make_graph_from_P()`**, which `02_real_data_analysis.R` uses for the network plots.

Because of the last two gaps, the scripts as shown in the thesis do not run to the end. They will run once these lines are restored from the authors' original files.

## Check against the thesis

To check the transcription, we temporarily filled in line 106 (as the difference of the two log normalising constants it computes) and re-ran `01_simulation_study.R`. It reproduced the thesis results exactly:

| Model | DIC | ARI | Edge F1 |
|---|---:|---:|---:|
| PxG-GW | 2193.304 | 0.750 | 1.000 |
| Covariate-only GW | 2584.573 | 0.455 | 1.000 |
| Graph-only GW | 3189.946 | 0.100 | 0.867 |

`02_real_data_analysis.R` was proofread line by line against the screenshots; the TCGA files are not included.

## Requirements

```r
install.packages(c("BDgraph", "huge", "invgamma", "mclust", "ggplot2", "ggpubr",
                   "reshape2", "cowplot", "igraph"))
```

Real-data files expected in `data/` (public TCGA data, not included): `rna_selected.csv` (samples × LY6D, BCAT1, ITGB6) and `protein.csv` (samples × 9 RPPA proteins).

## Known issue

In `getlogTotLikeX()` and `getlogTotLike()` the line `lgoTotX = logTotX + ...` has a typo, so the covariate part of the log-likelihood stays 0 in the DIC. It is left as in the thesis.
