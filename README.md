# Finding Patient Subgroups with Covariate-Assisted Bayesian Network Models

![R](https://img.shields.io/badge/R-276DC3?style=flat-square&logo=r&logoColor=white)
![Bayesian](https://img.shields.io/badge/Bayesian-G--Wishart-6A4CE2?style=flat-square)
![MCMC](https://img.shields.io/badge/MCMC-graph_flips_+_stick--breaking-00B894?style=flat-square)
![Data](https://img.shields.io/badge/Data-TCGA_PAAD-F47230?style=flat-square)
![Code](https://img.shields.io/badge/Code-transcribed_from_thesis-00B894?style=flat-square)
![Status](https://img.shields.io/badge/BSc_thesis-B%2B-555555?style=flat-square)

> **In one sentence:** we tested whether side information (gene expression) helps a model split patients into groups that each have their own protein network, first where the right answer is known, then on real cancer data.

**Why it matters outside biology.** The same question appears in customer analytics: do different customer segments behave differently, and does extra information (demographics, channel) help you find those segments? This project is about **segmentation with evidence**: check a method where the truth is known, then be honest about what the real data support.

<p align="center">
  <img src="figures/simulation_ari.png" width="620" alt="ARI by model">
</p>

---

## TL;DR

| | |
|---|---|
| **Question** | Do protein networks differ between patient subgroups, and do RNA covariates help find those subgroups? |
| **Data** | TCGA pancreatic adenocarcinoma (PAAD): 3 RNA covariates and 9 RPPA proteins, **116 matched patients** |
| **Method** | Bayesian Gaussian graphical models with G-Wishart priors, fitted by MCMC in R; three competing models |
| **Simulation (truth known)** | The covariate-assisted model recovered the hidden groups best: **ARI 0.75** vs 0.46 vs 0.10, and the lowest DIC |
| **Real data** | The simpler covariate-only model fit best by DIC (**883.4** vs 892.8); little evidence of distinct subgroups |
| **Takeaway** | A method that wins in simulation does not automatically win on noisy real data, so we reported both |

## 1. Background

Pancreatic cancer has one of the lowest survival rates of any cancer and is driven by many interacting signalling pathways. Standard graphical models assume **one network for all patients**. The PxG-GW model of [Niu, Ni, Pati & Mallick (JASA, 2024)](https://doi.org/10.1080/01621459.2023.2233744) relaxes this: patients with similar covariates are grouped together, and each group gets its own sparse network.

**What we did:** replicated their 3-variable simulation, built a fuller evaluation around it, and applied the three models to TCGA pancreatic cancer data.

## 2. Data

- **Source:** The Cancer Genome Atlas, PAAD cohort (public). 116 patients have both RNA-seq and protein (RPPA) measurements.
- **Covariates X (RNA):** 3 genes from an invasion-related prognostic signature (*LY6D, BCAT1, ITGB6*; Xu et al., 2021), standardised.
- **Responses Y (protein):** 9 proteins on the Akt/mTOR, MAPK, Src and Notch pathways, centred:
  `Akt_pS473` · `mTOR_pS2448` · `MAPK_pT202_Y204` · `Src_pY416` · `Paxillin` · `Notch1` · `Fibronectin` · `MEK1_pS217_S221` · `N-Cadherin`

## 3. Models compared

| Model | Groups patients using | Network |
|---|---|---|
| **PxG-GW** (covariate-assisted) | RNA covariates **and** protein networks | one per group |
| **Covariate-only GW** | RNA covariates | one fixed network |
| **Graph-only GW** | protein networks | one per group, no covariates |

Groups follow a truncated stick-breaking prior (at most 5). Each edge is flipped on or off with a Metropolis-Hastings step using the G-Wishart marginal likelihood (`BDgraph`); precision matrices are then drawn from their posterior.

<details>
<summary><b>Prior and MCMC settings</b></summary>

| Parameter | Value | Role |
|---|---|---|
| `b`, `D` | 3, I | G-Wishart prior |
| `alphaG` | 0.1 | prior edge probability (keeps graphs sparse) |
| `M`, `N` | 1, 5 | stick-breaking concentration, max groups |
| `B` | 1 (simulation), 5 (real data) | edge-flip sweeps per iteration |
| burn-in / kept draws | 500 / 1,000 | MCMC length |

</details>

**Evaluation:** DIC for fit; Adjusted Rand Index (ARI) for grouping; precision, recall and F1 for edge recovery.

## 4. Simulation (truth known)

300 samples, 3 variables, a covariate *x* split into three regimes. Each regime has its own true network, which **switches** at x = −1/3 and x = 1/3.

| Model | DIC ↓ | ARI ↑ | Edge F1 ↑ | Precision | Recall |
|---|---:|---:|---:|---:|---:|
| **PxG-GW** | **2193.3** | **0.750** | **1.000** | 1.000 | 1.000 |
| Covariate-only GW | 2584.6 | 0.456 | 1.000 | 1.000 | 1.000 |
| Graph-only GW | 3189.9 | 0.100 | 0.867 | 0.778 | 1.000 |

<p align="center">
  <img src="figures/edge_inclusion_curves.png" width="560" alt="Posterior edge inclusion probability curves">
  <br><sub>Red: PxG-GW posterior probability of each edge as x changes. Black: the truth. The model finds both switch points without being told where they are.</sub>
</p>

<p align="center">
  <img src="figures/simulation_true_vs_pxg.png" width="440" alt="True graphs vs PxG-GW posterior edge probabilities">
  <br><sub>True network (left) vs PxG-GW posterior edge probabilities (right) in each regime. Red dots: P(edge) &gt; 0.5.</sub>
</p>

**Reading:** ignoring the covariate (graph-only) produces false edges and nearly random groups; joint modelling recovers both.

## 5. Real data: TCGA PAAD (n = 116)

| Model | DIC ↓ | Group sizes |
|---|---:|---|
| Covariate-only GW | **883.4** | 39 · 30 · 20 · 20 · 7 |
| PxG-GW | 892.8 | 105 · 6 · 4 · 1 |
| Graph-only GW | 1891.6 | 109 · 5 · 1 · 1 |

<p align="center">
  <img src="figures/pxg_subtype4_network.png" width="500" alt="Inferred protein network">
  <br><sub>Protein network of the largest PxG-GW group (105 patients). Darker nodes have more connections; the strongest link is Akt–MAPK.</sub>
</p>

**Honest interpretation**

- Both network-based models put almost all patients in **one large group**, so this cohort gives little evidence of distinct network subtypes.
- The covariate-only model fit best by DIC. With 116 patients, 9 proteins and noisy array data, the extra flexibility of PxG-GW did not pay off.
- The strongest edges (e.g. **Akt–MAPK**, **Paxillin–Src**) sit on known pathway cross-talk, a useful sanity check.

## 6. Limitations & next steps

- Small sample and only 9 proteins; results are sensitive to measurement noise.
- One MCMC chain per model; next step: multiple chains and convergence diagnostics.
- Sensitivity analysis on `alphaG` and the number of groups.

## Code

See [`code/`](code): the R code transcribed line by line from the thesis appendix. The model functions are adapted from the supplementary code of Niu et al. (2024); our evaluation framework, the TCGA pipeline and the figures are added on top. A few lines fall between screenshots and are marked in the code; with the one missing line of `LogMarginG()` filled in, the simulation reproduces the table in Section 4 exactly. Details in [`code/README.md`](code/README.md).

## Credits

Joint BSc thesis by **Tangxin Yin** and **Chen JunPei**, supervised by **Li Qiong**, Hong Kong Baptist University, March 2025 to February 2026. We worked on every stage together; Tangxin ran most of the simulation study.

## References

1. Niu, Y., Ni, Y., Pati, D. & Mallick, B. K. (2024). Covariate-assisted Bayesian graph learning for heterogeneous data. *Journal of the American Statistical Association*, 119(547), 1985–1999. https://doi.org/10.1080/01621459.2023.2233744
2. Mohammadi, A. & Wit, E. C. (2015). Bayesian structure learning in sparse Gaussian graphical models. *Bayesian Analysis*, 10(1), 109–138. (BDgraph package)
3. Xu, D. et al. (2021). Systematic analysis of an invasion-related 3-gene signature and its validation as a prognostic model for pancreatic cancer. *Frontiers in Oncology*, 11, 759586.
4. The Cancer Genome Atlas (TCGA), PAAD cohort, National Cancer Institute.
