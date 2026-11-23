# Simultaneous Prediction Regions for Latent Variables in Factor Analytic Models

R code accompanying the paper *Simultaneous Prediction for Latent Variables in Factor Analytic Models* (Wang, Hui, Tanaka and Welsh).

The code fits factor analytic (FA) models, computes prediction mean squared error (PMSE) matrices for general mixed parameters, and constructs four kinds of prediction regions:

| Abbreviation | Method |
|---|---|
| BS | Bootstrap simultaneous prediction region (SPR), Section 3 |
| MC | Monte-Carlo SPR, Section 4.1 |
| BO | Bonferroni SPR, Section 4.2 |
| CPR / PPR | Pointwise prediction region, Section 2.1 |

## Folder structure

```
code-SPFAM/
├── functions/
│   ├── fast_fa.R                        # FA model fitting and factor score prediction
│   ├── PMSE_functions.R                 # PMSE matrices G1 and G2 (equation 2.4)
│   └── SPR_Functions.R                  # Get_PIs_joint(): all four regions for one simulated dataset
├── simulations/
│   ├── LVM_joint_parallel.R             # Simulation study (Section 5), one setting per run
│   ├── SPR_assess.R                     # ECP, AV and AVV summaries, Figure 1
│   ├── G1/                              # Results using the leading PMSE term G1
│   └── G1plusG2/                        # Results using the full PMSE G1 + G2
├── applications/
│   ├── Coffee_Qlty_By_Country.csv       # Coffee bean quality data (Section 6)
│   ├── coffee-bean-visualisation.R      # Figure 2
│   ├── coffee-bean-application1Lvs.R    # One-factor model, Figure 3 (and Figure 2)
│   └── coffee-bean-application-joint.R  # Two-factor model, Figure 4
└── plots-manuscript/                    # All figures are saved here (created by the scripts)
```

## Requirements

The code was developed with R 4.5. Install the packages with:

```r
install.packages(c(
  "tidyverse", "Matrix", "mvtnorm", "here",
  "doParallel", "foreach",
  "ggh4x", "ggforce", "patchwork", "scales"
))
```

## Getting started

Every script locates its files with `here::i_am()`, so all paths are relative to the `code-SPFAM/` folder. Start R with the working directory set to `code-SPFAM/` (or any folder inside it) and source a script, for example:

```r
setwd("path/to/code-SPFAM")
source("applications/coffee-bean-visualisation.R")
```

## Simulation study (Section 5 and SM Section S3)

### Step 1: generate results for one setting

`simulations/LVM_joint_parallel.R` runs `I = 1000` simulated datasets for one combination of sample size `n`, number of responses `p` and variance explained `VE`. Set these three values at the top of the script:

```r
p  <- 20    # number of responses: 10 or 20
n  <- 200   # sample size: 50, 100, 200, 500 or 1000
VE <- 0.9   # variance explained: 0.3, 0.5, 0.7 or 0.9
```

The paper uses all 40 combinations of these values. The remaining settings match Section 5: `m = 2` factors, `q = 3` covariates, `B = 1000` bootstrap samples (`no.boot`), `S = 1000` Monte-Carlo samples and nominal level `1 - alpha = 0.95`. The true loading matrix, regression coefficients and covariates are generated once with `set.seed(42)`, and replicate `i` uses `set.seed(i + 1000)`. The replicates run in parallel on `detectCores() - 1` workers.

The PMSE approximation is chosen through `use_g2` in the call to `Get_PIs_joint()`, together with the output folder and file name ending at the bottom of the script:

| Results for | `use_g2` | Output folder (`results_dir`) | File name ending |
|---|---|---|---|
| Leading term G1 (Figure 1, SM Tables 1–2) | `FALSE` | `"G1"` | `".rds"` |
| Full PMSE G1 + G2 (SM Tables 3–4) | `TRUE` | `"G1plusG2"` | `"g1g2.rds"` |

The script is currently set up for the G1 + G2 results. Each run saves one RDS file (described below) and prints the run time together with a quick summary of the coverage and volumes.

### Step 2: summarise all settings

`simulations/SPR_assess.R` reads every result file in one folder and computes the three performance metrics of Section 5. Choose the folder at the top of the script:

```r
pmse_version <- "G1"        # or "G1plusG2"
```

The script produces:

- `simulation_results`: a table with one row per setting and method (40 settings × 4 methods = 160 rows), containing the values reported in SM Tables 1–4;
- `plots-manuscript/SPR_simulation_summary_<pmse_version>.pdf`: Figure 1 when `pmse_version = "G1"`.

## RDS files

### Per-setting result files

```
simulations/G1/n<n>_p<p>_VE<VE>.rds            e.g. n50_p10_VE0.3.rds
simulations/G1plusG2/n<n>_p<p>_VE<VE>g1g2.rds  e.g. n50_p10_VE0.3g1g2.rds
```

Each folder holds 40 files, one per combination of `n`, `p` and `VE`. Each file is a data frame with one row per simulated dataset and prediction target, giving `I × L = 1000 × n` rows. The prediction target `l` is the bivariate factor score `(f_l1, f_l2)` of unit `l`, so `L = n`.

| Column | Description |
|---|---|
| `simu_round` | Simulated dataset (replicate) index, 1 to 1000 |
| `levels_id` | Prediction target index `l`, 1 to `L` |
| `M_distance` | Mahalanobis distance between the EBLUP and the true target, standardised by the estimated PMSE matrix |
| `BS_coverage`, `MC_coverage`, `BO_coverage`, `CPR_coverage` | Coverage indicators (`TRUE`/`FALSE`) for each method in that replicate |
| `cv_BS`, `cv_MC`, `cv_BO`, `cv_CPR` | Critical value of each method in that replicate, shared by all `L` targets |
| `Volume_BS`, `Volume_MC`, `Volume_BO`, `Volume_CPR` | Volume of the prediction ellipse for target `l`: `pi * cv^2 * sqrt(det(PMSE))` |

`SPR_assess.R` turns these into the metrics of Section 5:

- **ECP** (empirical simultaneous coverage probability): the proportion of replicates in which all `L` targets are covered;
- **AV** (average volume): the mean of the volume column over all replicates and targets;
- **AVV** (average variance of volume): the variance of the volume across replicates for each target, averaged over the `L` targets.

### Summary files

`simulations/G1/simu_results_all.rds` and `simulations/G1plusG2/simu_results_all.rds` each contain the complete summary table for their folder (160 rows), in the same format as `simulation_results`:

| Column | Description |
|---|---|
| `n`, `p`, `VE` | Simulation setting |
| `I` | Number of simulated datasets (1000) |
| `L` | Number of prediction targets (`n`) |
| `Method` | `BS`, `MC`, `BO` or `CPR` |
| `ECP`, `AV`, `AVV` | Performance metrics described above |

## Coffee bean application (Section 6)

`applications/Coffee_Qlty_By_Country.csv` has one row per country (n = 34). The columns `AVG_Aroma`, `AVG_Flavor`, `AVG_Aftertaste`, `AVG_Acidity`, `AVG_Body`, `AVG_Balance`, `AVG_Uniformity`, `AVG_Clean.Cup` and `AVG_Sweetness` are the country-level average ratings of the p = 9 sensory attributes and form the response matrix. `Rec_Cnt` gives the number of rated coffee samples per country. The ratings originate from the [Coffee Quality Institute database](https://www.kaggle.com/datasets/adampq/coffee-quality-with-locations-of-origin?resource=download).

| Script | Model | Output (in `plots-manuscript/`) | Figure |
|---|---|---|---|
| `coffee-bean-visualisation.R` | Exploratory plots | `raw_coffee_quality_visualisation.pdf` | Figure 2 |
| `coffee-bean-application1Lvs.R` | One factor (m = 1) | `coffee_application_combined_d1.pdf` | Figure 3 |
| `coffee-bean-application-joint.R` | Two factors (m = 2) | `coffee_application_combined_joint.pdf` | Figure 4 |

Both model scripts use an intercept-only design, `B = 10,000` bootstrap samples, the leading PMSE term G1 and nominal level 0.95 (seeds 123 and 42 respectively). Useful objects after running them:

- `est_VE`: the estimated proportion of variance explained;
- `Lambdahat`: the estimated loading matrix;
- `cv_BS`: the bootstrap SPR critical value;
- `result` (one-factor script): predicted factor score, pointwise interval and bootstrap simultaneous interval for each country;
- `muhat_mat` and `joint_region_df` (two-factor script): predicted bivariate factor scores and the ellipse parameters of the pointwise and bootstrap simultaneous regions for each country.

## Main functions

| Function | File | Purpose |
|---|---|---|
| `fast_fa(y, X, num_factors)` | `fast_fa.R` | Fits the FA model: OLS for the regression coefficients, maximum likelihood (`factanal`) for the loadings and uniquenesses, corner constraint with positive diagonal loadings, and BLUP factor scores. `X` holds the covariates; `fast_fa()` adds the intercept column itself. Returns `Bhat`, `Lambdahat`, `Psihat` and `Fhat`. |
| `fast_fa_p_larger_n(y, X, num_factors)` | `fast_fa.R` | Alternative fitter that maximises the FA likelihood directly with `nlminb`, suited to settings with more responses than units. |
| `MSE_multilde_vec2(C_list, X, Lambda, Psi, Kappa_list, use_g1, use_g2)` | `PMSE_functions.R` | List of `d × d` PMSE matrices, one per multidimensional target `l`, using G1, G2 or both. |
| `MSE_mutilde2(C, X, Lambda, Psi, Kappa, use_g1, use_g2)` | `PMSE_functions.R` | PMSE values for scalar targets (`d = 1`), one per column of `C` and `Kappa`. |
| `Get_PIs_joint(Lambda, B, X, C_list, Kappa_list, VE, ...)` | `SPR_Functions.R` | Simulates one dataset from the FA model, fits it, and returns the coverage, critical values and volumes of the BS, MC, BO and pointwise regions (one row per target). |
| `ellipsoid_volume(Sigma, c)` | `SPR_Functions.R` | Volume of the ellipsoid `{x : (x - mu)' Sigma^{-1} (x - mu) <= c^2}`. |

Targets are specified through the design matrices of equation (2.3): `C_list[[l]]` (`pq × d`) multiplies the regression coefficients and `Kappa_list[[l]]` (`nm × d`) multiplies the vectorised factor scores `f = (f_11, ..., f_n1, f_12, ..., f_nm)`.
