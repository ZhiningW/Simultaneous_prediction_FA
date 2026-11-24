# Simultaneous Prediction Regions for Latent Variables in Factor Analytic Models

`R` code accompanying the manuscript *Simultaneous Prediction for Latent Variables in Factor Analytic Models* (Wang, Hui, Tanaka and Welsh), currently in preparation. 

The code fits factor analytic (FA) models, computes prediction mean squared error (PMSE) matrices for general mixed parameters, and constructs four kinds of prediction regions:

| Abbreviation | Method |
|---|---|
| BS | Bootstrap simultaneous prediction region (SPR), Section 3 |
| MC | Monte-Carlo SPR, Section 4.1 |
| BO | Bonferroni SPR, Section 4.2 |
| CPR / PPR | Pointwise prediction region, Section 2.1 |

## Getting started

The following packages are required to run the functions in this repo:

```r
install.packages(c(
  "tidyverse", "Matrix", "mvtnorm", "here",
  "doParallel", "foreach",
  "ggh4x", "ggforce", "patchwork", "scales"
))
```

Afterwards, users are advised to start with the application to the coffee bean quality example, or alternative consider the simulation examples below.


### Coffee bean application

The raw data can be found in `applications/Coffee_Qlty_By_Country.csv`, which contains `n = 34` countries and country-level average ratings of the `p = 9` sensory attributes of coffee bean quality: `AVG_Aroma`, `AVG_Flavor`, `AVG_Aftertaste`, `AVG_Acidity`, `AVG_Body`, `AVG_Balance`, `AVG_Uniformity`, `AVG_Clean.Cup` and `AVG_Sweetness` xThe ratings originate from the [Coffee Quality Institute database](https://www.kaggle.com/datasets/adampq/coffee-quality-with-locations-of-origin?resource=download).

The following scripts are available:
- `coffee-bean-visualisation.R`  -- This constructs exploratory plots (Figure 2).
- `coffee-bean-application1Lvs.R` -- This fits a one factor `m = 1` FA model and generates the corresponding prediction regions (Figure 3).
- `coffee-bean-application-joint.R` -- This fits a two-factor `m = 2` FA model and generates the corresponding prediction regions (Figure 4).

Both model scripts use an intercept-only design, `B = 10,000` bootstrap samples, the leading PMSE term `G1` and nominal level 0.95. After fitting, the main objects of interest include:
- `est_VE`: the estimated proportion of variance explained;
- `Lambdahat`: the estimated loading matrix;
- `result` (one-factor script): predicted factor score, pointwise interval and bootstrap simultaneous interval for each country;
- `muhat_mat` and `joint_region_df` (two-factor script): predicted bivariate factor scores and the ellipse parameters of the pointwise and bootstrap simultaneous regions for each country.

We refer to Section 6 of the manuscript for further details on the application and interpretation of the results.


### Simulation study

The main script `simulations/LVM_joint_parallel.R` runs `I = 1000` simulated datasets for one combination of sample size `n`, number of responses `p` and variance explained `VE`. These values are set at the top of the script, and in the manuscript we consider the following combinations:

```r
p  <- 20    # number of responses: 10 or 20
n  <- 200   # sample size: 50, 100, 200, 500 or 1000
VE <- 0.9   # variance explained: 0.3, 0.5, 0.7 or 0.9
```

The remaining settings match Section 5 of the manuscript, namely a `m = 2` factor FA model, `q = 3` covariates, `B = 1000` bootstrap samples (`no.boot`), `S = 1000` Monte-Carlo samples and nominal level `1 - alpha = 0.95`. We refer to Section 5 of the manuscript for further details on the simulation design and the interpretation of the results. Note the simulations are run in parallel on `detectCores() - 1` workers.

Additionally, the PMSE approximation is chosen via the `use_g2` in the call to `Get_PIs_joint()`. The two options available are:
- `use_g2 = FALSE` -- This uses the leading term G1, with results provided in Figure 1 and SM Tables 1–2 of the manuscript. Set `results_dir` to `"G1"` and the file name ending to `".rds"` at the bottom of the script, so the results are saved in the `simulations/G1/` folder.
- `use_g2 = TRUE` -- This uses the full PMSE (the default), including the G1 and G2 terms, with results provided in SM Tables 3–4 of the manuscript. The results are saved in the `simulations/G1plusG2/` folder, with file names ending in `"g1g2.rds"`.

Each run saves one RDS file and prints the run time together with a quick summary of the coverage and volumes.

**Simulation results.** This repository contains the simulation code only; the simulation result RDS files are not included. Running `simulations/LVM_joint_parallel.R` for each of the 40 combinations of `n`, `p` and `VE` creates the `simulations/G1/` and `simulations/G1plusG2/` folders and writes the result files into them.

After running all 40 combinations of `n`, `p` and `VE`, the script `simulations/SPR_assess.R` then reads every result file in one of the `"G1"` or `"G1plusG2"` folder, and computes the three performance metrics of Section 5. Specifically,

- **ECP** (empirical simultaneous coverage probability): the proportion of replicates in which all `L` targets are covered.
- **AV** (average volume): the mean of the volume column over all replicates and targets.
- **AVV** (average variance of volume): the variance of the volume across replicates for each target, averaged over the `L` targets.

The script produces:

- `simulation_results`: a table with one row per setting and method (40 settings × 4 methods = 160 rows), containing the values reported in SM Tables 1–4.
- `plots-manuscript/SPR_simulation_summary_<pmse_version>.pdf`, e.g., Figure 1 when `pmse_version = "G1"`.


<!--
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
-->


<!--
### Summary files

`simulations/G1/simu_results_all.rds` and `simulations/G1plusG2/simu_results_all.rds` each contain the complete summary table for their folder (160 rows), in the same format as `simulation_results`:

| Column | Description |
|---|---|
| `n`, `p`, `VE` | Simulation setting |
| `I` | Number of simulated datasets (1000) |
| `L` | Number of prediction targets (`n`) |
| `Method` | `BS`, `MC`, `BO` or `CPR` |
| `ECP`, `AV`, `AVV` | Performance metrics described above |
-->


## Main functions and repo structure

| Function | File | Purpose |
|---|---|---|
| `fast_fa(y, X, num_factors)` | `fast_fa.R` | Fast fitting FA model function. Note `X` should not contain intercept column, as the function automatically adds this. Returns `Bhat`, `Lambdahat` (with corner constraints imposed), `Psihat` and `Fhat`. |
| `fast_fa_p_larger_n(y, X, num_factors)` | `fast_fa.R` | Alternative slower fit function that maximises the FA likelihood directly; suited to settings with more responses than units. |
| `MSE_mutilde2(C, X, Lambda, Psi, Kappa, use_g1, use_g2)` | `PMSE_functions.R` | PMSE values for scalar targets (`d = 1`), one per column of `C` and `Kappa`. |
| `MSE_multilde_vec2(C_list, X, Lambda, Psi, Kappa_list, use_g1, use_g2)` | `PMSE_functions.R` | List of `d × d` PMSE matrices, one per multidimensional target `l`, using G1, G2 or both. |
| `Get_PIs_joint(Lambda, B, X, C_list, Kappa_list, VE, ...)` | `SPR_Functions.R` | Simulates one dataset from the FA model, fits it, and returns the coverage, critical values and volumes of the BS, MC, BO and pointwise regions. |
<!--| `ellipsoid_volume(Sigma, c)` | `SPR_Functions.R` | Volume of the ellipsoid `{x : (x - mu)' Sigma^{-1} (x - mu) <= c^2}`. |-->

Mixed parameter targets are specified through the design matrices as given in equation (2.3) of the manuscript. That is, `C_list[[l]]` (`pq × d`) multiplies the regression coefficients, and `Kappa_list[[l]]` (`nm × d`) multiplies the vectorised factor scores `f = (f_11, ..., f_n1, f_12, ..., f_nm)`.


```
code-SPFAM/
├── functions/
│   ├── fast_fa.R                        # FA model fitting and factor score prediction
│   ├── PMSE_functions.R                 # PMSE matrices G1 and G2 (equation 2.4)
│   └── SPR_Functions.R                  # Get_PIs_joint(): all four regions for one simulated dataset
├── simulations/
│   ├── LVM_joint_parallel.R             # Simulation study (Section 5), one setting per run
│   ├── SPR_assess.R                     # ECP, AV and AVV summaries, Figure 1
│   ├── G1/                              # Created when running the simulations: results using the leading PMSE term G1
│   └── G1plusG2/                        # Created when running the simulations: results using the full PMSE G1 + G2
├── applications/
│   ├── Coffee_Qlty_By_Country.csv       # Coffee bean quality data (Section 6)
│   ├── coffee-bean-visualisation.R      # Figure 2
│   ├── coffee-bean-application1Lvs.R    # One-factor model, Figure 3 (and Figure 2)
│   └── coffee-bean-application-joint.R  # Two-factor model, Figure 4
└── plots-manuscript/                    # All figures are saved here (created by the scripts)
```

