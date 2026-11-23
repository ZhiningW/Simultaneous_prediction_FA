rm(list = ls())
library(tidyverse)
library(Matrix)
library(mvtnorm)
library(doParallel)
library(foreach)
library(here)

i_am("simulations/LVM_joint_parallel.R")
source(here("functions", "SPR_Functions.R"))
source(here("functions", "PMSE_Functions.R"))
source(here("functions", "fast_fa.R"))

set.seed(42)


p <- 20  # number of responses
m <- 2   # number of latent factors
n <- 200  # number of observational units
q <- 3   # number of covariates, including the intercept
L <- n   # number of prediction targets
VE <- 0.9 # proportion of variance explained by the factors

alpha <- 0.05



true_Lambda <- matrix(rnorm(p * m), nrow = p, ncol = m) # loading matrix, corner constraint below
diag(true_Lambda) <- abs(diag(true_Lambda))
true_Lambda[upper.tri(true_Lambda)] <- 0

X <- cbind(1, matrix(rnorm(n * (q - 1)), ncol = q - 1))
true_B <- matrix(rnorm(q * p), nrow = p, ncol = q) # regression coefficients


# For SPRs
C_list <- replicate(L, matrix(0, nrow = q * p, ncol = 2), simplify = FALSE)

# For SPIs
# C_list <- lapply(1:L, function(l) {
#   C <- matrix(0, nrow = q * p, ncol = 1)
#   C
# })


# For SPRs
Kappa_list <- lapply(1:L, function(l) {
  K <- matrix(0, nrow = n * m, ncol = 2)
  K[l, 1]     <- 1
  K[n + l, 2] <- 1
  K
})

# For SPIs
# Kappa_list <- lapply(1:L, function(l) {
#   K <- matrix(0, nrow = n * m, ncol = 1)
#   K[l, 1] <- 1
#   K
# })


# i <- 1
# Get_PIs_combine(true_Lambda, true_B, X,
#          C_list, Kappa_list, VE,
#          do_bootstrap_SPI = TRUE,
#          no.boot = 1000,
#           S =  1000,
#          alpha = 0.05,
#          check.ord.switch = TRUE,
#          use_g1 = TRUE,
#          use_g2 = FALSE)

# Parallelisation Setup ---------------------------------------------------
cores <- parallel::detectCores()
n_workers <- max(1, cores - 1)

cl <- parallel::makeCluster(n_workers)
doParallel::registerDoParallel(cl)

I <- 1000 # Number of simulations

start_time <- Sys.time()
ans <- tryCatch(
  {
    foreach(
      i = 1:I,
      .packages = c("tidyverse", "Matrix", "mvtnorm")
    ) %dopar% {
      tryCatch(
        {
          set.seed(i+1000)
          
          s <- Get_PIs_joint(
            true_Lambda,
            true_B,
            X,
            C_list,
            Kappa_list,
            VE,
            do_bootstrap_SPI = TRUE,
            no.boot = 1000,
            S = 1000,
            alpha = alpha,
            check.ord.switch = TRUE,
            use_g1 = TRUE,
            use_g2 = TRUE
          )
          s
        },
        error = function(e) {
          NA
        }
      )
    }
  },
  finally = {
    parallel::stopCluster(cl)
    foreach::registerDoSEQ()
    rm(cl)
    gc()
  }
)
end_time <- Sys.time()
run_time <- end_time - start_time
print(run_time)

ans <- purrr::discard(ans, ~ is.null(.x) || all(is.na(.x)))
result_comb <- bind_rows(ans)

results_dir <- here("simulations", "G1plusG2")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(result_comb,
        file = file.path(results_dir,
                         paste0("n", n, "_p", p, "_VE", VE, "g1g2.rds")))

## 1. Empirical coverage probability (ECP)
## If coverage is recorded once per unit within each simulation round
## (and repeated within the same round), first keep one value per round.
ecp_res <- result_comb %>%
  group_by(simu_round) %>%
  summarise(
    BS_coverage = first(BS_coverage),
    MC_coverage = first(MC_coverage),
    BO_coverage = first(BO_coverage),
    .groups = "drop"
  ) %>%
  summarise(
    ECP_BS = mean(BS_coverage),
    ECP_MC = mean(MC_coverage),
    ECP_BO = mean(BO_coverage)
  )

ecp_res


## 2. Mean volume
## Average all volume values directly over the whole result table
mean_volume_res <- result_comb %>%
  summarise(
    Mean_Volume_BS = mean(Volume_BS),
    Mean_Volume_MC = mean(Volume_MC),
    Mean_Volume_BO = mean(Volume_BO)
  )

mean_volume_res


## 3. Mean average volume
## First average volumes within each simulation round,
## then average those round-specific averages across rounds
mean_avg_volume_res <- result_comb %>%
  group_by(simu_round) %>%
  summarise(
    Avg_Volume_BS = mean(Volume_BS),
    Avg_Volume_MC = mean(Volume_MC),
    Avg_Volume_BO = mean(Volume_BO),
    .groups = "drop"
  ) %>%
  summarise(
    Mean_Avg_Volume_BS = mean(Avg_Volume_BS),
    Mean_Avg_Volume_MC = mean(Avg_Volume_MC),
    Mean_Avg_Volume_BO = mean(Avg_Volume_BO)
  )

mean_avg_volume_res

      
## 4. Put everything together in one table
final_summary <- bind_cols(ecp_res, mean_volume_res, mean_avg_volume_res)

final_summary

