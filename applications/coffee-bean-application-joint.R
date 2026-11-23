# Clear environment -------------------------------------------------------

rm(list = ls())

# Load packages -----------------------------------------------------------

library(tidyverse)
library(Matrix)
library(mvtnorm)
library(ggforce)
library(here)
library(patchwork)
library(grid)
library(scales)

# Set project root --------------------------------------------------------

here::i_am(
  "applications/coffee-bean-application-joint.R"
)

# Source functions --------------------------------------------------------

source(here("functions", "SPR_Functions.R"))
source(here("functions", "fast_fa.R"))
source(here("functions", "PMSE_functions.R"))

# Settings ----------------------------------------------------------------

set.seed(42)

alpha <- 0.05
no.boot <- 10000

use_g1_for_PMSE <- TRUE
use_g2_for_PMSE <- FALSE

# Read data ---------------------------------------------------------------

data <- read.csv(here(
    "applications",
    "Coffee_Qlty_By_Country.csv"
  ))

# Basic dimensions --------------------------------------------------------

n <- L <- nrow(data)
p <- 9
m <- 2
q <- 1
d <- 2

# Response matrix ---------------------------------------------------------

Y <- data[, 2:10] |> as.matrix()

attribute_names <- c(
  "Aroma", "Flavor", "Aftertaste", "Acidity", "Body",
  "Balance", "Uniformity", "Clean.Cup", "Sweetness"
)

colnames(Y) <- attribute_names

country_names <- data$Country.of.Origin

# Design matrices ---------------------------------------------------------
# q = 1 corresponds to the intercept in the theoretical model.
# fast_fa() adds the intercept internally, so X_nointercept has zero columns.

X <- matrix(1, nrow = n, ncol = q)

X_nointercept <- matrix(nrow = n, ncol = 0)

# Target matrices ---------------------------------------------------------
# For country l, the joint target is:
#
#     mu_l = (f_{l1}, f_{l2})^T.
#
# Hence C_l is zero and Kappa_l selects the two latent factor scores.

C_list <- replicate(
  L,
  matrix(0, nrow = q * p, ncol = d),
  simplify = FALSE
)

Kappa_list <- lapply(seq_len(L), function(l) {
  
  K <- matrix(0, nrow = n * m, ncol = d)
  
  K[l, 1] <- 1
  K[n + l, 2] <- 1
  
  K
})

# Fit two-factor FA model -------------------------------------------------

orig_fit <- fast_fa(
  y = Y,
  X = X_nointercept,
  num_factors = m
)

# Extract estimates -------------------------------------------------------

Bhat <- orig_fit$Bhat
betahat <- as.vector(t(Bhat))

Lambdahat <- orig_fit$Lambdahat
Psihat <- diag(orig_fit$Psihat)

hatF <- orig_fit$Fhat
hatf <- as.vector(hatF)

# Estimated variance explained -------------------------------------------

est_VE <- sum(diag(tcrossprod(Lambdahat))) /
  sum(diag(tcrossprod(Lambdahat) + Psihat))

est_VE

# Estimated joint prediction targets --------------------------------------

muhat <- lapply(seq_len(L), function(l) {
  as.vector(
    t(C_list[[l]]) %*% betahat +
      t(Kappa_list[[l]]) %*% hatf
  )
})

muhat_mat <- do.call(rbind, muhat)

colnames(muhat_mat) <- c("Factor 1", "Factor 2")
rownames(muhat_mat) <- country_names

# Original PMSE matrices --------------------------------------------------

orig_PMSE <- MSE_multilde_vec2(
  C_list = C_list,
  X = X,
  Lambda = Lambdahat,
  Psi = Psihat,
  Kappa_list = Kappa_list,
  use_g1 = use_g1_for_PMSE,
  use_g2 = use_g2_for_PMSE
)

# Pointwise PPR critical value --------------------------------------------
# For a two-dimensional normal approximation, the pointwise PPR uses
# the chi-square critical value with df = 2.

cv_PPR <- sqrt(qchisq(1 - alpha, df = d))

cv_PPR

# Bootstrapping -----------------------------------------------------------

tau_BS_collect <- rep(NA_real_, no.boot)

for (b_index in seq_len(no.boot)) {
  
  if (b_index %% 500 == 0) {
    message("Bootstrap replicate ", b_index, " of ", no.boot)
  }
  
  # Generate bootstrap data ----------------------------------------------
  
  boot_E <- rmvnorm(
    n = n,
    sigma = Psihat
  )
  
  boot_F <- rmvnorm(
    n = n,
    sigma = diag(m)
  )
  
  boot_f <- as.vector(boot_F)
  
  boot_Y <- tcrossprod(X, Bhat) +
    tcrossprod(boot_F, Lambdahat) +
    boot_E
  
  # Refit FA model --------------------------------------------------------
  
  boot_fit <- tryCatch(
    fast_fa(
      y = boot_Y,
      X = X_nointercept,
      num_factors = m
    ),
    error = function(e) NULL
  )
  
  if (is.null(boot_fit)) {
    next
  }
  
  boot_Bhat <- boot_fit$Bhat
  boot_betahat <- as.vector(t(boot_Bhat))
  
  boot_Lambdahat <- boot_fit$Lambdahat
  boot_Psihat <- diag(boot_fit$Psihat)
  boot_hatF <- boot_fit$Fhat
  
  # Correct factor order switching ---------------------------------------
  
  cor11 <- cor(boot_hatF[, 1], boot_F[, 1])
  cor12 <- cor(boot_hatF[, 1], boot_F[, 2])
  cor22 <- cor(boot_hatF[, 2], boot_F[, 2])
  cor21 <- cor(boot_hatF[, 2], boot_F[, 1])
  
  if ((abs(cor11) + abs(cor22)) < (abs(cor12) + abs(cor21))) {
    boot_hatF <- boot_hatF[, c(2, 1), drop = FALSE]
    boot_Lambdahat <- boot_Lambdahat[, c(2, 1), drop = FALSE]
  }
  
  # Correct sign switching ------------------------------------------------
  
  for (j in seq_len(m)) {
    if (cor(boot_hatF[, j], boot_F[, j]) < 0) {
      boot_hatF[, j] <- -boot_hatF[, j]
      boot_Lambdahat[, j] <- -boot_Lambdahat[, j]
    }
  }
  
  boot_hatf <- as.vector(boot_hatF)
  
  # Bootstrap PMSE matrices ----------------------------------------------
  
  boot_PMSE_list <- MSE_multilde_vec2(
    C_list = C_list,
    X = X,
    Lambda = boot_Lambdahat,
    Psi = boot_Psihat,
    Kappa_list = Kappa_list,
    use_g1 = use_g1_for_PMSE,
    use_g2 = use_g2_for_PMSE
  )

  # Bootstrap true and predicted targets ---------------------------------
  
  mu_star <- lapply(seq_len(L), function(l) {
    as.vector(
      t(C_list[[l]]) %*% betahat +
        t(Kappa_list[[l]]) %*% boot_f
    )
  })
  
  muhat_star <- lapply(seq_len(L), function(l) {
    as.vector(
      t(C_list[[l]]) %*% boot_betahat +
        t(Kappa_list[[l]]) %*% boot_hatf
    )
  })
  
  # Mahalanobis distance (not squared) for each country ------------------

  mahalanobis_norm <- sapply(seq_len(L), function(l) {
    delta <- mu_star[[l]] - muhat_star[[l]]
    sqrt(as.numeric(t(delta) %*% solve(boot_PMSE_list[[l]]) %*% delta))
  })

  tau_BS_collect[b_index] <- max(mahalanobis_norm)

  rm(boot_fit)
}

# Bootstrap SPR critical value -------------------------------------------

sum(!is.na(tau_BS_collect)) # number of successful bootstrap refits

cv_BS <- unname(
  quantile(
    tau_BS_collect,
    probs = 1 - alpha,
    na.rm = TRUE
  )
)

cv_BS


# =========================================================================
# 1. Loading matrix plot
# =========================================================================

colnames(Lambdahat) <- c("Factor 1", "Factor 2")
rownames(Lambdahat) <- attribute_names

loading_df <- as.data.frame(Lambdahat) %>%
  rownames_to_column("Attribute") %>%
  pivot_longer(
    cols = starts_with("Factor"),
    names_to = "Factor",
    values_to = "Loading"
  ) %>%
  mutate(
    Attribute = factor(Attribute, levels = rev(attribute_names)),
    Factor = factor(Factor, levels = colnames(Lambdahat)),
    Label = sprintf(
      "%.3f",
      ifelse(abs(Loading) < 0.0005, 0, Loading)
    )
  )

loading_limit <- max(abs(loading_df$Loading))

loading_plot <- ggplot(loading_df, aes(x = Factor, y = Attribute, fill = Loading)) +
  geom_tile(
    colour = "white",
    linewidth = 0.8,
    width = 0.92,
    height = 0.92
  ) +
  geom_text(
    aes(label = Label),
    size = 3.3,
    colour = "black"
  ) +
  scale_fill_gradient2(
    low = "#0072B2",
    mid = "white",
    high = "#D55E00",
    midpoint = 0,
    limits = c(-loading_limit, loading_limit),
    name = "Loading"
  ) +
  scale_x_discrete(expand = expansion(add = 0.03)) +
  scale_y_discrete(expand = expansion(add = 0.03)) +
  coord_fixed(ratio = 0.75) +
  labs(
    title = "Loading matrix",
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 12.5,
      hjust = 0
    ),
    axis.text.x = element_text(
      size = 10.5,
      face = "bold",
      colour = "grey15"
    ),
    axis.text.y = element_text(
      size = 10.5,
      colour = "grey15"
    ),
    panel.grid = element_blank(),
    
    legend.position = "left",
    legend.direction = "vertical",
    legend.title = element_text(size = 9.5),
    legend.text = element_text(size = 8.8),
    legend.key.height = unit(1.1, "cm"),
    legend.key.width = unit(0.32, "cm"),
    
    plot.margin = margin(5, 5, 5, 5)
  )


# =========================================================================
# 2. Ellipse information for SPR and PPR
# =========================================================================

get_ellipse_info <- function(PMSE_list, critical_value) {
  
  lapply(PMSE_list, function(Sigma) {

    # eigen() returns eigenvalues in decreasing order
    eg <- eigen(Sigma, symmetric = TRUE)
    lambda <- eg$values
    Q <- eg$vectors

    list(
      angle = atan2(Q[2, 1], Q[1, 1]),
      a = critical_value * sqrt(lambda[1]),
      b = critical_value * sqrt(lambda[2])
    )
  })
}

ellipse_info_SPR <- get_ellipse_info(
  PMSE_list = orig_PMSE,
  critical_value = cv_BS
)

ellipse_info_PPR <- get_ellipse_info(
  PMSE_list = orig_PMSE,
  critical_value = cv_PPR
)

joint_region_df <- data.frame(
  ID = seq_len(L),
  Country = country_names,
  center_x = muhat_mat[, 1],
  center_y = muhat_mat[, 2],
  
  angle_SPR = sapply(ellipse_info_SPR, `[[`, "angle"),
  a_SPR = sapply(ellipse_info_SPR, `[[`, "a"),
  b_SPR = sapply(ellipse_info_SPR, `[[`, "b"),
  
  angle_PPR = sapply(ellipse_info_PPR, `[[`, "angle"),
  a_PPR = sapply(ellipse_info_PPR, `[[`, "a"),
  b_PPR = sapply(ellipse_info_PPR, `[[`, "b")
)

# =========================================================================
# 3. Keep all point estimates, but only display ellipses for selected countries
# =========================================================================

selected_countries <- c("Papua New Guinea", "Ethiopia", "Ecuador")

joint_region_df_sub <- joint_region_df %>%
  filter(Country %in% selected_countries)

# =========================================================================
# 4. Joint latent-score plot
# =========================================================================

joint_plot <- ggplot(joint_region_df, aes(x = center_x, y = center_y)) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.55,
    colour = "grey25"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.55,
    colour = "grey25"
  ) +
  
  # Bootstrap SPR ellipses for selected countries
  geom_ellipse(
    data = joint_region_df_sub,
    aes(
      x0 = center_x,
      y0 = center_y,
      a = a_SPR,
      b = b_SPR,
      angle = angle_SPR,
      colour = "Bootstrap SPR"
    ),
    fill = NA,
    linewidth = 0.7,
    inherit.aes = FALSE
  ) +
  
  # Pointwise PPR ellipses for selected countries
  geom_ellipse(
    data = joint_region_df_sub,
    aes(
      x0 = center_x,
      y0 = center_y,
      a = a_PPR,
      b = b_PPR,
      angle = angle_PPR,
      colour = "PPR"
    ),
    fill = NA,
    linewidth = 0.7,
    inherit.aes = FALSE
  ) +
  
  # All country point estimates
  geom_point(
    shape = 21,
    size = 2.0,
    fill = "grey55",
    colour = "white",
    stroke = 0.25
  ) +
  
  # Highlight selected countries
  geom_point(
    data = joint_region_df_sub,
    shape = 21,
    size = 2.9,
    fill = "#8B0000",
    colour = "white",
    stroke = 0.35
  ) +
  
  # Labels for selected countries only
  geom_text(
    data = joint_region_df_sub,
    aes(label = Country),
    nudge_y = 0.06,
    size = 3.6,
    colour = "black",
    check_overlap = TRUE
  ) +
  
  scale_colour_manual(
    values = c(
      "Bootstrap SPR" = "#FCA311",
      "PPR" = "#14213D"
    ),
    name = NULL
  ) +
  coord_fixed() +
  labs(
    title = "Predicted latent scores with PPR and bootstrap SPR",
    x = "Predicted latent score: Factor 1",
    y = "Predicted latent score: Factor 2"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 12.5, hjust = 0),
    axis.text.x = element_text(size = 10.5, colour = "grey15"),
    axis.text.y = element_text(size = 10.5, colour = "grey15"),
    axis.title.x = element_text(size = 11),
    axis.title.y = element_text(size = 11),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey88", linewidth = 0.35),
    legend.position = "top",
    legend.text = element_text(size = 9.5),
    plot.margin = margin(5, 5, 5, 5)
  )


# =========================================================================
# 5. Combine the two panels
# =========================================================================

combined_plot_jointSPR <- (
  loading_plot + joint_plot +
    plot_layout(
      widths = c(1.10, 2.35)
    )
) +
  plot_annotation(
    tag_levels = "A",
    tag_prefix = "(",
    tag_suffix = ")"
  ) &
  theme(
    plot.tag = element_text(
      face = "bold",
      size = 14
    ),
    plot.tag.position = c(0, 1)
  )

combined_plot_jointSPR

dir.create(here("plots-manuscript"), recursive = TRUE, showWarnings = FALSE)

ggsave(
  filename = here(
    "plots-manuscript",
    "coffee_application_combined_joint.pdf"
  ),
  plot = combined_plot_jointSPR,
  width = 11,
  height = 6.5,
  units = "in"
)
