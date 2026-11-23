rm(list = ls())

# Load packages -----------------------------------------------------------

library(tidyverse)
library(Matrix)
library(mvtnorm)
library(here)
library(scales)

# Set project root --------------------------------------------------------

here::i_am("applications/coffee-bean-application1Lvs.R")

# Source functions --------------------------------------------------------

source(here("functions", "SPR_Functions.R"))
source(here("functions", "fast_fa.R"))
source(here("functions", "PMSE_functions.R"))

# Read data ---------------------------------------------------------------

data <- read.csv(
  here("applications", "Coffee_Qlty_By_Country.csv")
)

# Set seed ----------------------------------------------------------------

set.seed(123)

# Basic dimensions --------------------------------------------------------

n <- L <- nrow(data)
m <- 1
p <- 9
q <- 1
alpha <- 0.05

# Response matrix ---------------------------------------------------------

Y <- data[, 2:10] |> as.matrix()

attribute_names <- c(
  "Aroma", "Flavor", "Aftertaste", "Acidity", "Body",
  "Balance", "Uniformity", "Clean.Cup", "Sweetness"
)

colnames(Y) <- attribute_names

# Design matrices ---------------------------------------------------------
# q = 1 corresponds to the intercept in the theoretical model.
# However, fast_fa() adds the intercept internally, so the input X should not
# contain an intercept column.

X <- matrix(1, nrow = n, ncol = q)

X_nointercept <- matrix(nrow = n, ncol = 0)

# Designed matrices for the prediction target -----------------------------
# The prediction target is the latent factor score f_l.
# Hence C is zero and Kappa selects each estimated latent factor.

C <- matrix(0, nrow = q * p, ncol = L)

Kappa <- matrix(0, nrow = n * m, ncol = L)
for (i in seq_len(n)) {
  Kappa[i, i] <- 1
}

# Fit one-factor FA model -------------------------------------------------

orig_fit <- fast_fa(Y, X_nointercept, m)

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

# Estimated prediction targets -------------------------------------------
# Since C is zero, muhat is simply the vector of estimated latent factor scores.

muhat <- crossprod(C, betahat) + crossprod(Kappa, hatf)

# Prediction MSE ----------------------------------------------------------
# For SPI construction, we use G1 only.

orig_PMSE <- MSE_mutilde2(
  C = C,
  X = X,
  Lambda = Lambdahat,
  Psi = Psihat,
  Kappa = Kappa,
  use_g1 = TRUE,
  use_g2 = FALSE
)


# Bootstrapping -----------------------------------------------------------

no.boot <- 10000 # no. of bootstrap
tau_BS_collect <- numeric(no.boot) # store test-statistics obtained by each bootstrap dataset

for (b_index in 1:no.boot) {
  
  boot_E <- rmvnorm(n, sigma = Psihat) 
  boot_F <- rmvnorm(n, sigma = diag(m)) 
  boot_f <- as.vector(boot_F)   
  boot_Y <- tcrossprod(X, Bhat) + tcrossprod(boot_F, Lambdahat) + boot_E 
  
  # Fit the lvm again and extract the bootstrap estimations & predictions
  boot_fit <- tryCatch(
    fast_fa(boot_Y, X_nointercept, m),
    error = function(e) NULL
  )
  
  if (is.null(boot_fit)) {
    tau_BS_collect[b_index] <- NA
    next
  }
  
  boot_Bhat <- boot_fit$Bhat
  boot_betahat <- as.vector(t(boot_Bhat))
  boot_Lambdahat <- boot_fit$Lambdahat
  boot_Psihat <- boot_fit$Psihat |> diag()
  boot_Fhat <- boot_fit$Fhat
  boot_fhat <- as.vector(boot_Fhat)
  # Check the sign switch 
  if(cor(boot_f, boot_fhat) < 0) { #' Crude way to correct for sign switching
    boot_fhat <- -boot_fhat
    boot_Lambdahat <- -boot_Lambdahat
  }
  
  
  boot_PMSE <- MSE_mutilde2(C, X, boot_Lambdahat, boot_Psihat, Kappa,
                            use_g1 = TRUE,
                            use_g2 = FALSE)
  
  mu_star <- crossprod(C, betahat) + crossprod(Kappa, boot_f)
  muhat_star <- crossprod(C, boot_betahat) + crossprod(Kappa, boot_fhat)
  
  
  tau <- max(abs(mu_star - muhat_star) / sqrt(boot_PMSE))
  tau_BS_collect[b_index] <- tau
  
  rm(boot_fit)
}

cv_BS <- quantile(tau_BS_collect, 1 - alpha, na.rm = TRUE)
SPI_BS_lower <- muhat - cv_BS * sqrt(orig_PMSE)
SPI_BS_upper <- muhat + cv_BS * sqrt(orig_PMSE)

cv_PPI <- qnorm(1-alpha/2)
PPI_lower <- muhat - cv_PPI * sqrt(orig_PMSE)
PPI_upper <- muhat + cv_PPI * sqrt(orig_PMSE)


result <- data.frame(
  ID = 1:n,
  Country = data$Country.of.Origin,
  Predicted.mixed.effect = muhat,
  PPI.lower = PPI_lower,
  PPI.upper = PPI_upper,
  Bootstrap.SPI.lower = SPI_BS_lower,
  Bootstrap.SPI.upper = SPI_BS_upper
)
result





# Visualisation everything ------------------------------------------------

library(patchwork)
library(grid)

# ======================================================================
# Visualise original multivariate coffee-quality data
# ======================================================================

# Country names ----------------------------------------------------------

country_names <- data[[1]]

# Standardise the raw attributes ----------------------------------------

Y_scaled <- scale(Y)

raw_df <- as.data.frame(Y_scaled) %>%
  mutate(
    Country = country_names,
    AverageScore = rowMeans(Y_scaled)
  ) %>%
  arrange(AverageScore) %>%
  mutate(Country = factor(Country, levels = Country)) %>%
  pivot_longer(
    cols = all_of(attribute_names),
    names_to = "Attribute",
    values_to = "StandardisedScore"
  ) %>%
  mutate(
    Attribute = factor(Attribute, levels = attribute_names)
  )

raw_limit <- max(abs(raw_df$StandardisedScore))

# Panel A: heatmap of standardised raw attributes ------------------------

raw_heatmap <- ggplot(raw_df, aes(x = Attribute, y = Country, fill = StandardisedScore)) +
  geom_tile(
    colour = "white",
    linewidth = 0.25
  ) +
  scale_fill_gradient2(
    low = "#0072B2",
    mid = "white",
    high = "#D55E00",
    midpoint = 0,
    limits = c(-raw_limit, raw_limit),
    name = "Standardised\nscore"
  ) +
  labs(
    title = "Observed coffee-quality attributes",
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 12.5, hjust = 0),
    axis.text.x = element_text(
      size = 9.5,
      angle = 45,
      hjust = 1,
      vjust = 1,
      colour = "grey15"
    ),
    axis.text.y = element_text(size = 8.5, colour = "grey15"),
    panel.grid = element_blank(),
    legend.title = element_text(size = 9.5),
    legend.text = element_text(size = 8.5),
    legend.key.height = unit(1.2, "cm"),
    legend.key.width = unit(0.35, "cm"),
    plot.margin = margin(5, 5, 5, 5)
  )


# Panel B: correlation matrix among attributes ---------------------------

cor_mat <- cor(Y)

cor_df <- as.data.frame(cor_mat) %>%
  rownames_to_column("Attribute1") %>%
  pivot_longer(
    cols = -Attribute1,
    names_to = "Attribute2",
    values_to = "Correlation"
  ) %>%
  mutate(
    Attribute1 = factor(Attribute1, levels = rev(attribute_names)),
    Attribute2 = factor(Attribute2, levels = attribute_names)
  )

cor_plot <- ggplot(cor_df, aes(x = Attribute2, y = Attribute1, fill = Correlation)) +
  geom_tile(
    colour = "white",
    linewidth = 0.7
  ) +
  scale_fill_gradient2(
    low = "#0072B2",
    mid = "white",
    high = "#D55E00",
    midpoint = 0,
    limits = c(-1, 1),
    breaks = c(-1, -0.5, 0, 0.5, 1),
    name = "Correlation"
  ) +
  labs(
    title = "Dependence among attributes",
    x = NULL,
    y = NULL
  ) +
  coord_fixed() +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 12.5, hjust = 0),
    axis.text.x = element_text(
      size = 9.5,
      angle = 45,
      hjust = 1,
      vjust = 1,
      colour = "grey15"
    ),
    axis.text.y = element_text(size = 9.5, colour = "grey15"),
    panel.grid = element_blank(),
    legend.title = element_text(size = 9.5),
    legend.text = element_text(size = 8.5),
    legend.key.height = unit(1.2, "cm"),
    legend.key.width = unit(0.35, "cm"),
    plot.margin = margin(5, 5, 5, 5)
  )

# Combine panels ---------------------------------------------------------

raw_data_plot <- raw_heatmap + cor_plot +
  plot_layout(widths = c(1.45, 1))

raw_data_plot

dir.create(here("plots-manuscript"), recursive = TRUE, showWarnings = FALSE)

ggsave(
  filename = here(
    "plots-manuscript",
    "raw_coffee_quality_visualisation.pdf"
  ),
  plot = raw_data_plot,
  width = 11,
  height = 6.5
)

# ======================================================================
# Loading matrix plot
# ======================================================================

colnames(Lambdahat) <- "Factor 1"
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
    Label = sprintf("%.3f", Loading)
  )

loading_limit <- max(abs(loading_df$Loading))

loading_plot <- ggplot(
  loading_df,
  aes(x = Factor, y = Attribute, fill = Loading)
) +
  geom_tile(
    colour = "white",
    linewidth = 0.9,
    width = 0.92,
    height = 0.92
  ) +
  geom_text(
    aes(label = Label),
    size = 3.5,
    colour = "black"
  ) +
  scale_fill_gradient2(
    low = "#0072B2",
    mid = "white",
    high = "#D55E00",
    midpoint = 0,
    limits = c(-loading_limit, loading_limit),
    breaks = pretty(c(-loading_limit, loading_limit), n = 5),
    name = "Loading"
  ) +
  scale_x_discrete(expand = expansion(add = 0.02)) +
  scale_y_discrete(expand = expansion(add = 0.02)) +
  coord_fixed(ratio = 0.75) +
  labs(
    title = "Loading matrix",
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 13, hjust = 0),
    axis.text.x = element_text(size = 11, face = "bold", colour = "grey15"),
    axis.text.y = element_text(size = 10.5, colour = "grey15"),
    panel.grid = element_blank(),
    
    legend.position = "left",
    legend.direction = "vertical",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    legend.key.height = unit(1.5, "cm"),
    legend.key.width = unit(0.4, "cm"),
    
    plot.margin = margin(5, 5, 5, 5)
  )

# ======================================================================
# Country-level latent score plot with PPI and bootstrap SPI
# ======================================================================

df_plot <- result %>%
  arrange(Predicted.mixed.effect) %>%   # important: largest appears at top after ggplot y-axis ordering
  mutate(
    Country = factor(Country, levels = Country)
  )

interval_df <- bind_rows(
  df_plot %>%
    transmute(
      Country,
      Estimate = Predicted.mixed.effect,
      Lower = Bootstrap.SPI.lower,
      Upper = Bootstrap.SPI.upper,
      Interval = "Bootstrap SPI"
    ),
  df_plot %>%
    transmute(
      Country,
      Estimate = Predicted.mixed.effect,
      Lower = PPI.lower,
      Upper = PPI.upper,
      Interval = "PPI"
    )
) %>%
  mutate(
    Country = factor(Country, levels = levels(df_plot$Country)),
    Interval = factor(Interval, levels = c("Bootstrap SPI", "PPI"))
  )

country_plot <- ggplot(df_plot, aes(x = Predicted.mixed.effect, y = Country)) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.55,
    colour = "grey25"
  ) +
  geom_segment(
    data = interval_df %>% filter(Interval == "Bootstrap SPI"),
    aes(
      x = Lower,
      xend = Upper,
      y = Country,
      yend = Country,
      colour = Interval
    ),
    linewidth = 1.05,
    lineend = "round",
    alpha = 0.95
  ) +
  geom_segment(
    data = interval_df %>% filter(Interval == "PPI"),
    aes(
      x = Lower,
      xend = Upper,
      y = Country,
      yend = Country,
      colour = Interval
    ),
    linewidth = 0.75,
    lineend = "round",
    alpha = 1
  ) +
  geom_point(
    size = 2.5,
    shape = 21,
    fill = "#8B0000",
    colour = "white",
    stroke = 0.35
  ) +
  scale_colour_manual(
    values = c(
      "Bootstrap SPI" = "#FCA311",
      "PPI" = "#14213D"
    ),
    name = NULL
  ) +
  labs(
    title = "Predicted latent coffee-quality scores by country",
    x = "Predicted latent score",
    y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 12.5, hjust = 0),
    axis.text.y = element_text(size = 9.2, colour = "grey15"),
    axis.text.x = element_text(size = 10.5, colour = "grey15"),
    axis.title.x = element_text(size = 11),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(colour = "grey88", linewidth = 0.35),
    legend.position = "top",
    legend.text = element_text(size = 9.5),
    plot.margin = margin(5, 5, 5, 5)
  )


# ======================================================================
# Combine loading plot and country plot
# ======================================================================

combined_plot <- (
  loading_plot + country_plot +
    plot_layout(widths = c(1.05, 2.6))
) +
  plot_annotation(
    tag_levels = "A",
    tag_prefix = "(",
    tag_suffix = ")"
  ) &
  theme(
    plot.tag = element_text(face = "bold", size = 14),
    plot.tag.position = c(0, 1)
  )

combined_plot

ggsave(
  filename = here(
    "plots-manuscript",
    "coffee_application_combined_d1.pdf"
  ),
  plot = combined_plot,
  width = 11,
  height = 6.2,
  units = "in"
)
