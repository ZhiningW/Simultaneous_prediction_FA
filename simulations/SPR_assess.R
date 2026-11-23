rm(list = ls())

library(tidyverse)
library(here)
library(ggh4x)
library(scales)
library(patchwork)

# Install ggh4x once if necessary:
# install.packages("ggh4x")

here::i_am("simulations/SPR_assess.R")

# Which set of simulation results to assess:
#   "G1"       -> leading PMSE component only (main text, Figure 1; SM Tables 1-2)
#   "G1plusG2" -> full PMSE G1 + G2 (SM Tables 3-4)
pmse_version <- "G1"

results_path <- here("simulations", pmse_version)

# Result files look like "n50_p10_VE0.3.rds" (G1) or "n50_p10_VE0.3g1g2.rds" (G1plusG2)
file_pattern <- "^n([0-9]+)_p([0-9]+)_VE([0-9.]+?)(?:g1g2)?\\.rds$"

#--------------------------------------------------
# Assess one simulation RDS file
#--------------------------------------------------

assess_one_file <- function(file) {
  
  df <- readRDS(file)
  
  # Extract simulation settings from the filename
  settings <- str_match(basename(file), file_pattern)
  
  n_value  <- as.integer(settings[2])
  p_value  <- as.integer(settings[3])
  VE_value <- as.numeric(settings[4])
  
  methods <- c("BS", "MC", "BO", "CPR")
  
  # Number of simulation replications and targets
  I <- n_distinct(df$simu_round)
  L <- n_distinct(df$levels_id)
  
  map_dfr(methods, function(method) {
    
    coverage_col <- paste0(method, "_coverage")
    volume_col   <- paste0("Volume_", method)
    
    #------------------------------------------------
    # Empirical simultaneous coverage probability
    #------------------------------------------------
    
    ECP_value <- df %>%
      group_by(simu_round) %>%
      summarise(
        simultaneous_coverage = all(
          .data[[coverage_col]] == 1
        ),
        .groups = "drop"
      ) %>%
      summarise(
        ECP = mean(simultaneous_coverage)
      ) %>%
      pull(ECP)
    
    #------------------------------------------------
    # Average volume
    #------------------------------------------------
    
    AV_value <- mean(df[[volume_col]])
    
    #------------------------------------------------
    # Average volume variability
    #
    # First calculate the sample variance across
    # simulation rounds for each target l, then
    # average over all L targets.
    #------------------------------------------------
    
    AVV_value <- df %>%
      group_by(levels_id) %>%
      summarise(
        volume_variance = var(.data[[volume_col]]),
        .groups = "drop"
      ) %>%
      summarise(
        AVV = mean(volume_variance)
      ) %>%
      pull(AVV)
    
    tibble(
      n = n_value,
      p = p_value,
      VE = VE_value,
      I = I,
      L = L,
      Method = method,
      ECP = ECP_value,
      AV = AV_value,
      AVV = AVV_value
    )
  })
}

#--------------------------------------------------
# Read and assess all RDS files
#--------------------------------------------------

rds_files <- list.files(
  path = results_path,
  pattern = file_pattern,
  full.names = TRUE
)

simulation_results <- map_dfr(rds_files, assess_one_file) %>%
  mutate(
    Method = factor(
      Method,
      levels = c("BS", "MC", "BO", "CPR")
    )
  ) %>%
  arrange(n, p, VE, Method)

simulation_results

# ============================================================
# 1. Plotting helpers
# ============================================================

integer_log_breaks <- function(x) {
  10^seq(
    floor(log10(min(x))),
    ceiling(log10(max(x))),
    
    # Fewer ticks when the log range is wide
    by = if (diff(range(log10(x))) > 6) 2 else 1
  )
}

method_colours <- c(
  "Bootstrap SPR"   = "#14213D",
  "Monte Carlo SPR" = "#A0C8E8",
  "Bonferroni SPR"  = "#009E73",
  "PPR"             = "#FCA311"
)

method_levels <- names(method_colours)

# ============================================================
# 2. Function to construct one p-panel
# ============================================================

make_simulation_panel <- function(simulation_results, p_value) {
  
  plot_df <- simulation_results %>%
    filter(p == p_value) %>%
    mutate(
      Method = factor(
        Method,
        levels = c("BS", "MC", "BO", "CPR"),
        labels = method_levels
      ),
      VE = factor(
        VE,
        levels = c(0.3, 0.5, 0.7, 0.9),
        labels = c(
          "VE == 0.3",
          "VE == 0.5",
          "VE == 0.7",
          "VE == 0.9"
        )
      )
    ) %>%
    select(
      n, p, VE, Method,
      ECP, AV, AVV
    ) %>%
    pivot_longer(
      cols = c(ECP, AV, AVV),
      names_to = "Metric",
      values_to = "Value"
    ) %>%
    mutate(
      Metric = factor(
        Metric,
        levels = c("ECP", "AV", "AVV")
      )
    )
  
  reference_line_df <- tibble(
    Metric = factor(
      "ECP",
      levels = levels(plot_df$Metric)
    ),
    yintercept = 0.95
  )
  
  ggplot(
    plot_df,
    aes(
      x = n,
      y = Value,
      colour = Method,
      group = Method
    )
  ) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2.6) +
    
    # Nominal simultaneous coverage
    geom_hline(
      data = reference_line_df,
      aes(yintercept = yintercept),
      linetype = "dashed",
      linewidth = 0.65
    ) +
    
    facet_grid(
      rows = vars(Metric),
      cols = vars(VE),
      scales = "free_y",
      labeller = label_parsed
    ) +
    
    ggh4x::facetted_pos_scales(
      y = list(
        
        Metric == "ECP" ~ scale_y_continuous(
          limits = c(0, 1),
          breaks = seq(0, 1, by = 0.2),
          expand = expansion(mult = c(0.02, 0.02))
        ),
        
        Metric == "AV" ~ scale_y_log10(
          breaks = integer_log_breaks,
          labels = scales::label_log(base = 10),
          expand = expansion(mult = c(0.08, 0.08))
        ),
        
        Metric == "AVV" ~ scale_y_log10(
          breaks = integer_log_breaks,
          labels = scales::label_log(base = 10),
          expand = expansion(mult = c(0.08, 0.08))
        )
      )
    ) +
    
    # Keep n continuous and explicitly show all sample sizes
    scale_x_continuous(
      breaks = c(50, 100, 200, 500, 1000),
      expand = expansion(mult = c(0.04, 0.04))
    ) +
    
    scale_colour_manual(
      values = method_colours,
      limits = method_levels,
      drop = FALSE
    ) +
    
    labs(
      title = bquote(italic(p) == .(p_value)),
      x = expression("Sample size " * n),
      y = NULL,
      colour = "Method"
    ) +
    
    theme_bw(base_size = 14) +
    
    theme(
      plot.title = element_text(
        size = 15,
        face = "bold",
        hjust = 0.5,
        margin = margin(b = 5)
      ),
      
      strip.background = element_rect(
        fill = "grey95",
        colour = "grey70",
        linewidth = 0.5
      ),
      
      strip.text = element_text(
        face = "bold",
        size = 13
      ),
      
      # Give ECP, AV and AVV labels more width
      strip.text.y = element_text(
        angle = 0,
        margin = margin(l = 8, r = 8)
      ),
      
      axis.title.x = element_text(
        size = 13,
        margin = margin(t = 6)
      ),
      
      axis.text.x = element_text(
        size = 11.5,
        angle = 90,
        hjust = 1,
        vjust = 0.5
      ),
      
      axis.text.y = element_text(
        size = 11.5
      ),
      
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      
      legend.position = "bottom",
      
      legend.title = element_text(
        face = "bold",
        size = 12
      ),
      
      legend.text = element_text(
        size = 12
      ),
      
      legend.key.width = unit(1.3, "cm"),
      legend.spacing.x = unit(0.3, "cm"),
      
      plot.margin = margin(
        t = 5, r = 5, b = 5, l = 5
      )
    ) +
    
    guides(
      colour = guide_legend(
        nrow = 1,
        byrow = TRUE,
        override.aes = list(
          linewidth = 1,
          size = 2.8
        )
      )
    )
}

# ============================================================
# 3. Construct p = 10 and p = 20 panels
# ============================================================

p10 <- make_simulation_panel(
  simulation_results,
  p_value = 10
)

p20 <- make_simulation_panel(
  simulation_results,
  p_value = 20
)

# Remove duplicated x-axis title from the upper panel
p10 <- p10 +
  labs(x = NULL) +
  theme(
    axis.title.x = element_blank()
  )

# ============================================================
# 4. Combine the two panels
# ============================================================

p_simulation_combined <-
  (p10 / p20) +
  plot_layout(
    guides = "collect",
    heights = c(1, 1)
  ) +
  plot_annotation(
    tag_levels = "A",
    tag_prefix = "(",
    tag_suffix = ")",
    theme = theme(
      plot.tag = element_text(
        face = "bold",
        size = 16
      )
    )
  ) &
  theme(
    legend.position = "bottom"
  )

print(p_simulation_combined)

# ============================================================
# 5. Save as one manuscript figure
# ============================================================

dir.create(
  here("plots-manuscript"),
  recursive = TRUE,
  showWarnings = FALSE
)

ggsave(
  filename = here(
    "plots-manuscript",
    paste0("SPR_simulation_summary_", pmse_version, ".pdf")
  ),
  plot = p_simulation_combined,
  width = 12,
  height = 15,
  units = "in"
)