rm(list = ls())

# ======================================================================
# Packages and paths
# ======================================================================

library(tidyverse)
library(here)
library(patchwork)
library(grid)

here::i_am(
  "applications/coffee-bean-visualisation.R"
)

# ======================================================================
# Read and prepare data
# ======================================================================

data <- read.csv(
  here(
    "applications",
    "Coffee_Qlty_By_Country.csv"
  )
)

attribute_names <- c(
  "Aroma", "Flavor", "Aftertaste", "Acidity", "Body",
  "Balance", "Uniformity", "Clean.Cup", "Sweetness"
)

Y <- data[, 2:10] |> as.matrix()
colnames(Y) <- attribute_names

country_names <- data$Country.of.Origin

# Common colour palette
low_colour  <- "#0072B2"
high_colour <- "#D55E00"

# ======================================================================
# Panel A: standardised coffee-quality attributes
# ======================================================================

Y_scaled <- scale(Y)

raw_df <- as.data.frame(Y_scaled) %>%
  mutate(
    Country = country_names,
    AverageScore = rowMeans(Y_scaled)
  ) %>%
  arrange(AverageScore) %>%
  mutate(
    Country = factor(Country, levels = Country)
  ) %>%
  pivot_longer(
    cols = all_of(attribute_names),
    names_to = "Attribute",
    values_to = "StandardisedScore"
  ) %>%
  mutate(
    Attribute = factor(
      Attribute,
      levels = attribute_names
    )
  )

raw_limit <- max(abs(raw_df$StandardisedScore))

raw_heatmap <- ggplot(
  raw_df,
  aes(
    x = Attribute,
    y = Country,
    fill = StandardisedScore
  )
) +
  geom_tile(
    colour = "white",
    linewidth = 0.25
  ) +
  scale_fill_gradient2(
    low = low_colour,
    mid = "white",
    high = high_colour,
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
    
    legend.position = "left",
    legend.direction = "vertical",
    legend.title = element_text(size = 9.5),
    legend.text = element_text(size = 8.5),
    legend.key.height = unit(1.2, "cm"),
    legend.key.width = unit(0.35, "cm"),
    
    plot.margin = margin(5, 5, 5, 5)
  )

# ======================================================================
# Panel B: correlation matrix among attributes
# ======================================================================

cor_df <- cor(Y) %>%
  as.data.frame() %>%
  rownames_to_column("Attribute1") %>%
  pivot_longer(
    cols = -Attribute1,
    names_to = "Attribute2",
    values_to = "Correlation"
  ) %>%
  mutate(
    Attribute1 = factor(
      Attribute1,
      levels = rev(attribute_names)
    ),
    Attribute2 = factor(
      Attribute2,
      levels = attribute_names
    )
  )

cor_plot <- ggplot(
  cor_df,
  aes(
    x = Attribute2,
    y = Attribute1,
    fill = Correlation
  )
) +
  geom_tile(
    colour = "white",
    linewidth = 0.7
  ) +
  scale_fill_gradient2(
    low = low_colour,
    mid = "white",
    high = high_colour,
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
    
    legend.position = "left",
    legend.direction = "vertical",
    legend.title = element_text(size = 9.5),
    legend.text = element_text(size = 8.5),
    legend.key.height = unit(1.2, "cm"),
    legend.key.width = unit(0.35, "cm"),
    
    plot.margin = margin(5, 5, 5, 5)
  )

# ======================================================================
# Combine panels
# ======================================================================

raw_data_plot <- (
  raw_heatmap + cor_plot +
    plot_layout(
      widths = c(1.45, 1)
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

raw_data_plot

# ======================================================================
# Save figure
# ======================================================================

dir.create(here("plots-manuscript"), recursive = TRUE, showWarnings = FALSE)

ggsave(
  filename = here(
    "plots-manuscript",
    "raw_coffee_quality_visualisation.pdf"
  ),
  plot = raw_data_plot,
  width = 11,
  height = 6.5,
  units = "in"
)