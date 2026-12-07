# debt gdp motivation slide

library(fredr)
library(dplyr)
library(ggplot2)
library(scales)


debt <- fredr(series_id = "FYGFDPUN") #federal debt held by public, in million
gdp  <- fredr(series_id = "GDP") #nominal gdp, billion 
interest_gdp <- fredr(series_id = "FYOIGDA188S") #net interest outlays, percent of GDP
budget_balance <- fredr(series_id = "FYFSGDA188S")
interest       <- interest_gdp


start_date <- as.Date("1970-01-01")

debt_gdp <- debt %>%
  select(date, debt = value) %>%
  left_join(gdp %>% select(date, gdp = value), by = "date") %>%
  mutate(debt_gdp = 100 * (debt/1000) / gdp) %>% 
  filter(date >= start_date)

interest_gdp_plot <- interest_gdp %>%
  transmute(date, interest_gdp = value) %>%
  filter(date >= start_date, !is.na(interest_gdp))

# A constant transformation is required for a ggplot2 secondary axis.
interest_axis_multiplier <- 30

debt_gdp_graph <- debt_gdp %>% 
  filter(date < "2026-01-01")

last_date <- max(debt_gdp_graph$date, na.rm = TRUE)
last_year <- format(last_date, "%Y")

last_date  <- max(debt_gdp_graph$date, na.rm = TRUE)
first_date <- min(debt_gdp_graph$date, na.rm = TRUE)

x_breaks <- sort(
  seq.Date(
    from = last_date,
    to   = first_date,
    by   = "-10 years"
  )
)
p_debt_gdp <- ggplot(debt_gdp_graph, aes(x = date, y = debt_gdp)) +
  geom_area(fill = "#1F4E79", alpha = 0.18) +
  geom_line(color = "#1F4E79", linewidth = 1.35) +
  geom_hline(yintercept = 100, color = "grey55", linewidth = 0.45, linetype = "dashed") +

  scale_x_date(
    breaks = x_breaks,
    date_labels = "%Y",
    expand = expansion(mult = c(0.01, 0.02))
  ) +
  scale_y_continuous(
    labels = label_number(suffix = "%"),
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    #title = "Public debt",
    #subtitle = "Federal Debt Held by the Public, Percent of nominal GDP",
    x = NULL,
    y = NULL,
    caption = "Source: FRED."
  ) +
  theme_minimal(base_size = 15) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 21, color = "#1B1B1B"),
    plot.subtitle = element_text(hjust = 0.5,size = 14, color = "grey30", margin = margin(t = 3, b = 12)),
    plot.caption = element_text(size = 9.5, color = "grey45", hjust = 0),
    axis.text = element_text(color = "grey25"),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey88", linewidth = 0.35),
    plot.margin = margin(12, 18, 10, 12)
  )


p_debt_gdp_alternative <- ggplot(debt_gdp, aes(x = date, y = debt_gdp)) +
  geom_area(fill = "#1F4E79", alpha = 0.18) +
  geom_line(color = "#1F4E79", linewidth = 1.35) +
  geom_line(
    data = interest_gdp_plot,
    aes(x = date, y = interest_gdp * interest_axis_multiplier),
    inherit.aes = FALSE,
    color = "#D97941",
    linewidth = 1.15
  ) +
  geom_hline(yintercept = 100, color = "grey55", linewidth = 0.45, linetype = "dashed") +
  scale_x_date(
    date_breaks = "10 years",
    date_labels = "%Y",
    expand = expansion(mult = c(0.01, 0.02))
  ) +
  scale_y_continuous(
    labels = label_number(suffix = "%"),
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.08)),
    sec.axis = sec_axis(
      ~ . / interest_axis_multiplier,
      name = "Net interest outlays (% of GDP)",
      labels = label_number(accuracy = 0.1, suffix = "%")
    )
  ) +
  labs(
    title = "Public debt and net interest burden",
    subtitle = "Federal debt held by the public and net interest outlays relative to GDP",
    x = NULL,
    y = "Debt held by the public (% of GDP)",
    caption = "Net interest outlays use FRED series FYOIGDA188S. Source: FRED."
  ) +
  theme_minimal(base_size = 15) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 21, color = "#1B1B1B"),
    plot.subtitle = element_text(hjust = 0.5,size = 14, color = "grey30", margin = margin(t = 3, b = 12)),
    plot.caption = element_text(size = 9.5, color = "grey45", hjust = 0),
    axis.text = element_text(color = "grey25"),
    axis.title.y.left = element_text(color = "#1F4E79"),
    axis.title.y.right = element_text(color = "#D97941"),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey88", linewidth = 0.35),
    plot.margin = margin(12, 18, 10, 12)
  )

source("Scripts/config.R")

OVERLEAF_DIR <- file.path(dirname(RW_DIR), "Applications", "Overleaf", "RW")
OVERLEAF_FIGURE_DIR <- file.path(OVERLEAF_DIR, "Figures")

ggsave(
  filename = file.path(OVERLEAF_FIGURE_DIR, "debt_gdp_motivation.pdf"),
  plot = p_debt_gdp,
  width = 8.8,
  height = 5.0
)

ggsave(
  filename = file.path(OVERLEAF_FIGURE_DIR, "debt_gdp_motivation_alternative.pdf"),
  plot = p_debt_gdp_alternative,
  width = 8.8,
  height = 5.0
)

## Deficit primaire + charges d'interet: 

fiscal_decomposition <- budget_balance |>
  select(date, budget_balance = value) |>
  left_join(
    interest |> select(date, interest = value),
    by = "date"
  ) |>
  mutate(
    budget_deficit  = budget_balance,
    primary_deficit = budget_deficit + interest,
    interest = -interest
  )

library(tidyr)
library(ggplot2)
library(scales)

# Keep the post-2008 period for a clear motivation graph
fiscal_plot_data <- fiscal_decomposition |>
  filter(
    date >= as.Date("1970-01-01"),
    !is.na(primary_deficit),
    !is.na(interest)
  )

# Long format for stacked bars
fiscal_plot_long <- fiscal_plot_data |>
  select(date, primary_deficit, interest) |>
  pivot_longer(
    cols = c(primary_deficit, interest),
    names_to = "component",
    values_to = "value"
  ) |>
  mutate(
    component = recode(
      component,
      primary_deficit = "Primary balance",
      interest = "Interest charges"
    ),
    # Controls both stacking and legend order
    component = factor(
      component,
      levels = c("Interest charges", "Primary balance")
    )
  )

# Latest observation for the annotation
# latest_fiscal <- fiscal_plot_data |>
#   slice_max(date, n = 1, with_ties = FALSE) |>
#   mutate(
#     interest_share = 100 * interest / budget_deficit,
#     annotation = paste0(
#       round(interest_share),
#       "% of the deficit\ncomes from interest"
#     )
#   )


last_date  <- max(fiscal_plot_long$date, na.rm = TRUE)
first_date <- min(fiscal_plot_long$date, na.rm = TRUE)

x_breaks_deficit <- sort(
  seq.Date(
    from = last_date,
    to   = first_date,
    by   = "-5 years"
  )
)

p_fiscal_decomposition <- ggplot(
  fiscal_plot_long,
  aes(x = date, y = value, fill = component)
) +
  geom_col(
    width = 280,
    color = "white",
    linewidth = 0.2
  ) +
  
  # # Total budget deficit
  # geom_line(
  #   data = fiscal_plot_data,
  #   aes(x = date, y = budget_deficit),
  #   inherit.aes = FALSE,
  #   color = "#222222",
  #   linewidth = 0.9
  # ) +
  # geom_point(
  #   data = fiscal_plot_data,
  #   aes(x = date, y = budget_deficit),
  #   inherit.aes = FALSE,
  #   color = "#222222",
  #   size = 1.5
  # ) +
  
  # # Highlight the latest observation
  # geom_label(
  #   data = latest_fiscal,
  #   aes(
  #     x = date,
  #     y = budget_deficit,
  #     label = annotation
  #   ),
  #   inherit.aes = FALSE,
  #   hjust = 1.08,
  #   vjust = -0.35,
  #   size = 3.8,
  #   fontface = "bold",
  #   color = "#B44C32",
  #   fill = "white",
  #   label.size = 0.25
  # ) +
  
  geom_hline(
    yintercept = 0,
    color = "grey45",
    linewidth = 0.4
  ) +
  
  scale_fill_manual(
    values = c(
      "Primary balance" = "#1F4E79",
      "Interest charges" = "#D97941"
    ),
    breaks = c("Primary balance", "Interest charges")
  ) +
  
  scale_x_date(
    breaks = x_breaks_deficit,
    date_labels = "%Y",
    expand = expansion(mult = c(0.01, 0.02))
  ) +
  
  
  # scale_x_date(
  #   date_breaks = "5 years",
  #   date_labels = "%Y",
  #   expand = expansion(mult = c(0.015, 0.04))
  # ) +
  
  scale_y_continuous(
    labels = label_number(
      accuracy = 1,
      suffix = "%"
    ),
    expand = expansion(mult = c(0.02, 0.15))
  ) +
  
  labs(
   # title = "Decomposition of the federal budget deficit:\nprimary deficit and interest charges",
    x = NULL,
    y = "Percent of GDP",
    fill = NULL
  ) +
  
  guides(
    fill = guide_legend(
      direction = "horizontal",
      reverse = TRUE
    )
  ) +
  
  theme_minimal(base_size = 15) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 19,
      color = "#1B1B1B",
      lineheight = 1.05,
      margin = margin(b = 10)
    ),
    plot.title.position = "plot",
  #  plot.margin = margin(t = 22, r = 18, b = 10, l = 12),
    plot.caption = element_text(
      size = 9,
      color = "grey45",
      hjust = 0
    ),
    axis.text = element_text(color = "grey25"),
    axis.title.y = element_text(size = 12),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom",
    legend.text = element_text(size = 12),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(
      color = "grey88",
      linewidth = 0.35
    ),
    plot.margin = margin(12, 18, 10, 12)
  )

p_fiscal_decomposition

ggsave(
  filename = file.path(OVERLEAF_FIGURE_DIR, "budget_deficit.pdf"),
  plot = p_fiscal_decomposition,
  width = 8.8,
  height = 5.0
)
