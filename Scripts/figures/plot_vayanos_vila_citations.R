# Cumulative OpenAlex citations to the circulated and published versions of
# Vayanos and Vila's preferred-habitat paper.

suppressPackageStartupMessages({
  library(ggplot2)
  library(readr)
})

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1]]) else ""
script_dir <- if (nzchar(script_path)) dirname(normalizePath(script_path)) else getwd()
project_dir <- normalizePath(file.path(script_dir, "..", ".."))

data_path <- file.path(
  project_dir,
  "Data", "literature", "vayanos_vila_citations_openalex_2026-08-20.csv"
)
output_dir <- file.path(project_dir, "Results", "figures", "literature")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

citations <- read_csv(data_path, show_col_types = FALSE)
citations <- citations[order(citations$year), ]
citations$cumulative_citing_works <- cumsum(citations$citing_works)

# OpenAlex reports 711 unique citing works in total. Two records have no
# publication year, so include them only in the final cumulative endpoint.
total_indexed_citing_works <- 711L
citations$cumulative_citing_works[nrow(citations)] <- total_indexed_citing_works

plot <- ggplot(citations, aes(x = year, y = cumulative_citing_works)) +
  geom_area(fill = "#E5E6FA", alpha = 0.85) +
  geom_line(linewidth = 1.05, color = "#2A30BE") +
  geom_point(size = 1.7, color = "#2A30BE") +
  geom_vline(xintercept = 2020.5, linewidth = 0.45, linetype = "22", color = "#2A30BE") +
  annotate(
    "text", x = 2020.7, y = 565, label = "Econometrica, 2021",
    hjust = 0, vjust = 1, size = 3.6, color = "#2A30BE"
  ) +
  annotate(
    "text", x = 2026.12, y = total_indexed_citing_works,
    label = "711", hjust = 0, vjust = 0.5,
    size = 4.4, fontface = "bold", color = "#2A30BE"
  ) +
  scale_x_continuous(
    breaks = c(2007, 2010, 2013, 2016, 2019, 2021, 2023, 2025),
    limits = c(2006.5, 2027.2), expand = c(0, 0)
  ) +
  scale_y_continuous(
    breaks = seq(0, 600, by = 200), limits = c(0, 760),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(x = NULL, y = "Cumulative citing works") +
  theme_minimal(base_size = 13, base_family = "sans") +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(linewidth = 0.35, color = "#D9D9D9"),
    axis.title.y = element_text(size = 12, margin = margin(r = 8)),
    axis.text = element_text(color = "#333333"),
    plot.margin = margin(4, 5, 2, 3)
  )

ggsave(
  file.path(output_dir, "vayanos_vila_citations_cumulative.pdf"),
  plot = plot, width = 8.8, height = 3.45, units = "in", device = grDevices::pdf,
  useDingbats = FALSE
)
ggsave(
  file.path(output_dir, "vayanos_vila_citations_cumulative.png"),
  plot = plot, width = 8.8, height = 3.45, units = "in", dpi = 220, bg = "white"
)
