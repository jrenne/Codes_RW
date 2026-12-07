# Plot preferred-habitat holding proxies ---------------------------------------

# Locate the project root so the script works from either RW/ or Codes_RW/.
if (!exists("PROJECT_DIR", inherits = TRUE)) {
  if (file.exists("Scripts/config.R")) {
    source("Scripts/config.R")
  } else if (file.exists("Codes_RW/Scripts/config.R")) {
    source("Codes_RW/Scripts/config.R")
  } else {
    stop("Could not find Scripts/config.R. Run this from RW/ or Codes_RW/.", call. = FALSE)
  }
}

# Load the shared package helper and attach the packages used below.
if (!exists("attach_packages", inherits = TRUE)) {
  source(file.path(PROJECT_DIR, "Scripts/utils/data_cache.R"))
}

attach_packages(c("dplyr", "tidyr", "ggplot2", "zoo", "scales"))

# Load the constructed preferred-habitat proxy series.
input_file <- file.path(PROCESSED_DIR, "ph_holding_proxies.Rda")
if (!file.exists(input_file)) {
  stop("Missing ", input_file, ". Run Scripts/data/build_ph_holding_proxies.R first.", call. = FALSE)
}

load(input_file)

# Check that all variables needed for the figures are present.
required_cols <- c(
  "date",
  "Y_PH_S", "Y_PH_L", "Y_PH_dollar", "Y_PH_pi",
  "Y_PH_level", "Z1PH_cov"
)
missing_cols <- setdiff(required_cols, names(ph_holding_proxies))
if (length(missing_cols) > 0) {
  stop("Missing column(s) in ph_holding_proxies: ",
       paste(missing_cols, collapse = ", "), call. = FALSE)
}

# Create the output directory for all figures produced by this script.
plot_dir <- Sys.getenv(
  "RW_PH_PLOT_DIR", file.path(RW_DIR, "Output/Figures/PH holding proxies")
)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# Restrict all figures to the modern sample shown in the paper.
start_date <- as.Date("1980-01-01")

# Load the clean FRED-built L.210 object for sector-share decompositions.
z1_file <- file.path(DATA_DIR, "l210_fred.Rda")
if (!file.exists(z1_file)) {
  stop("Missing ", z1_file, ". Run Scripts/data/build_z1_holdings_fred.R first.", call. = FALSE)
}

z1_env <- new.env(parent = emptyenv())
load(z1_file, envir = z1_env)
if (!exists("l210", envir = z1_env, inherits = FALSE)) {
  stop("Expected object l210 in ", z1_file, call. = FALSE)
}
l210 <- z1_env$l210

# Reshape the four measurement proxies: short, long, nominal, and TIPS.
proxy_long <- ph_holding_proxies %>%
  transmute(
    date = as.Date(zoo::as.yearqtr(date)),
    `(a) Short maturity` = 100 * Y_PH_S,
    `(b) Long maturity` = 100 * Y_PH_L,
    `(c) Nominal` = 100 * Y_PH_dollar,
    `(d) TIPS` = 100 * Y_PH_pi
  ) %>%
  filter(date >= start_date) %>%
  pivot_longer(-date, names_to = "series", values_to = "value",
               values_drop_na = TRUE) %>%
  mutate(
    series = factor(
      series,
      levels = c(
        "(a) Short maturity",
        "(b) Long maturity",
        "(c) Nominal",
        "(d) TIPS"
      )
    )
  )

# Build data for the coverage figure: total PH holdings, covered PH holdings,
# and the covered share used to extrapolate maturity information.
coverage_long <- ph_holding_proxies %>%
  transmute(
    date = as.Date(zoo::as.yearqtr(date)),
    `Total private PH` = 100 * Y_PH_level,
    `Covered private PH` = 100 * Z1PH_cov,
    `Covered share` = 100 * Z1PH_cov / Y_PH_level
  ) %>%
  filter(date >= start_date) %>%
  pivot_longer(-date, names_to = "series", values_to = "value") %>%
  mutate(
    panel = if_else(
      series == "Covered share",
      "(b) Covered share (% of total private PH)",
      "(a) Holdings (% of GDP)"
    ),
    series = factor(
      series,
      levels = c("Total private PH", "Covered private PH", "Covered share")
    ),
    panel = factor(
      panel,
      levels = c(
        "(a) Holdings (% of GDP)",
        "(b) Covered share (% of total private PH)"
      )
    )
  )

# Common ggplot style, close to the complete-model diagnostic figures.
theme_ph_proxy <- function() {
  theme_minimal(base_size = 12) +
    theme(
      legend.position = "bottom",
      legend.title = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "gray88", linewidth = 0.35),
      plot.title = element_text(face = "bold", size = 13, hjust = 0.5),
      axis.title = element_text(size = 11),
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.text = element_text(face = "bold", size = 11),
      strip.background = element_blank(),
      plot.margin = margin(8, 10, 8, 10)
    )
}

# Combined four-series plot. This is useful for comparing levels on one axis.
plot_four_series <- ggplot(
  proxy_long,
  aes(x = date, y = value, linetype = series)
) +
  geom_hline(yintercept = 0, color = "gray55", linetype = "dotted") +
  geom_line(linewidth = 1.05, color = "black", na.rm = TRUE) +
  scale_linetype_manual(values = c("solid", "dashed", "dotdash", "dotted")) +
  scale_x_date(date_breaks = "5 years", date_labels = "%Y") +
  scale_y_continuous(labels = label_number(suffix = "%")) +
  labs(
    title = "Private preferred-habitat holding proxies",
    x = NULL,
    y = "Percent of GDP"
  ) +
  theme_ph_proxy()

# Faceted four-series plot. This is usually more readable for the appendix.
plot_four_series_facets <- ggplot(
  proxy_long,
  aes(x = date, y = value)
) +
  geom_hline(yintercept = 0, color = "gray55", linetype = "dotted") +
  geom_line(linewidth = 1.15, color = "black", na.rm = TRUE) +
  geom_point(
    data = filter(proxy_long, series %in% c("(c) Nominal", "(d) TIPS")),
    size = 1.3, color = "black"
  ) +
  facet_wrap(~ series, ncol = 2, scales = "free_y", axes = "all_x") +
  scale_x_date(date_breaks = "5 years", date_labels = "%Y") +
  scale_y_continuous(labels = label_number(suffix = "%")) +
  labs(
    title = "Private preferred-habitat holding proxies",
    x = NULL,
    y = "Percent of GDP"
  ) +
  theme_ph_proxy()

# Plot total private PH holdings and the subset covered by maturity information.
plot_coverage <- ggplot(
  coverage_long,
  aes(x = date, y = value, linetype = series)
) +
  geom_hline(yintercept = 0, color = "gray55", linetype = "dotted") +
  geom_line(aes(color = series), linewidth = 1.15, na.rm = TRUE) +
  facet_wrap(~ panel, ncol = 1, scales = "free_y", axes = "all_x") +
  scale_color_manual(
    values = c(
      "Total private PH" = "black",
      "Covered private PH" = "darkgrey",
      "Covered share" = "black"
    )
  ) +
  scale_linetype_manual(
    values = c(
      "Total private PH" = "solid",
      "Covered private PH" = "dashed",
      "Covered share" = "solid"
    )
  ) +
  scale_x_date(date_breaks = "5 years", date_labels = "%Y") +
  scale_y_continuous(labels = label_number(suffix = "%")) +
  labs(
    title = "Covered and total private preferred-habitat holdings",
    x = NULL,
    y = NULL
  ) +
  theme_ph_proxy()

# Aggregate L.210 holder sectors into the empirical PH and arbitrageur blocks.
sector_shares <- l210 %>%
  transmute(
    date = as.Date(zoo::as.yearqtr(date)),
    total_holdings = all_sectors_treasury_securities_asset,
    `Real sector` =
      households_and_nonprofit_organizations_treasury_se +
      nonfinancial_corporate_business_treasury_securitie +
      nonfinancial_noncorporate_business_total_u_s_gover +
      state_and_local_governments_treasury_securities_ex,
    `Monetary authority` =
      monetary_authority_treasury_st +
      monetary_authority_treasury_lt,
    `Insurance companies` =
      insurance_companies_treasury_securities_st +
      insurance_companies_treasury_securities_lt,
    `Pension funds` = pension_funds,
    `Money market funds` =
      money_market_funds_treasury_st +
      money_market_funds_treasury_lt,
    `Mutual funds` =
      mutual_funds_treasury_st +
      mutual_funds_treasury_lt,
    `Rest of the world` =
      rest_of_the_world_treasury_st +
      rest_of_the_world_treasury_lt,
    `Banking sector` =
      u_s_chartered_depository_institutions_treasury_sec +
      foreign_banking_offices_in_the_u_s_treasury_securi +
      banks_in_u_s_affiliated_areas_treasury_securities_ +
      credit_unions_treasury_securities_asset,
    `Financial intermediaries` =
      closed_end_funds_treasury_securities_asset +
      exchange_traded_funds_treasury_securities_asset +
      government_sponsored_enterprises_treasury_securiti +
      issuers_of_asset_backed_securities_treasury_securi +
      security_brokers_and_dealers_treasury_securities_n +
      holding_companies_treasury_securities_asset +
      other_financial_business_treasury_securities_held_
  ) %>%
  filter(date >= start_date) %>%
  pivot_longer(
    -c(date, total_holdings),
    names_to = "sector",
    values_to = "holdings"
  ) %>%
  mutate(
    share = 100 * holdings / total_holdings,
    block = if_else(
      sector %in% c("Banking sector", "Financial intermediaries"),
      "Arbitrageurs",
      "Private PH block"
    ),
    sector = factor(
      sector,
      levels = c(
        "Rest of the world",
        "Real sector",
        "Monetary authority",
        "Insurance companies",
        "Pension funds",
        "Money market funds",
        "Mutual funds",
        "Banking sector",
        "Financial intermediaries"
      )
    ),
    block = factor(block, levels = c("Private PH block", "Arbitrageurs"))
  )

# Collapse sector shares into the two investor blocks used in the model mapping.
block_shares <- sector_shares %>%
  group_by(date, block) %>%
  summarise(share = sum(share, na.rm = TRUE), .groups = "drop")

# Color palette for the sector-composition area plot.
sector_share_colors <- c(
  "Rest of the world" = "#4E79A7",
  "Real sector" = "#59A14F",
  "Monetary authority" = "#F28E2B",
  "Insurance companies" = "#76B7B2",
  "Pension funds" = "#EDC948",
  "Money market funds" = "#B07AA1",
  "Mutual funds" = "#9C755F",
  "Banking sector" = "#E15759",
  "Financial intermediaries" = "#BAB0AC"
)

# Plot the share of total Treasury holdings held by each investor block.
plot_block_shares <- ggplot(
  block_shares,
  aes(x = date, y = share, linetype = block)
) +
  geom_hline(yintercept = 0, color = "gray55", linetype = "dotted") +
  geom_line(aes(color = block), linewidth = 1.25, na.rm = TRUE) +
  scale_color_manual(
    values = c("Private PH block" = "black", "Arbitrageurs" = "darkgrey")
  ) +
  scale_linetype_manual(
    values = c("Private PH block" = "solid", "Arbitrageurs" = "dashed")
  ) +
  scale_x_date(date_breaks = "5 years", date_labels = "%Y") +
  scale_y_continuous(labels = label_number(suffix = "%")) +
  labs(
    title = "Treasury holdings by investor block",
    x = NULL,
    y = "Share of total Treasury holdings"
  ) +
  theme_ph_proxy()

# Plot the sector composition inside each block to identify the main holders.
plot_sector_shares <- ggplot(
  sector_shares,
  aes(x = date, y = share, fill = sector)
) +
  geom_area(color = "white", linewidth = 0.12, na.rm = TRUE) +
  facet_wrap(~ block, ncol = 1, scales = "free_y", axes = "all_x") +
  scale_fill_manual(values = sector_share_colors, drop = FALSE) +
  scale_x_date(date_breaks = "5 years", date_labels = "%Y") +
  scale_y_continuous(labels = label_number(suffix = "%")) +
  labs(
    title = "Sectoral composition of Treasury holdings",
    x = NULL,
    y = "Share of total Treasury holdings"
  ) +
  theme_ph_proxy()

# Plot the sector composition inside each block to identify the main holders.
plot_sector_shares_slides <- ggplot(
  sector_shares,
  aes(x = date, y = share, fill = sector)
) +
  geom_area(color = "white", linewidth = 0.12, na.rm = TRUE) +
  facet_wrap(~ block, ncol = 1, scales = "free_y", axes = "all_x") +
  scale_fill_manual(values = sector_share_colors, drop = FALSE) +
  scale_x_date(date_breaks = "5 years", date_labels = "%Y") +
  scale_y_continuous(labels = label_number(suffix = "%")) +
  labs(
    #title = "Sectoral composition of Treasury holdings",
    x = NULL,
    y = "Share of total Treasury holdings"
  ) +
  theme_ph_proxy()

# Save the four PH proxy series in combined and faceted formats.
ggsave(
  file.path(plot_dir, "ph_holding_proxies_four_series.pdf"),
  plot = plot_four_series,
  width = 8,
  height = 4.8
)

ggsave(
  file.path(plot_dir, "ph_holding_proxies_four_series.png"),
  plot = plot_four_series,
  width = 8,
  height = 4.8,
  dpi = 300
)

ggsave(
  file.path(plot_dir, "ph_holding_proxies_four_series_facets.pdf"),
  plot = plot_four_series_facets,
  width = 8,
  height = 5.8
)

ggsave(
  file.path(plot_dir, "ph_holding_proxies_four_series_facets.png"),
  plot = plot_four_series_facets,
  width = 8,
  height = 5.8,
  dpi = 300
)

# Save the coverage diagnostics for the maturity-information subset.
ggsave(
  file.path(plot_dir, "ph_holding_proxies_coverage.pdf"),
  plot = plot_coverage,
  width = 8,
  height = 5.8
)

ggsave(
  file.path(plot_dir, "ph_holding_proxies_coverage.png"),
  plot = plot_coverage,
  width = 8,
  height = 5.8,
  dpi = 300
)

# Save the PH-versus-arbitrageur block shares.
ggsave(
  file.path(plot_dir, "treasury_holdings_ph_arbitrageur_block_shares.pdf"),
  plot = plot_block_shares,
  width = 8,
  height = 4.8
)

ggsave(
  file.path(plot_dir, "treasury_holdings_ph_arbitrageur_block_shares.png"),
  plot = plot_block_shares,
  width = 8,
  height = 4.8,
  dpi = 300
)

# Save the detailed sector-share decomposition by investor block.
ggsave(
  file.path(plot_dir, "treasury_holdings_sector_shares_by_block.pdf"),
  plot = plot_sector_shares,
  width = 8.5,
  height = 6.5
)

slides_file <- file.path(plot_dir, "treasury_holdings_sector_shares_by_block_slides.pdf")
ggsave(
  slides_file,
  plot = plot_sector_shares_slides,
  width = 8.5,
  height = 6.5
)
if (identical(Sys.getenv("RW_SYNC_OVERLEAF", "0"), "1")) {
  default_overleaf_dir <- file.path(dirname(RW_DIR), "Applications", "Overleaf", "RW")
  overleaf_figures <- file.path(Sys.getenv("RW_OVERLEAF_DIR", default_overleaf_dir), "Figures")
  if (!file.copy(slides_file, file.path(overleaf_figures, basename(slides_file)),
                 overwrite = TRUE)) {
    stop("Could not copy the slides figure to ", overleaf_figures, call. = FALSE)
  }
}

ggsave(
  file.path(plot_dir, "treasury_holdings_sector_shares_by_block.png"),
  plot = plot_sector_shares,
  width = 8.5,
  height = 6.5,
  dpi = 300
)

message("Saved PH holding proxy figures in: ", plot_dir)
