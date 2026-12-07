# Compare model term premia with the published and survey-based series.
library(ggplot2)
source("Scripts/model/functions/complete_estimation_functions.R")
Rcpp::sourceCpp("Scripts/model/functions/functions_matrix.cpp")

estimate <- load_complete_model_result()
data <- estimate$environment
dates <- as.Date(data$inputs$obs$dates)
premia <- compute_complete_term_premia(
  estimate$spec, data$KF_out, data$StateSpace, data$inputs$Y, dates
)

benchmarks <- read.csv("Data/literature/term_premia_quarterly.csv")
benchmarks$date <- as.Date(benchmarks$date)
components <- c(ntp_model = "Nominal term premium",
                rtp_model = "Real term premium",
                irp_model = "Inflation risk premium")
model <- do.call(rbind, lapply(names(components), function(series) {
  data.frame(date = premia$date, year = premia$h / estimate$spec$freq,
             component = components[[series]], PH = premia[[series]])
}))
comparison <- merge(model, benchmarks, by = c("date", "year", "component"),
                    all.x = TRUE)
sources <- c(PH = "Preferred-habitat model", ACM = "Adrian, Crump and Moench",
             KW = "Kim and Wright", DKW = "D'Amico, Kim and Wei",
             SPF = "Yields and SPF")
long <- do.call(rbind, lapply(names(sources), function(source) {
  values <- comparison[[source]]
  rows <- is.finite(values)
  data.frame(comparison[rows, c("date", "year", "component")],
             value = values[rows], source = sources[[source]])
}))
long$source <- factor(long$source, levels = unname(sources))
long$component <- factor(long$component, levels = unname(components))
long$maturity <- factor(paste(long$year, "years"), levels = c("5 years", "10 years"))
survey_points <- long$source == sources[["SPF"]] &
  long$component != components[["irp_model"]]
colours <- setNames(c("#172634", "#2375A0", "#99642C", "#2B7866", "#843C6B"),
                    unname(sources))
styles <- setNames(c("solid", "solid", "42", "42", "13"), unname(sources))
widths <- setNames(c(.70, .48, .48, .54, .52), unname(sources))
legend <- guide_legend(nrow = 2L, byrow = TRUE)
chart <- ggplot(long, aes(date, value, colour = source, linetype = source,
                          linewidth = source)) +
  geom_hline(yintercept = 0, colour = "#A3ADB2", linewidth = .35) +
  geom_line(data = long[!survey_points, ]) +
  geom_point(data = long[survey_points, ], shape = 21, fill = "white",
             stroke = .65, size = 1.75) +
  facet_wrap(vars(component, maturity), ncol = 2L, scales = "free_y",
             labeller = labeller(.multi_line = FALSE)) +
  scale_colour_manual(NULL, values = colours, guide = legend) +
  scale_linetype_manual(NULL, values = styles, guide = legend) +
  scale_linewidth_manual(NULL, values = widths, guide = legend) +
  scale_x_date(breaks = seq(as.Date("2000-01-01"), as.Date("2025-01-01"),
                            by = "5 years"), date_labels = "%Y") +
  labs(x = NULL, y = "Annualized percentage points") +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.spacing = grid::unit(12, "pt"),
        strip.text = element_text(face = "bold", hjust = 0),
        legend.position = "bottom", legend.key.width = grid::unit(.9, "cm"),
        legend.text = element_text(size = 9), plot.margin = margin(5, 7, 2, 5))

figure_dir <- "Results/figures/model"
table_dir <- "Results/tables/model"
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(figure_dir, "complete_model_estimation_term_premia.pdf"),
       chart, width = 8.8, height = 6.5, device = grDevices::pdf, bg = "white")
write.csv(comparison, file.path(table_dir, "complete_model_term_premia.csv"),
          row.names = FALSE)
