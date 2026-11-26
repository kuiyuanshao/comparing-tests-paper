pacman::p_load(ggplot2, patchwork)

res_dir <- file.path("simulations", "results")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

palette_vals <- c(C = "#C55A11", F = "#2B3A4A")
legend_labels <- c(C = expression(italic("\u03c7")^2 ~ "reference"), F = expression(italic(F) ~ "reference"))

relabel_tests <- function(df) {
  lv <- levels(df$Test)
  lv[lv == "Likelihood ratio"] <- "Working likelihood ratio"
  levels(df$Test) <- lv
  df
}

make_qq_block <- function(df, outcome, block_title, show_y = TRUE, show_strip_y = FALSE) {
  sub_df <- subset(df, `Outcome Distribution` == outcome)
  p <- ggplot(sub_df, aes(x = expected, y = observed, colour = `Reference Distribution`)) +
    geom_point(alpha = 0.3, size = 0.9) +
    geom_abline(slope = 1, intercept = 0, linewidth = 0.4, colour = "grey20") +
    facet_grid(Test ~ q) +
    coord_cartesian(xlim = c(0, 3), ylim = c(0, 2.5)) +
    labs(
      title = block_title,
      x = NULL,
      y = if (show_y) expression("Observed " * -log[10] * " " * italic(p) * "-values") else NULL,
      colour = NULL
    ) +
    scale_colour_manual(values = palette_vals, labels = legend_labels) +
    guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2.2))) +
    theme_bw(base_size = 11.5, base_family = "serif") +
    theme(
      aspect.ratio = 1,
      panel.grid = element_blank(),
      panel.border = element_rect(colour = "grey40", linewidth = 0.5),
      plot.title = element_text(hjust = 0.5, size = 11.5, colour = "grey15", margin = margin(b = 6)),
      axis.title.y = element_text(size = 11.5, colour = "grey15", margin = margin(r = 8)),
      axis.text = element_text(size = 9.5, colour = "grey20"),
      axis.ticks = element_line(colour = "grey40", linewidth = 0.4),
      strip.background = element_rect(fill = "grey93", colour = "grey45", linewidth = 0.5),
      strip.text = element_text(size = 10, face = "bold", colour = "grey15"),
      legend.text = element_text(size = 10.5, colour = "grey15"),
      legend.key = element_blank()
    )

  if (!show_y) {
    p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  }
  if (!show_strip_y) {
    p <- p + theme(strip.text.y = element_blank(), strip.background.y = element_blank())
  }
  p
}

make_page <- function(df25, df35, outcome, page_title = NULL) {
  p25 <- make_qq_block(df25, outcome, "25 design degrees of freedom", show_y = TRUE, show_strip_y = FALSE)
  p35 <- make_qq_block(df35, outcome, "35 design degrees of freedom", show_y = FALSE, show_strip_y = TRUE)
  combined <- (p25 | p35) +
    plot_layout(guides = "collect") +
    plot_annotation(
      title = page_title,
      caption = expression("Expected " * -log[10] * " " * italic(p) * "-values"),
      theme = theme(
        plot.title = element_text(hjust = 0.5, size = 13, face = "bold", family = "serif", colour = "grey10", margin = margin(b = 6)),
        plot.caption = element_text(hjust = 0.5, size = 11.5, family = "serif", colour = "grey15", margin = margin(t = 6))
      )
    ) &
    theme(legend.position = "bottom", legend.margin = margin(t = 2, b = 0))
  combined
}

load(file.path(res_dir, "popu1_df25_pvalues.RData"))
load(file.path(res_dir, "popu1_df35_pvalues.RData"))
df25_mat_log <- relabel_tests(df25_mat_log)
df35_mat_log <- relabel_tests(df35_mat_log)

p_fig1a <- make_page(df25_mat_log, df35_mat_log, "Poisson", "(a) Poisson regression")
p_fig1b <- make_page(df25_mat_log, df35_mat_log, "Binomial", "(b) Logistic regression")

ggsave(file.path(res_dir, "figure1a.pdf"), plot = p_fig1a, device = grDevices::cairo_pdf, width = 9.5, height = 13.8)
ggsave(file.path(res_dir, "figure1b.pdf"), plot = p_fig1b, device = grDevices::cairo_pdf, width = 9.5, height = 13.8)

load(file.path(res_dir, "popu2_df25_pvalues.RData"))
load(file.path(res_dir, "popu2_df35_pvalues.RData"))
df25_mat_log <- relabel_tests(df25_mat_log)
df35_mat_log <- relabel_tests(df35_mat_log)

p_fig2 <- make_page(df25_mat_log, df35_mat_log, "Poisson")
ggsave(file.path(res_dir, "figure2.pdf"), plot = p_fig2, device = grDevices::cairo_pdf, width = 9.5, height = 13.8)
