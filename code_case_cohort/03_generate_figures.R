pacman::p_load(ggplot2, patchwork)

res_dir <- file.path("simulations", "results")
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

load(file.path(res_dir, "cc_pvalues.RData"))

lv <- levels(cc_mat_log$Test)
lv[lv == "Likelihood ratio"] <- "Working likelihood ratio"
levels(cc_mat_log$Test) <- lv

make_cc_panel <- function(df, test_name, show_y = FALSE) {
  sub_df <- df[df$Test == test_name, , drop = FALSE]
  p <- ggplot(sub_df, aes(x = expected, y = observed)) +
    geom_point(colour = "#C55A11", alpha = 0.3, size = 0.9) +
    geom_abline(slope = 1, intercept = 0, linewidth = 0.4, colour = "grey20") +
    facet_wrap(~ Test) +
    coord_cartesian(xlim = c(0, 3), ylim = c(0, 2.5)) +
    labs(
      x = NULL,
      y = if (show_y) expression("Observed " * -log[10] * " " * italic(p) * "-values") else NULL
    ) +
    theme_bw(base_size = 11.5, base_family = "serif") +
    theme(
      aspect.ratio = 1,
      legend.position = "none",
      panel.grid = element_blank(),
      panel.border = element_rect(colour = "grey40", linewidth = 0.5),
      axis.title.y = element_text(size = 11.5, colour = "grey15", margin = margin(r = 8)),
      axis.text = element_text(size = 9.5, colour = "grey20"),
      axis.ticks = element_line(colour = "grey40", linewidth = 0.4),
      strip.background = element_rect(fill = "grey93", colour = "grey45", linewidth = 0.5),
      strip.text = element_text(size = 10, face = "bold", colour = "grey15")
    )
  if (!show_y) {
    p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  }
  p
}

p1 <- make_cc_panel(cc_mat_log, "Wald", show_y = TRUE)
p2 <- make_cc_panel(cc_mat_log, "Quasi-score", show_y = FALSE)
p3 <- make_cc_panel(cc_mat_log, "Working likelihood ratio", show_y = FALSE)
p4 <- make_cc_panel(cc_mat_log, "Working Wald", show_y = TRUE)
p5 <- make_cc_panel(cc_mat_log, "Working score", show_y = FALSE)

row1 <- p1 | p2 | p3
row2 <- (plot_spacer() | p4 | p5 | plot_spacer()) + plot_layout(widths = c(0.5, 1, 1, 0.5))

plotobj_cc <- (row1 / row2) +
  plot_annotation(
    caption = expression("Expected " * -log[10] * " " * italic(p) * "-values"),
    theme = theme(
      plot.caption = element_text(hjust = 0.5, size = 11.5, family = "serif", colour = "grey15", margin = margin(t = 6))
    )
  )

ggsave(
  filename = file.path(res_dir, "figure3.pdf"),
  plot = plotobj_cc,
  device = grDevices::cairo_pdf,
  width = 8.2,
  height = 5.6
)
