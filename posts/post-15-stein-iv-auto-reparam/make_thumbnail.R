library(ggplot2)
library(patchwork)

source("../../R/theme_blog.R")

j2 <- read.csv("advisor-j2-curve.csv", stringsAsFactors = FALSE)
rep_df <- read.csv("reparam-benchmarks.csv", stringsAsFactors = FALSE, na.strings = "NA")

j2_long <- rbind(
  data.frame(ratio = j2$precision_ratio, corr = j2$corr_s2z2, param = "sum_to_zero_vector[2]"),
  data.frame(ratio = j2$precision_ratio, corr = j2$corr_relative, param = "Reference-relative")
)
j2_long$param <- factor(j2_long$param, levels = c("sum_to_zero_vector[2]", "Reference-relative"))

p_left <- ggplot(j2_long, aes(x = ratio, y = corr, color = param, shape = param)) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.4) +
  scale_x_log10(breaks = c(1, 4, 16, 64), labels = c("1x", "4x", "16x", "64x")) +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.25)) +
  scale_color_manual(values = c(blog_colors$red, blog_colors$teal)) +
  labs(
    title = "Size-2 Coupling vs Precision Ratio",
    subtitle = "Asymmetric groups couple s2z[2]",
    x = "Precision ratio kappa_1 / kappa_2",
    y = "Posterior |corr|",
    color = NULL,
    shape = NULL
  ) +
  theme_blog(base_size = 9.3) +
  theme(
    legend.position = "bottom",
    legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(8, 8, 6, 8)
  )

rep_sub <- subset(rep_df, model != "arma11")
rep_sub$k_orig_num <- as.numeric(rep_sub$k_hat_orig)
rep_sub$label <- factor(
  rep_sub$model,
  levels = rev(rep_sub$model),
  labels = rev(c("Gamma (shape, rate)", "Exp hyperprior", "s2z[2] asymm", "Cauchy + Inv-chi2", "arK", "Neal funnel", "Eight schools (c)", "SIR pre-peak"))
)
k_long <- rbind(
  data.frame(label = rep_sub$label, k_hat = rep_sub$k_orig_num, stage = "Original"),
  data.frame(label = rep_sub$label, k_hat = rep_sub$k_hat_reparam, stage = "weftmc reparam")
)
k_long$stage <- factor(k_long$stage, levels = c("Original", "weftmc reparam"))

p_right <- ggplot(k_long, aes(x = k_hat, y = label, color = stage, shape = stage)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = blog_colors$text_light, linewidth = 0.5) +
  geom_point(size = 2.6, position = position_dodge(width = 0.35)) +
  scale_color_manual(values = c(blog_colors$red, blog_colors$teal)) +
  labs(
    title = "Automatic Stan Rewriting",
    subtitle = "Stein-IV PSIS k-hat (< 0.5 dashed)",
    x = "Pure Stein-IV PSIS k-hat",
    y = NULL,
    color = NULL,
    shape = NULL
  ) +
  theme_blog(base_size = 9.3) +
  theme(
    legend.position = "bottom",
    legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(8, 10, 6, 8)
  )

combined <- (p_left | p_right) +
  plot_annotation(
    theme = theme(
      plot.background = element_rect(fill = blog_colors$background, color = NA),
      plot.margin = margin(4, 6, 4, 4)
    )
  )

ggsave("thumbnail.png", combined, width = 8.0, height = 4.175, dpi = 120, bg = blog_colors$background)
