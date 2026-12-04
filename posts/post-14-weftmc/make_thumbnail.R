library(ggplot2)
library(patchwork)

source("../../R/theme_blog.R")

holdout <- read.csv("holdout-comparison.csv", stringsAsFactors = FALSE)
disc <- read.csv("discourse-41542-results.csv", stringsAsFactors = FALSE, na.strings = "NA")

# Left panel: PosteriorDB holdout worst-seed ESS/s ratio of WeftMC vs each CmdStan baseline
w <- subset(holdout, arm_key == "weftmc")
base_list <- lapply(
  list(
    c("stan_dense", "vs Stan dense"),
    c("stan_pathfinder_dense", "vs PF+dense"),
    c("stan_diag", "vs Stan diag")
  ),
  function(info) {
    b <- subset(holdout, arm_key == info[1])
    m <- merge(w, b, by = c("case_id", "short_name", "seed"), suffixes = c("_w", "_b"))
    m$ratio <- m$ess_per_second_w / m$ess_per_second_b
    agg <- aggregate(ratio ~ short_name, data = m, FUN = min)
    agg$baseline <- info[2]
    agg
  }
)
df_left <- do.call(rbind, base_list)
ord <- subset(df_left, baseline == "vs Stan dense")
ord_levels <- ord$short_name[order(ord$ratio)]
df_left$short_name <- factor(df_left$short_name, levels = ord_levels)
df_left$baseline <- factor(df_left$baseline, levels = c("vs Stan dense", "vs PF+dense", "vs Stan diag"))

p_left <- ggplot(df_left, aes(x = ratio, y = short_name, color = baseline, shape = baseline)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = blog_colors$text_light, linewidth = 0.5) +
  geom_point(size = 2.9, position = position_dodge(width = 0.42)) +
  scale_x_log10(
    breaks = c(1, 2, 5, 10, 50, 150),
    labels = c("1x", "2x", "5x", "10x", "50x", "150x")
  ) +
  scale_color_manual(values = c(blog_colors$teal, blog_colors$purple, blog_colors$gold)) +
  labs(
    title = "WeftMC Holdout ESS/s Ratios",
    subtitle = "Worst-seed ratio across 6 holdouts",
    x = "Min-seed ESS/s ratio (>1 favors WeftMC)",
    y = NULL,
    color = NULL,
    shape = NULL
  ) +
  theme_blog(base_size = 9.5) +
  theme(
    legend.position = "bottom",
    legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(8, 8, 6, 8)
  )

# Right panel: Discourse 41542 worst R-hat across hard hierarchical models
focus_cases <- c(
  "rbest_dmap_j2", "rbest_dmap_j4", "loss_nl_log_corr",
  "pm25_cluster_log_region", "pupil_fit4", "pupil_fit5"
)
df_right <- subset(
  disc,
  case_id %in% focus_cases & arm_key %in% c("weftmc", "stan_diag", "stan_dense", "stan_pathfinder")
)
df_right$case_label <- factor(
  df_right$case_id,
  levels = rev(focus_cases),
  labels = rev(c("RBesT J=2", "RBesT J=4", "Loss NL corr", "PM2.5 log-reg", "Pupil fit4", "Pupil fit5"))
)
df_right$arm_short <- factor(
  df_right$arm_key,
  levels = c("weftmc", "stan_diag", "stan_dense", "stan_pathfinder"),
  labels = c("WeftMC", "diag", "dense", "PF+dense")
)
df_right$clean <- df_right$divergences == 0 & df_right$max_rhat <= 1.05

p_right <- ggplot(df_right, aes(x = max_rhat, y = case_label, color = arm_short, shape = clean)) +
  geom_vline(xintercept = 1.01, linetype = "dashed", color = blog_colors$text_light, linewidth = 0.5) +
  geom_point(size = 2.9, position = position_dodge(width = 0.45)) +
  scale_x_continuous(
    trans = "log10",
    breaks = c(1.0, 1.2, 1.5, 2.0, 3.0),
    labels = c("1.0", "1.2", "1.5", "2.0", "3.0")
  ) +
  scale_color_manual(values = c(blog_colors$teal, blog_colors$blue, blog_colors$red, blog_colors$purple)) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 4), guide = "none") +
  labs(
    title = "Hierarchical Stress Suite",
    subtitle = "Max R-hat (x = divergences / stalled)",
    x = "Max rank-normalized R-hat",
    y = NULL,
    color = NULL
  ) +
  theme_blog(base_size = 9.5) +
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
