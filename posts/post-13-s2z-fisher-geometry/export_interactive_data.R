#!/usr/bin/env Rscript
# Export real thinned Eight Schools CmdStan draws (Balanced, Standard, Precise)
# and verified CSV benchmark tables into interactive_data.js for the interactive
# blog-style HTML paper.

suppressPackageStartupMessages({
  library(cmdstanr)
  library(jsonlite)
})

options(mc.cores = min(4L, parallel::detectCores()))

repo_root <- "/Users/sean/Code/flexible-sum-to-zero"
stan_dir  <- file.path(repo_root, "eight schools")
res_dir   <- file.path(repo_root, "fisher_information", "results")
blog_dir  <- file.path(repo_root, "blog_paper")
dir.create(blog_dir, recursive = TRUE, showWarnings = FALSE)

bin_dir <- file.path(tempdir(), "s2z_blog_cmdstan_bin")
dir.create(bin_dir, recursive = TRUE, showWarnings = FALSE)

models <- c(
  "centered_conv", "centered_s2z",
  "scaled_conv", "scaled_s2z",
  "non_centered_conv", "non_centered_s2z"
)

compiled <- setNames(vector("list", length(models)), models)
for (m in models) {
  compiled[[m]] <- cmdstan_model(
    file.path(stan_dir, paste0(m, ".stan")),
    dir = bin_dir,
    force_recompile = FALSE
  )
}

J <- 8L
y_schools <- c(28, 8, -3, 7, -1, 1, 18, 12)
sigma_standard <- c(15, 10, 16, 11, 9, 11, 10, 18)
regimes <- list(
  balanced = rep(mean(sigma_standard), J),
  standard = sigma_standard,
  precise  = sigma_standard / 10.0
)

draws_export <- list()
for (reg in names(regimes)) {
  draws_export[[reg]] <- list()
  sdata <- list(J = J, y_j = y_schools, sigma_j = regimes[[reg]])
  for (m in models) {
    cat(sprintf("Sampling %s (%s) for interactive scatter cloud...\n", m, reg))
    fit <- compiled[[m]]$sample(
      data = sdata,
      seed = 20260828L,
      chains = 4L,
      parallel_chains = 4L,
      iter_warmup = 800L,
      iter_sampling = 600L,
      adapt_delta = 0.95,
      refresh = 0L,
      show_messages = FALSE,
      show_exceptions = FALSE
    )
    dm <- fit$draws(format = "matrix")
    np <- fit$sampler_diagnostics(format = "matrix")
    # Subsample 280 draws evenly across chains; retain all divergent draws if <= 280
    div_flag <- as.integer(np[, "divergent__"])
    div_idx <- which(div_flag == 1L)
    non_div_idx <- which(div_flag == 0L)
    if (length(div_idx) >= 100L) {
      keep_div <- div_idx[round(seq(1, length(div_idx), length.out = 90L))]
      keep_non <- non_div_idx[round(seq(1, length(non_div_idx), length.out = 190L))]
      idx <- sort(c(keep_div, keep_non))
    } else {
      n_rem <- 280L - length(div_idx)
      keep_non <- non_div_idx[round(seq(1, length(non_div_idx), length.out = n_rem))]
      idx <- sort(c(div_idx, keep_non))
    }

    log_tau <- round(log(dm[idx, "tau"]), 4)
    loc_par <- if (m %in% c("centered_conv", "scaled_conv", "non_centered_conv")) {
      round(dm[idx, "mu"], 4)
    } else {
      round(dm[idx, "theta"], 4)
    }
    eff1 <- switch(m,
      centered_conv     = round(dm[idx, "q_j[1]"], 4),
      centered_s2z      = round(dm[idx, "q_j[1]"], 4),
      scaled_conv       = round(dm[idx, "r_j[1]"], 4),
      scaled_s2z        = round(dm[idx, "h_j[1]"], 4),
      non_centered_conv = round(dm[idx, "z_j[1]"], 4),
      non_centered_s2z  = round(dm[idx, "z_j[1]"], 4)
    )
    eff2 <- switch(m,
      centered_conv     = round(dm[idx, "q_j[2]"], 4),
      centered_s2z      = round(dm[idx, "q_j[2]"], 4),
      scaled_conv       = round(dm[idx, "r_j[2]"], 4),
      scaled_s2z        = round(dm[idx, "h_j[2]"], 4),
      non_centered_conv = round(dm[idx, "z_j[2]"], 4),
      non_centered_s2z  = round(dm[idx, "z_j[2]"], 4)
    )
    draws_export[[reg]][[m]] <- list(
      log_tau = as.numeric(log_tau),
      loc     = as.numeric(loc_par),
      eff1    = as.numeric(eff1),
      eff2    = as.numeric(eff2),
      div     = as.integer(div_flag[idx]),
      loc_label  = if (grepl("_conv$", m)) "mu" else "theta",
      eff1_label = switch(m,
        centered_conv = "q[1]", centered_s2z = "q[1]",
        scaled_conv = "r[1]", scaled_s2z = "h[1]",
        non_centered_conv = "z[1]", non_centered_s2z = "z[1]"
      ),
      eff2_label = switch(m,
        centered_conv = "q[2]", centered_s2z = "q[2]",
        scaled_conv = "r[2]", scaled_s2z = "h[2]",
        non_centered_conv = "z[2]", non_centered_s2z = "z[2]"
      )
    )
  }
}

payload <- list(
  eight_schools_data = list(
    y = y_schools,
    sigma_balanced = regimes$balanced,
    sigma_standard = regimes$standard,
    sigma_precise  = regimes$precise
  ),
  eight_schools_mcmc = read.csv(file.path(res_dir, "eight_schools_mcmc_summary.csv")),
  eight_schools_hess = read.csv(file.path(res_dir, "eight_schools_hessian_verification.csv")),
  brms_analytic      = read.csv(file.path(res_dir, "brms_general_fisher_analytic.csv")),
  brms_benchmarks    = read.csv(file.path(res_dir, "brms_empirical_benchmarks.csv")),
  varying_sds        = read.csv(file.path(res_dir, "varying_sds_fisher_comparison.csv")),
  eight_schools_draws = draws_export
)

js_str <- paste0(
  "window.S2Z_PAPER_DATA = ",
  jsonlite::toJSON(payload, auto_unbox = TRUE, digits = 6),
  ";\n"
)
writeLines(js_str, file.path(blog_dir, "interactive_data.js"))
cat("Wrote", file.path(blog_dir, "interactive_data.js"), "successfully.\n")
