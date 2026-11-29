suppressPackageStartupMessages({
  library(cmdstanr)
  library(posterior)
})

# Mixed-sample-size benchmark from Pinkney (2024) / Betancourt (2017):
# K = 9 groups with sample sizes n = (10, 5, 1000, 10, 1, 5, 100, 10, 5), sigma = 10.
stan_code <- "
data {
  int<lower=1> N;
  int<lower=2> J;
  array[N] int<lower=1, upper=J> indiv_idx;
  vector[N] y;
  real<lower=0> sigma;
  vector<lower=0, upper=1>[J] w;
}
parameters {
  real theta;
  real<lower=0> tau;
  vector[J - 1] z_raw;
}
transformed parameters {
  vector[J] u = sum_to_zero_constrain(z_raw);
  vector[J] d = tau * (1 - w) + w;
  vector[J] u_div_d = u ./ d;
  vector[J] z_eff = u_div_d - mean(u_div_d);
  vector[J] c = tau * z_eff;
}
model {
  theta ~ normal(0, hypot(5.0, tau / sqrt(J)));
  tau ~ normal(0, 5);
  z_eff ~ std_normal();
  target += -sum(log(d)) + log(mean(d));
  y ~ normal(theta + c[indiv_idx], sigma);
}
generated quantities {
  real mu;
  vector[J] alpha_indiv;
  {
    real v_bar = square(tau) / J;
    real v_tot = 25.0 + v_bar;
    real m = normal_rng((v_bar / v_tot) * theta, sqrt(25.0 * v_bar / v_tot));
    mu = theta - m;
    alpha_indiv = theta + c;
  }
}
"

build_dir <- tempdir()
stan_file <- file.path(build_dir, "partial_centered_s2z.stan")
writeLines(stan_code, stan_file)
mod <- cmdstan_model(stan_file, dir = build_dir)

J <- 9L
n_j <- c(10L, 5L, 1000L, 10L, 1L, 5L, 100L, 10L, 5L)
N <- sum(n_j)
indiv_idx <- rep(seq_len(J), n_j)
sigma <- 10.0
j_info <- n_j / (sigma^2)

run_regime <- function(tau_true, seed = 20261129L) {
  set.seed(seed)
  a_true <- rnorm(J, 0, tau_true)
  y <- rnorm(N, 2.0 + a_true[indiv_idx], sigma)
  ybar_j <- as.numeric(tapply(y, indiv_idx, mean))

  # Closed-form DerSimonian-Laird precision-weighted moment pilot (floored at 0.50^2)
  ybar_w <- sum(j_info * ybar_j) / sum(j_info)
  Q_stat <- sum(j_info * (ybar_j - ybar_w)^2)
  C_denom <- sum(j_info) - sum(j_info^2) / sum(j_info)
  tau2_pilot <- max(0.50^2, (Q_stat - (J - 1)) / C_denom)
  w_pcp <- 1.0 / (1.0 + tau2_pilot * j_info)

  configs <- list(
    scaled_s2z = rep(0.0, J),
    non_centered_s2z = rep(1.0, J),
    partial_s2z = w_pcp
  )
  rows <- lapply(names(configs), function(nm) {
    odir <- file.path(build_dir, paste0("out_", tau_true, "_", nm))
    dir.create(odir, recursive = TRUE, showWarnings = FALSE)
    fit <- mod$sample(
      data = list(N = N, J = J, indiv_idx = indiv_idx, y = y, sigma = sigma, w = configs[[nm]]),
      output_dir = odir,
      seed = seed, chains = 4, parallel_chains = 4,
      iter_warmup = 1000, iter_sampling = 2000, adapt_delta = 0.80,
      refresh = 0, show_messages = FALSE
    )
    divs <- sum(fit$diagnostic_summary(quiet = TRUE)$num_divergent)
    lf <- sum(fit$sampler_diagnostics(format = "df")$n_leapfrog__)
    s <- fit$summary(
      c("mu", "theta", "tau", paste0("alpha_indiv[", seq_len(J), "]")),
      posterior::default_summary_measures(),
      posterior::default_convergence_measures(),
      mcse = posterior::mcse_mean
    )
    data.frame(
      tau_true = tau_true,
      tau_pilot = round(sqrt(tau2_pilot), 3),
      model = nm,
      divergences = divs,
      lf_per_draw = round(lf / 8000, 2),
      tau_ess_1k = round(1000 * s$ess_bulk[s$variable == "tau"] / lf, 2),
      theta_ess_1k = round(1000 * s$ess_bulk[s$variable == "theta"] / lf, 2),
      min_ess_1k = round(1000 * min(s$ess_bulk) / lf, 2),
      tau_mean = round(s$mean[s$variable == "tau"], 3),
      tau_mcse = round(s$mcse[s$variable == "tau"], 4),
      mu_mean = round(s$mean[s$variable == "mu"], 3),
      mu_mcse = round(s$mcse[s$variable == "mu"], 4)
    )
  })
  cat(sprintf("tau_true = %.2f (pilot = %.2f) w_pcp = (%s)\n",
              tau_true, sqrt(tau2_pilot), paste(round(w_pcp, 3), collapse = ", ")))
  do.call(rbind, rows)
}

out <- rbind(run_regime(0.50), run_regime(3.00))
print(out, row.names = FALSE)
write.csv(
  out,
  "/Users/sean/Code/flexible-sum-to-zero/fisher_information/results/partial_centering_s2z_summary.csv",
  row.names = FALSE
)
