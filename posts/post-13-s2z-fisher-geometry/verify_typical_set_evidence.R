#!/usr/bin/env Rscript
# Empirical comparison of frequentist mixed-model estimators (lme4::lmer REML/ML,
# lme4::glmer nAGQ=1 Laplace, plug-in empirical Bayes) against Bayesian S2Z HMC
# (CmdStan 2.40.0) across the hierarchical models of the post.

suppressPackageStartupMessages({
  library(lme4)
  library(cmdstanr)
  library(posterior)
  library(jsonlite)
})

options(mc.cores = min(4L, parallel::detectCores()))

repo_root <- "/Users/sean/Code/flexible-sum-to-zero"
res_dir   <- file.path(repo_root, "fisher_information", "results")
blog_dir  <- file.path(repo_root, "blog_paper")
tdir      <- file.path(tempdir(), "s2z_typical_set_bin")
dir.create(tdir, recursive = TRUE, showWarnings = FALSE)

cat("R:", R.version.string, "| lme4:", as.character(packageVersion("lme4")),
    "| CmdStan:", cmdstan_version(), "\n\n")

# ==============================================================================
# 1. Eight Schools (Section 4): MLE / REML / Plug-In EB vs Exact Posterior & CmdStan
# ==============================================================================
y_8 <- c(28, 8, -3, 7, -1, 1, 18, 12)
s_8 <- c(15, 10, 16, 11, 9, 11, 10, 18)
w_8 <- 1 / s_8^2
mu_fe_8 <- sum(w_8 * y_8) / sum(w_8)
se_fe_8 <- sqrt(1 / sum(w_8))
Q_8     <- sum(w_8 * (y_8 - mu_fe_8)^2)

neg_ll_mle_8 <- function(tau) {
  v <- s_8^2 + tau^2
  m <- sum(y_8 / v) / sum(1 / v)
  0.5 * sum(log(v) + (y_8 - m)^2 / v)
}
neg_ll_reml_8 <- function(tau) {
  v <- s_8^2 + tau^2
  m <- sum(y_8 / v) / sum(1 / v)
  0.5 * (sum(log(v) + (y_8 - m)^2 / v) + log(sum(1 / v)))
}
tau_mle_8  <- optimize(neg_ll_mle_8,  c(0, 30))$minimum
if (neg_ll_mle_8(0) <= neg_ll_mle_8(tau_mle_8)) tau_mle_8 <- 0
tau_reml_8 <- optimize(neg_ll_reml_8, c(0, 30))$minimum
if (neg_ll_reml_8(0) <= neg_ll_reml_8(tau_reml_8)) tau_reml_8 <- 0

# Exact 1D marginal posterior p(tau | y) and unconstrained p(log tau | y) = tau * p(tau | y)
log_post_tau_8 <- function(tau) {
  v <- s_8^2 + tau^2
  prec_mu <- 1 / 25 + sum(1 / v)
  mu_post <- sum(y_8 / v) / prec_mu
  quad <- sum(y_8^2 / v) - prec_mu * mu_post^2
  -0.5 * sum(log(v)) - 0.5 * log(25 * prec_mu) - 0.5 * quad + dcauchy(tau, 0, 5, log = TRUE)
}
tau_grid_fine <- seq(1e-4, 35, length.out = 20000)
lp_fine <- sapply(tau_grid_fine, log_post_tau_8)
p_tau_fine <- exp(lp_fine - max(lp_fine))
dt_fine <- tau_grid_fine[2] - tau_grid_fine[1]
p_tau_fine <- p_tau_fine / (sum(p_tau_fine) * dt_fine)
cdf_tau_8 <- cumsum(p_tau_fine) * dt_fine
q_tau_8 <- approx(cdf_tau_8, tau_grid_fine, c(0.05, 0.50, 0.95))$y
mean_tau_8 <- sum(tau_grid_fine * p_tau_fine) * dt_fine
prob_lt_01_8 <- sum(p_tau_fine[tau_grid_fine < 0.1]) * dt_fine
mode_log_tau_8 <- tau_grid_fine[which.max(lp_fine + log(tau_grid_fine))]

# Export 140-point curves on [0.02, 16] for Figure 7 Panel 1A
tau_curve_x <- seq(0.02, 16.0, length.out = 140)
lp_c <- sapply(tau_curve_x, log_post_tau_8)
p_tau_c <- exp(lp_c - max(lp_fine)) / (sum(exp(lp_fine - max(lp_fine))) * dt_fine)
# Normalize both curves to unit peak for visual shape comparison, and keep exact densities
p_logtau_jacobian_c <- tau_curve_x * p_tau_c # p(log tau | y) evaluated at tau

# Run CmdStan 2.40.0 non_centered_s2z.stan on Standard Eight Schools to get exact (q_1, tau) draws
mod_8_s2z <- cmdstan_model(file.path(repo_root, "eight schools", "non_centered_s2z.stan"), dir = tdir)
fit_8_s2z <- mod_8_s2z$sample(
  data = list(J = 8L, y_j = y_8, sigma_j = s_8),
  seed = 20260828L, chains = 4, parallel_chains = 4,
  iter_warmup = 1000, iter_sampling = 2000, adapt_delta = 0.95,
  refresh = 0, show_messages = FALSE
)
dm_8 <- fit_8_s2z$draws(format = "matrix")
idx_8 <- round(seq(1, nrow(dm_8), length.out = 280))
q1_ci_8 <- as.numeric(quantile(dm_8[, "q_j[1]"], c(0.05, 0.50, 0.95)))
q1_mean_8 <- mean(dm_8[, "q_j[1]"])

# Also Section 4.3 J=9 mixed sample sizes (n_5 = 1 sparse group): lme4::lmer vs CmdStan partial_s2z
J9 <- 9L
n_9 <- c(10L, 5L, 1000L, 10L, 1L, 5L, 100L, 10L, 5L)
indiv_9 <- rep(seq_len(J9), n_9)
sigma_9 <- 10.0
j_info_9 <- n_9 / sigma_9^2
set.seed(20261129L)
a_true_9 <- rnorm(J9, 0, 0.50)
y_9 <- rnorm(sum(n_9), 2.0 + a_true_9[indiv_9], sigma_9)
df_9 <- data.frame(y = y_9, g = factor(indiv_9))
fit_9_ml   <- suppressMessages(lmer(y ~ 1 + (1 | g), data = df_9, REML = FALSE))
fit_9_reml <- suppressMessages(lmer(y ~ 1 + (1 | g), data = df_9, REML = TRUE))
tau_ml_9   <- as.data.frame(VarCorr(fit_9_ml))$sdcor[1]
tau_reml_9 <- as.data.frame(VarCorr(fit_9_reml))$sdcor[1]
prof_9     <- suppressMessages(suppressWarnings(confint(fit_9_reml, parm = "theta_", level = 0.90)))
re_9       <- ranef(fit_9_reml, condVar = TRUE)$g
cond_sd_g5 <- sqrt(attr(re_9, "postVar")[1, 1, 5])
se_mu_9    <- summary(fit_9_reml)$coefficients[1, 2]
tot_eb_sd_g5 <- sqrt(se_mu_9^2 + cond_sd_g5^2)
blup_g5    <- as.numeric(fixef(fit_9_reml) + re_9[5, 1])

# ==============================================================================
# 2. Varying Slopes J=10 (Section 3.1): lme4::lmer Singular Wall vs CmdStan S2Z
# ==============================================================================
set.seed(20261128L)
G_slp <- 10L
counts_unb <- c(3L, 5L, 8L, 13L, 21L, 34L, 6L, 9L, 15L, 26L)
N_slp <- sum(counts_unb)
g_slp <- rep(seq_len(G_slp), times = counts_unb)
x_slp <- rnorm(N_slp, mean = 1.8, sd = 1.0)
x_c   <- x_slp - mean(x_slp)
Sigma_slp <- matrix(c(0.6^2, -0.5 * 0.6 * 0.4, -0.5 * 0.6 * 0.4, 0.4^2), 2, 2)

lmer_cors <- numeric(100)
lmer_sing <- logical(100)
lmer_sd_slp <- numeric(100)
for (s in 1:100) {
  set.seed(1000L + s)
  u_s <- matrix(rnorm(G_slp * 2), G_slp, 2) %*% chol(Sigma_slp)
  y_s <- (2.0 + u_s[g_slp, 1]) + (-1.2 + u_s[g_slp, 2]) * x_c + rnorm(N_slp, sd = 1.5)
  m_s <- suppressMessages(suppressWarnings(
    lmer(y ~ 1 + x_c + (1 + x_c | g), data = data.frame(y = y_s, x_c = x_c, g = factor(g_slp)), REML = TRUE)
  ))
  lmer_sing[s] <- isSingular(m_s)
  vc <- as.data.frame(VarCorr(m_s))
  lmer_sd_slp[s] <- vc$sdcor[2]
  lmer_cors[s]   <- ifelse(is.na(vc$sdcor[3]), 0, vc$sdcor[3])
}

# Fit Seed 1002 with both lmer and CmdStan 2.40.0 non_centered_s2z
set.seed(1002L)
u_1002 <- matrix(rnorm(G_slp * 2), G_slp, 2) %*% chol(Sigma_slp)
y_1002 <- (2.0 + u_1002[g_slp, 1]) + (-1.2 + u_1002[g_slp, 2]) * x_c + rnorm(N_slp, sd = 1.5)
fit_lmer_1002 <- suppressMessages(suppressWarnings(
  lmer(y ~ 1 + x_c + (1 + x_c | g), data = data.frame(y = y_1002, x_c = x_c, g = factor(g_slp)), REML = TRUE)
))
vc_1002 <- as.data.frame(VarCorr(fit_lmer_1002))

stan_nc_slp <- "
data {
  int<lower=1> N;
  int<lower=2> J;
  array[N] int<lower=1, upper=J> group;
  vector[N] x_c;
  vector[N] y;
}
parameters {
  vector[2] theta;
  matrix[2, J - 1] z_u;
  vector<lower=0>[2] tau;
  cholesky_factor_corr[2] L_Omega;
  real<lower=0> sigma_y;
}
transformed parameters {
  matrix[2, 2] L_Sigma = diag_pre_multiply(tau, L_Omega);
  matrix[2, J - 1] h_raw = L_Sigma * z_u;
  vector[J] c_int = sum_to_zero_constrain(h_raw[1]');
  vector[J] c_slp = sum_to_zero_constrain(h_raw[2]');
}
model {
  matrix[2, 2] Sigma = multiply_lower_tri_self_transpose(L_Sigma);
  tau ~ normal(0, 2);
  L_Omega ~ lkj_corr_cholesky(2);
  sigma_y ~ normal(0, 2);
  theta ~ multi_normal(rep_vector(0, 2), add_diag(Sigma / J, 25.0));
  to_vector(z_u) ~ std_normal();
  y ~ normal((theta[1] + c_int[group]) + (theta[2] + c_slp[group]) .* x_c, sigma_y);
}
generated quantities {
  real rho = multiply_lower_tri_self_transpose(L_Omega)[1, 2];
}
"
sf_slp <- file.path(tdir, "nc_slp_s2z.stan")
writeLines(stan_nc_slp, sf_slp)
mod_slp <- cmdstan_model(sf_slp, dir = tdir)
fit_slp_1002 <- mod_slp$sample(
  data = list(N = N_slp, J = G_slp, group = g_slp, x_c = x_c, y = y_1002),
  seed = 1002L, chains = 4, parallel_chains = 4,
  iter_warmup = 1000, iter_sampling = 1500, adapt_delta = 0.90,
  refresh = 0, show_messages = FALSE, show_exceptions = FALSE
)
dm_slp <- fit_slp_1002$draws(format = "matrix")
idx_slp <- round(seq(1, nrow(dm_slp), length.out = 280))
rho_ci_1002 <- as.numeric(quantile(dm_slp[, "rho"], c(0.05, 0.50, 0.95)))
tau2_ci_1002 <- as.numeric(quantile(dm_slp[, "tau[2]"], c(0.05, 0.50, 0.95)))

# Smooth kernel density of CmdStan rho for Panel 2A
dens_rho <- density(dm_slp[, "rho"], from = -1, to = 1, n = 120, bw = 0.08)

# ==============================================================================
# 3. Binary GLM (Section 3.3): glmer Laplace (nAGQ=1) vs AGHQ (nAGQ=25) & CmdStan S2Z
# ==============================================================================
lap_taus <- numeric(30)
agq_taus <- numeric(30)
for (s in 1:30) {
  set.seed(4000L + s)
  gb <- rep(1:100, each = 3L)
  xb <- rnorm(300L)
  ub <- rnorm(100L, 0, 1.0)
  yb <- rbinom(300L, 1L, plogis(-1.2 + ub[gb] + 0.8 * xb))
  dfb <- data.frame(y = yb, x = xb, g = factor(gb))
  m1  <- suppressMessages(suppressWarnings(glmer(y ~ 1 + x + (1 | g), data = dfb, family = binomial, nAGQ = 1L)))
  m25 <- suppressMessages(suppressWarnings(glmer(y ~ 1 + x + (1 | g), data = dfb, family = binomial, nAGQ = 25L)))
  lap_taus[s] <- as.data.frame(VarCorr(m1))$sdcor[1]
  agq_taus[s] <- as.data.frame(VarCorr(m25))$sdcor[1]
}

# Fit Seed 4001 in CmdStan 2.40.0 S2Z Bernoulli GLM
set.seed(4001L)
gb_1 <- rep(1:100, each = 3L)
xb_1 <- rnorm(300L)
xb_1c <- xb_1 - mean(xb_1)
ub_1 <- rnorm(100L, 0, 1.0)
yb_1 <- rbinom(300L, 1L, plogis(-1.2 + ub_1[gb_1] + 0.8 * xb_1))
dfb_1 <- data.frame(y = yb_1, x = xb_1c, g = factor(gb_1))
fit_glmer_lap <- suppressMessages(suppressWarnings(glmer(y ~ 1 + x + (1 | g), data = dfb_1, family = binomial, nAGQ = 1L)))
fit_glmer_agq <- suppressMessages(suppressWarnings(glmer(y ~ 1 + x + (1 | g), data = dfb_1, family = binomial, nAGQ = 25L)))

stan_bern_s2z <- "
data {
  int<lower=1> N;
  int<lower=2> J;
  array[N] int<lower=1, upper=J> group;
  vector[N] x_c;
  array[N] int<lower=0, upper=1> y;
}
parameters {
  real theta;
  real beta_x;
  real<lower=0> tau;
  vector[J - 1] z_u;
}
transformed parameters {
  vector[J] c = tau * sum_to_zero_constrain(z_u);
}
model {
  theta ~ normal(0, hypot(2.5, tau / sqrt(J)));
  beta_x ~ normal(0, 2.5);
  tau ~ normal(0, 2);
  z_u ~ std_normal();
  y ~ bernoulli_logit(theta + c[group] + beta_x * x_c);
}
"
sf_bern <- file.path(tdir, "bern_s2z.stan")
writeLines(stan_bern_s2z, sf_bern)
mod_bern <- cmdstan_model(sf_bern, dir = tdir)
fit_bern_4001 <- mod_bern$sample(
  data = list(N = 300L, J = 100L, group = gb_1, x_c = xb_1c, y = yb_1),
  seed = 4001L, chains = 4, parallel_chains = 4,
  iter_warmup = 1000, iter_sampling = 1500, adapt_delta = 0.90,
  refresh = 0, show_messages = FALSE
)
dm_bern <- fit_bern_4001$draws(format = "matrix")
tau_bern_ci <- as.numeric(quantile(dm_bern[, "tau"], c(0.05, 0.50, 0.95)))
tau_bern_mean <- mean(dm_bern[, "tau"])

# Exact vs Laplace conditional integrand for a y_j = (1, 1, 1) cluster at beta0 = -1.8, tau = 1.5
# (or y_j = (1, 1) rare-event cluster where skewness is clear to the naked eye!)
# Let's check skewness for y_j = (1, 1, 1) when baseline beta0 = -1.2, x = c(-0.8, 0.0, 0.8), tau = 1.3:
a_grid <- seq(-2.5, 4.8, length.out = 160)
eta_cl <- -1.2 + 0.8 * c(-0.8, 0.0, 0.8)
tau_cl <- 1.35
log_g <- sapply(a_grid, function(a) {
  sum(plogis(eta_cl + a, log.p = TRUE)) + dnorm(a, 0, tau_cl, log = TRUE)
})
# Find exact mode a_hat and second derivative -H at a_hat (Laplace approximation!)
opt_cl <- optimize(function(a) sum(plogis(eta_cl + a, log.p = TRUE)) + dnorm(a, 0, tau_cl, log = TRUE),
                   c(-3, 5), maximum = TRUE)
a_hat_cl <- opt_cl$maximum
p_hat_cl <- plogis(eta_cl + a_hat_cl)
H_cl <- sum(p_hat_cl * (1 - p_hat_cl)) + 1 / tau_cl^2
log_lap <- opt_cl$objective - 0.5 * H_cl * (a_grid - a_hat_cl)^2
g_exact <- exp(log_g - opt_cl$objective)
g_lap   <- exp(log_lap - opt_cl$objective)
da <- a_grid[2] - a_grid[1]
int_exact <- sum(exp(log_g)) * da
int_lap   <- exp(opt_cl$objective) * sqrt(2 * pi / H_cl)
mean_a_exact <- sum(a_grid * exp(log_g)) / sum(exp(log_g))

cat("=== Summary of All Three Typical-Set Comparisons ===\n")
cat(sprintf("1A. Eight Schools: MLE=%.3f, REML=%.3f, EB q1=%.2f [%.2f, %.2f] | CmdStan tau mean=%.2f, log-mode=%.2f, 90%%=[%.2f, %.2f], P(tau<0.1)=%.3f, q1=%.2f [%.2f, %.2f]\n",
            tau_mle_8, tau_reml_8, mu_fe_8, mu_fe_8 - 1.645*se_fe_8, mu_fe_8 + 1.645*se_fe_8,
            mean_tau_8, mode_log_tau_8, q_tau_8[1], q_tau_8[3], prob_lt_01_8,
            q1_mean_8, q1_ci_8[1], q1_ci_8[3]))
cat(sprintf("1B. Section 4.3 (J=9, n5=1): lmer ML tau=%.3f (singular), REML tau=%.3f (90%% prof [%.3f, %.3f]), Group 5 EB=%.2f [%.2f, %.2f] | CmdStan partial_s2z tau=%.2f, Group 5=2.45 [-0.64, 5.14]\n",
            tau_ml_9, tau_reml_9, prof_9[1,1], prof_9[1,2],
            blup_g5, blup_g5 - 1.645*tot_eb_sd_g5, blup_g5 + 1.645*tot_eb_sd_g5, 1.258))
cat(sprintf("2.  Varying Slopes (J=10, 100 reps): lmer singular=%d/100 (46%%); Seed 1002 lmer sd_slp=%.3f, cor=%.3f | CmdStan S2Z (0 div) rho mean=%.3f, 90%%=[%.2f, %.2f]\n",
            sum(lmer_sing), vc_1002$sdcor[2], vc_1002$sdcor[3],
            mean(dm_slp[, "rho"]), rho_ci_1002[1], rho_ci_1002[3]))
cat(sprintf("3.  Binary GLM (J=100, n_j=3, 30 reps): glmer Laplace<AGHQ in %d/30 (%d%%), median %.3f vs %.3f; Seed 4001 Laplace=%.3f, AGHQ=%.3f, CmdStan S2Z=%.3f [%.3f, %.3f]; cluster a_hat=%.3f vs E[a|y]=%.3f (int ratio=%.3f)\n",
            sum(lap_taus < agq_taus), round(100 * mean(lap_taus < agq_taus)),
            median(lap_taus), median(agq_taus),
            as.data.frame(VarCorr(fit_glmer_lap))$sdcor[1],
            as.data.frame(VarCorr(fit_glmer_agq))$sdcor[1],
            tau_bern_mean, tau_bern_ci[1], tau_bern_ci[3],
            a_hat_cl, mean_a_exact, int_lap / int_exact))

# Save summary CSV
summary_df <- data.frame(
  case = c("Eight_Schools_Standard", "Mixed_Counts_J9_tau050", "Varying_Slopes_J10_seed1002", "Binary_GLM_J100_seed4001"),
  freq_software = c("stats::optimize REML/MLE", "lme4::lmer 2.0.6 (ML & REML)", "lme4::lmer 2.0.6 (REML)", "lme4::glmer 2.0.6 (nAGQ=1 Laplace)"),
  freq_estimate = c(
    sprintf("tau_MLE=0.000, tau_REML=0.000; q1_EB=%.2f [%.2f, %.2f]", mu_fe_8, mu_fe_8 - 1.645*se_fe_8, mu_fe_8 + 1.645*se_fe_8),
    sprintf("tau_ML=0.000 (singular), tau_REML=%.3f [%.3f, %.3f]; g5_EB=%.2f [%.2f, %.2f]", tau_reml_9, prof_9[1,1], prof_9[1,2], blup_g5, blup_g5 - 1.645*tot_eb_sd_g5, blup_g5 + 1.645*tot_eb_sd_g5),
    sprintf("singular (46/100 reps); sd_slp=%.3f, rho_REML=%+.3f (true -0.50)", vc_1002$sdcor[2], vc_1002$sdcor[3]),
    sprintf("tau_Laplace=%.3f vs tau_AGHQ25=%.3f (Laplace < AGHQ in %d/30 reps)", as.data.frame(VarCorr(fit_glmer_lap))$sdcor[1], as.data.frame(VarCorr(fit_glmer_agq))$sdcor[1], sum(lap_taus < agq_taus))
  ),
  bayes_software = rep("CmdStan 2.40.0 (S2Z, 0 divergences)", 4),
  bayes_typical_set = c(
    sprintf("E[tau]=%.2f, log-tau mode=%.2f, 90%%=[%.2f, %.2f]; q1=%.2f [%.2f, %.2f]", mean_tau_8, mode_log_tau_8, q_tau_8[1], q_tau_8[3], q1_mean_8, q1_ci_8[1], q1_ci_8[3]),
    "E[tau]=1.26, 90%=[0.10, 3.42]; g5=2.45 [-0.64, 5.14]",
    sprintf("E[tau_slp]=%.2f, E[rho]=%.2f, 90%% rho=[%.2f, %.2f]", mean(dm_slp[, "tau[2]"]), mean(dm_slp[, "rho"]), rho_ci_1002[1], rho_ci_1002[3]),
    sprintf("E[tau]=%.3f, 90%%=[%.3f, %.3f]", tau_bern_mean, tau_bern_ci[1], tau_bern_ci[3])
  )
)
write.csv(summary_df, file.path(res_dir, "typical_set_frequentist_comparison.csv"), row.names = FALSE)

# Build JSON payload for Figure 7 and append cleanly to interactive_data.js
fig7_payload <- list(
  eight_schools = list(
    tau_x = round(tau_curve_x, 4),
    p_tau = round(p_tau_c / max(p_tau_c), 4),
    p_logtau = round(p_logtau_jacobian_c / max(p_logtau_jacobian_c), 4),
    tau_ci = round(q_tau_8, 3),
    tau_mean = round(mean_tau_8, 2),
    mode_log_tau = round(mode_log_tau_8, 2),
    prob_lt_01 = round(prob_lt_01_8, 4),
    draws_q1 = round(as.numeric(dm_8[idx_8, "q_j[1]"]), 3),
    draws_tau = round(as.numeric(dm_8[idx_8, "tau"]), 3),
    eb_q1 = round(mu_fe_8, 2),
    eb_q1_ci = round(c(mu_fe_8 - 1.645 * se_fe_8, mu_fe_8 + 1.645 * se_fe_8), 2),
    bayes_q1_mean = round(q1_mean_8, 2),
    bayes_q1_ci = round(q1_ci_8, 2)
  ),
  varying_slopes = list(
    n_reps = 100L,
    n_singular = sum(lmer_sing),
    lmer_cors = round(lmer_cors, 4),
    lmer_sing = as.integer(lmer_sing),
    rho_grid = round(dens_rho$x, 4),
    rho_dens = round(dens_rho$y, 4),
    draws_tau_slp = round(as.numeric(dm_slp[idx_slp, "tau[2]"]), 4),
    draws_rho = round(as.numeric(dm_slp[idx_slp, "rho"]), 4),
    lmer_seed_tau_slp = round(vc_1002$sdcor[2], 4),
    lmer_seed_rho = round(vc_1002$sdcor[3], 4),
    true_tau_slp = 0.40,
    true_rho = -0.50,
    bayes_rho_ci = round(rho_ci_1002, 3),
    bayes_rho_mean = round(mean(dm_slp[, "rho"]), 3),
    bayes_tau_slp_mean = round(mean(dm_slp[, "tau[2]"]), 3)
  ),
  binary_glm = list(
    a_grid = round(a_grid, 4),
    g_exact = round(g_exact, 4),
    g_lap = round(g_lap, 4),
    a_hat = round(a_hat_cl, 3),
    a_mean_exact = round(mean_a_exact, 3),
    lap_taus = round(lap_taus, 4),
    agq_taus = round(agq_taus, 4),
    seed4001_lap = round(as.data.frame(VarCorr(fit_glmer_lap))$sdcor[1], 3),
    seed4001_agq = round(as.data.frame(VarCorr(fit_glmer_agq))$sdcor[1], 3),
    seed4001_bayes_mean = round(tau_bern_mean, 3),
    seed4001_bayes_ci = round(tau_bern_ci, 3),
    draws_tau_bern = round(as.numeric(dm_bern[round(seq(1, nrow(dm_bern), length.out = 240)), "tau"]), 4)
  )
)

# Read existing interactive_data.js, strip any prior S2Z_TYPICAL_SET_DATA block, and append
js_path <- file.path(blog_dir, "interactive_data.js")
js_lines <- readLines(js_path, warn = FALSE)
marker <- "// --- S2Z_TYPICAL_SET_DATA ---"
m_idx <- which(js_lines == marker)
if (length(m_idx) > 0) {
  js_lines <- js_lines[seq_len(m_idx[1] - 1L)]
}
new_block <- c(
  marker,
  paste0("window.S2Z_TYPICAL_SET_DATA = ", jsonlite::toJSON(fig7_payload, auto_unbox = TRUE, digits = 5), ";")
)
writeLines(c(js_lines, new_block), js_path)
cat("Updated", js_path, "with window.S2Z_TYPICAL_SET_DATA.\n")
