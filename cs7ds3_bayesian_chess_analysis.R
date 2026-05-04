############################################################
# CS7DS3 Applied Statistical Modelling - Main Assignment
# Bayesian analysis of Chess World Championship ACPL data
#
# This script follows the "build, compute, critique, repeat"
# workflow using brms (Stan backend) only.
# No frequentist models or p-values are used.
############################################################

##############################
# Part 0 - Setup and loading
##############################

# Reproducibility
set.seed(2026)

# Load required packages
suppressPackageStartupMessages({
  library(brms)
  library(loo)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(bayesplot)
  library(tidybayes)
  library(patchwork)
})

# Optional package used only for scaled axes labels
suppressPackageStartupMessages({
  if (requireNamespace("scales", quietly = TRUE)) {
    library(scales)
  }
})

# brms and loo sampling options
# Force a strict scalar integer to avoid platform-specific cores parsing issues.
options(mc.cores = 1L)
rstan::rstan_options(auto_write = TRUE)

# Paths and directories
data_path <- "chess_analysis.csv"
fig_dir <- "figures"
model_dir <- "models"

if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)
if (!dir.exists(model_dir)) dir.create(model_dir, recursive = TRUE)

# Read data
chess_wide <- read.csv(data_path, stringsAsFactors = FALSE)

# Basic coercions and derived variables in wide format
chess_wide <- chess_wide %>%
  mutate(
    PreDeepBlue = as.logical(PreDeepBlue),
    PostEngine = !PreDeepBlue,
    Era = ifelse(PostEngine, "Post-Engine", "Pre-Engine"),
    Year = as.numeric(Year)
  )

# Center year for stable computation and interpretable intercept
year_center <- mean(chess_wide$Year, na.rm = TRUE)
chess_wide <- chess_wide %>%
  mutate(
    Year_c = Year - year_center,
    log_ACPL = log(Combined.ACPL)
  )

# Build long data so each game contributes two player-level rows.
# This is required for a proper (1 | Player) random effect.
chess_long <- chess_wide %>%
  select(
    Year, Year_c, Game.Number, PreDeepBlue, PostEngine, Era,
    White.Player, White.ACPL, Black.Player, Black.ACPL
  ) %>%
  pivot_longer(
    cols = c(White.Player, Black.Player, White.ACPL, Black.ACPL),
    names_to = c("Color", ".value"),
    names_sep = "\\."
  ) %>%
  rename(Player = Player, ACPL = ACPL) %>%
  mutate(
    Player = factor(Player),
    Color = factor(Color, levels = c("White", "Black")),
    log_ACPL = log(ACPL)
  )

# Explicit Player lookup table and IDs (for reporting convenience)
player_lookup <- tibble(Player = sort(unique(c(chess_wide$White.Player, chess_wide$Black.Player)))) %>%
  mutate(Player_ID = row_number())

chess_long <- chess_long %>%
  left_join(player_lookup, by = "Player")

# Summary statistics
cat("\n===== SUMMARY STATISTICS =====\n")
cat("Rows in wide dataset:", nrow(chess_wide), "\n")
cat("Rows in long dataset:", nrow(chess_long), "\n")
cat("Unique players:", n_distinct(chess_long$Player), "\n")
cat("Year mean (for centering):", round(year_center, 2), "\n\n")

cat("Combined.ACPL summary (wide):\n")
print(summary(chess_wide$Combined.ACPL))
cat("\nlog(Combined.ACPL) summary (wide):\n")
print(summary(chess_wide$log_ACPL))
cat("\nACPL summary (long, player level):\n")
print(summary(chess_long$ACPL))
cat("\nlog(ACPL) summary (long, player level):\n")
print(summary(chess_long$log_ACPL))

#####################################
# Part 1 - Exploratory Data Analysis
#####################################

# Consistent color palette for pre and post engine eras
era_cols <- c("Pre-Engine" = "#1b9e77", "Post-Engine" = "#d95f02")

# 1A. Histogram of raw Combined.ACPL and log-transformed version
p_hist_raw <- ggplot(chess_wide, aes(x = Combined.ACPL)) +
  geom_histogram(bins = 35, fill = "#4c78a8", color = "white", alpha = 0.9) +
  theme_minimal(base_size = 12) +
  labs(
    title = "Distribution of Combined ACPL (Raw Scale)",
    x = "Combined ACPL",
    y = "Count"
  )

p_hist_log <- ggplot(chess_wide, aes(x = log_ACPL)) +
  geom_histogram(bins = 35, fill = "#f58518", color = "white", alpha = 0.9) +
  theme_minimal(base_size = 12) +
  labs(
    title = "Distribution of Combined ACPL (Log Scale)",
    x = "log(Combined ACPL)",
    y = "Count"
  )

p_hist_combo <- p_hist_raw + p_hist_log + plot_layout(ncol = 2)

ggsave(
  filename = file.path(fig_dir, "eda_hist_raw_vs_log.png"),
  plot = p_hist_combo, width = 12, height = 5, dpi = 300
)

# 1B. Scatter of Combined.ACPL vs Year with loess smooth and era coloring
p_scatter_combined <- ggplot(
  chess_wide, aes(x = Year, y = Combined.ACPL, color = Era)
) +
  geom_point(alpha = 0.55, size = 1.6) +
  geom_smooth(method = "loess", se = TRUE, linewidth = 1.0) +
  scale_color_manual(values = era_cols) +
  theme_minimal(base_size = 12) +
  labs(
    title = "Combined ACPL over Time",
    x = "Year",
    y = "Combined ACPL",
    color = "Era"
  )

ggsave(
  filename = file.path(fig_dir, "eda_combined_acpl_vs_year.png"),
  plot = p_scatter_combined, width = 10, height = 6, dpi = 300
)

# 1C. Boxplots for top 15 most frequent players, ordered by median ACPL
top15_players <- chess_long %>%
  count(Player, name = "n_games") %>%
  arrange(desc(n_games)) %>%
  slice_head(n = 15) %>%
  pull(Player)

top15_box_data <- chess_long %>%
  filter(Player %in% top15_players) %>%
  group_by(Player) %>%
  mutate(player_median = median(ACPL, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(Player = reorder(Player, player_median))

p_player_box <- ggplot(top15_box_data, aes(x = Player, y = ACPL)) +
  geom_boxplot(fill = "#72b7b2", outlier.alpha = 0.35) +
  coord_flip() +
  theme_minimal(base_size = 12) +
  labs(
    title = "Player-level ACPL distributions (Top 15 by games played)",
    x = "Player",
    y = "ACPL"
  )

ggsave(
  filename = file.path(fig_dir, "eda_player_box_top15.png"),
  plot = p_player_box, width = 9, height = 8, dpi = 300
)

# 1D. Number of games by player (imbalance motivates partial pooling)
player_game_counts <- chess_long %>%
  count(Player, name = "n_games") %>%
  arrange(desc(n_games))

p_player_counts <- ggplot(
  player_game_counts %>% slice_head(n = 30),
  aes(x = reorder(Player, n_games), y = n_games)
) +
  geom_col(fill = "#4c78a8", alpha = 0.9) +
  coord_flip() +
  theme_minimal(base_size = 12) +
  labs(
    title = "Games per player (top 30)",
    x = "Player",
    y = "Number of games"
  )

ggsave(
  filename = file.path(fig_dir, "eda_games_per_player_top30.png"),
  plot = p_player_counts, width = 9, height = 9, dpi = 300
)

##############################################
# Helpers for conditional fit and model output
##############################################

fit_or_load <- function(file, fit_expr) {
  if (file.exists(file)) {
    cat("Loading cached model:", file, "\n")
    readRDS(file)
  } else {
    cat("Fitting model and saving to:", file, "\n")
    model <- eval(fit_expr)
    saveRDS(model, file)
    model
  }
}

extract_loo_df <- function(comp_obj) {
  out <- as.data.frame(comp_obj)
  out <- out %>%
    mutate(model = rownames(out)) %>%
    select(model, everything())
  rownames(out) <- NULL
  out
}

###############################################
# Part 2 - Model 1: Intercept-only baseline
###############################################

priors_m1 <- c(
  set_prior("normal(0, 10)", class = "Intercept"),
  set_prior("student_t(3, 0, 2.5)", class = "sigma")
)

m1_path <- file.path(model_dir, "m1_intercept_only.rds")
m1 <- fit_or_load(
  m1_path,
  quote(
    brm(
      formula = log_ACPL ~ 1,
      data = chess_wide,
      family = gaussian(),
      prior = priors_m1,
      chains = 4,
      cores = 4,
      iter = 2000,
      warmup = 1000,
      seed = 2026,
      control = list(adapt_delta = 0.95),
      backend = "rstan"
    )
  )
)

cat("\n===== MODEL 1 SUMMARY =====\n")
print(summary(m1))

# Posterior predictive check
p_m1_pp <- pp_check(m1, type = "dens_overlay", ndraws = 100) +
  ggtitle("Model 1 PPC - Density overlay")
ggsave(file.path(fig_dir, "m1_ppc_dens_overlay.png"), p_m1_pp, width = 9, height = 6, dpi = 300)

# LOO for model 1
loo_m1 <- loo(m1)
cat("\n===== MODEL 1 LOO =====\n")
print(loo_m1)

###############################################
# Part 3 - Model 2: Linear regression on Year
###############################################

priors_m2 <- c(
  set_prior("normal(0, 10)", class = "Intercept"),
  set_prior("normal(0, 0.1)", class = "b", coef = "Year_c"),
  set_prior("student_t(3, 0, 2.5)", class = "sigma")
)

m2_path <- file.path(model_dir, "m2_year_linear.rds")
m2 <- fit_or_load(
  m2_path,
  quote(
    brm(
      formula = log_ACPL ~ Year_c,
      data = chess_wide,
      family = gaussian(),
      prior = priors_m2,
      chains = 4,
      cores = 4,
      iter = 2000,
      warmup = 1000,
      seed = 2026,
      control = list(adapt_delta = 0.95),
      backend = "rstan"
    )
  )
)

cat("\n===== MODEL 2 SUMMARY =====\n")
print(summary(m2))

# Posterior for Year coefficient and probability it is negative
draws_m2 <- as_draws_df(m2)
beta_year_m2 <- draws_m2$b_Year_c

cat("\nModel 2 Year_c posterior mean:", mean(beta_year_m2), "\n")
cat("Model 2 Year_c 95% CrI:", quantile(beta_year_m2, c(0.025, 0.975)), "\n")
cat("P(beta_Year_c < 0 | data):", mean(beta_year_m2 < 0), "\n")

# Back-transformed multiplicative change in ACPL per centered year unit
cat("Approx multiplicative effect on ACPL for +1 year:",
    exp(mean(beta_year_m2)), "(posterior mean scale factor)\n")

p_m2_pp <- pp_check(m2, type = "dens_overlay", ndraws = 100) +
  ggtitle("Model 2 PPC - Density overlay")
ggsave(file.path(fig_dir, "m2_ppc_dens_overlay.png"), p_m2_pp, width = 9, height = 6, dpi = 300)

loo_m2 <- loo(m2)
cat("\n===== MODEL 2 LOO =====\n")
print(loo_m2)
cat("\n===== LOO COMPARE: M2 vs M1 =====\n")
print(loo_compare(loo_m2, loo_m1))

# Fitted regression line with 95% credible band
grid_m2 <- tibble(
  Year_c = seq(min(chess_wide$Year_c), max(chess_wide$Year_c), length.out = 200)
) %>%
  mutate(Year = Year_c + year_center)

ep_m2 <- posterior_epred(m2, newdata = grid_m2, re_formula = NA)
grid_m2 <- grid_m2 %>%
  mutate(
    fit = apply(ep_m2, 2, mean),
    lwr = apply(ep_m2, 2, quantile, probs = 0.025),
    upr = apply(ep_m2, 2, quantile, probs = 0.975)
  )

p_m2_fit <- ggplot(chess_wide, aes(x = Year_c, y = log_ACPL)) +
  geom_point(alpha = 0.45, size = 1.4, color = "#4c78a8") +
  geom_ribbon(
    data = grid_m2,
    aes(x = Year_c, ymin = lwr, ymax = upr),
    inherit.aes = FALSE,
    fill = "#4c78a8",
    alpha = 0.2
  ) +
  geom_line(
    data = grid_m2,
    aes(x = Year_c, y = fit),
    inherit.aes = FALSE,
    linewidth = 1.1,
    color = "#1f4e79"
  ) +
  theme_minimal(base_size = 12) +
  labs(
    title = "Model 2 fit: log(Combined ACPL) vs centered year",
    x = "Year_c",
    y = "log(Combined ACPL)"
  )

ggsave(file.path(fig_dir, "m2_fit_line_credible_band.png"), p_m2_fit, width = 10, height = 6, dpi = 300)

# Long-data baseline models for fair LOO comparison with hierarchical models.
# These use the same response and row count as Models 3 and 4.
priors_m1_long <- c(
  set_prior("normal(0, 10)", class = "Intercept"),
  set_prior("student_t(3, 0, 2.5)", class = "sigma")
)

m1_long_path <- file.path(model_dir, "m1_long_intercept_only.rds")
m1_long <- fit_or_load(
  m1_long_path,
  quote(
    brm(
      formula = log_ACPL ~ 1,
      data = chess_long,
      family = gaussian(),
      prior = priors_m1_long,
      chains = 4,
      cores = 4,
      iter = 2000,
      warmup = 1000,
      seed = 2026,
      control = list(adapt_delta = 0.95),
      backend = "rstan"
    )
  )
)
loo_m1_long <- loo(m1_long)

priors_m2_long <- c(
  set_prior("normal(0, 10)", class = "Intercept"),
  set_prior("normal(0, 0.1)", class = "b", coef = "Year_c"),
  set_prior("student_t(3, 0, 2.5)", class = "sigma")
)

m2_long_path <- file.path(model_dir, "m2_long_year_linear.rds")
m2_long <- fit_or_load(
  m2_long_path,
  quote(
    brm(
      formula = log_ACPL ~ Year_c,
      data = chess_long,
      family = gaussian(),
      prior = priors_m2_long,
      chains = 4,
      cores = 4,
      iter = 2000,
      warmup = 1000,
      seed = 2026,
      control = list(adapt_delta = 0.95),
      backend = "rstan"
    )
  )
)
loo_m2_long <- loo(m2_long)

#####################################################################
# Part 4 - Model 3: Hierarchical model with player random intercepts
#####################################################################

priors_m3 <- c(
  set_prior("normal(0, 10)", class = "Intercept"),
  set_prior("normal(0, 0.1)", class = "b", coef = "Year_c"),
  set_prior("student_t(3, 0, 2.5)", class = "sigma"),
  set_prior("student_t(3, 0, 2.5)", class = "sd", group = "Player")
)

m3_path <- file.path(model_dir, "m3_hier_player_intercept.rds")
m3 <- fit_or_load(
  m3_path,
  quote(
    brm(
      formula = log_ACPL ~ Year_c + (1 | Player),
      data = chess_long,
      family = gaussian(),
      prior = priors_m3,
      chains = 4,
      cores = 4,
      iter = 3000,
      warmup = 1500,
      seed = 2026,
      control = list(adapt_delta = 0.97, max_treedepth = 13),
      backend = "rstan"
    )
  )
)

cat("\n===== MODEL 3 SUMMARY =====\n")
print(summary(m3))

# Extract and rank player random intercepts from Model 3
re_m3 <- ranef(m3)$Player[, , "Intercept"]
player_re_m3 <- tibble(
  Player = rownames(re_m3),
  mean = re_m3[, "Estimate"],
  lower = re_m3[, "Q2.5"],
  upper = re_m3[, "Q97.5"]
) %>%
  mutate(
    excludes_zero = ifelse(lower > 0 | upper < 0, "Excludes 0", "Includes 0")
  ) %>%
  arrange(mean) %>%
  mutate(Player_ranked = factor(Player, levels = Player))

p_m3_caterpillar <- ggplot(player_re_m3, aes(x = mean, y = Player_ranked, color = excludes_zero)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray45") +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.2, alpha = 0.85) +
  geom_point(size = 1.7) +
  scale_color_manual(values = c("Excludes 0" = "#d95f02", "Includes 0" = "#4c78a8")) +
  theme_minimal(base_size = 11) +
  labs(
    title = "Model 3 player random intercepts (log ACPL scale)",
    x = "Player deviation from population intercept",
    y = "Player",
    color = "95% CrI"
  )

ggsave(file.path(fig_dir, "m3_player_caterpillar.png"), p_m3_caterpillar, width = 9, height = 10, dpi = 300)

p_m3_pp <- pp_check(m3, type = "dens_overlay", ndraws = 100) +
  ggtitle("Model 3 PPC - Density overlay")
ggsave(file.path(fig_dir, "m3_ppc_dens_overlay.png"), p_m3_pp, width = 9, height = 6, dpi = 300)

loo_m3 <- loo(m3)
cat("\n===== MODEL 3 LOO =====\n")
print(loo_m3)
cat("\n===== LOO COMPARE ON LONG DATA: M3 vs M2_long vs M1_long =====\n")
print(loo_compare(loo_m3, loo_m2_long, loo_m1_long))

###########################################################################
# Part 5 - Model 4: Hierarchical regression with engine era and interaction
###########################################################################

priors_m4 <- c(
  set_prior("normal(0, 10)", class = "Intercept"),
  set_prior("normal(0, 0.1)", class = "b", coef = "Year_c"),
  set_prior("normal(0, 1)", class = "b", coef = "PostEngineTRUE"),
  set_prior("normal(0, 0.1)", class = "b", coef = "Year_c:PostEngineTRUE"),
  set_prior("student_t(3, 0, 2.5)", class = "sigma"),
  set_prior("student_t(3, 0, 2.5)", class = "sd", group = "Player")
)

m4_path <- file.path(model_dir, "m4_hier_engine_interaction.rds")
m4 <- fit_or_load(
  m4_path,
  quote(
    brm(
      formula = log_ACPL ~ Year_c * PostEngine + (1 | Player),
      data = chess_long,
      family = gaussian(),
      prior = priors_m4,
      chains = 4,
      cores = 4,
      iter = 3500,
      warmup = 1500,
      seed = 2026,
      control = list(adapt_delta = 0.98, max_treedepth = 14),
      backend = "rstan"
    )
  )
)

cat("\n===== MODEL 4 SUMMARY =====\n")
print(summary(m4))

# Extract key fixed effects and posterior probabilities
draws_m4 <- as_draws_df(m4)
beta_year_pre <- draws_m4$b_Year_c
beta_engine_shift <- draws_m4$b_PostEngineTRUE
beta_interaction <- draws_m4$`b_Year_c:PostEngineTRUE`

cat("\nModel 4 key posteriors:\n")
cat("Year_c (pre-engine slope) mean:", mean(beta_year_pre), "\n")
cat("Year_c 95% CrI:", quantile(beta_year_pre, c(0.025, 0.975)), "\n\n")

cat("PostEngine level shift mean:", mean(beta_engine_shift), "\n")
cat("PostEngine 95% CrI:", quantile(beta_engine_shift, c(0.025, 0.975)), "\n\n")

cat("Interaction mean:", mean(beta_interaction), "\n")
cat("Interaction 95% CrI:", quantile(beta_interaction, c(0.025, 0.975)), "\n")
cat("P(interaction < 0 | data):", mean(beta_interaction < 0), "\n\n")

# Back-transform interpretation on ACPL scale
cat("Back-transform interpretation:\n")
cat("Pre-engine yearly multiplicative factor:", exp(mean(beta_year_pre)), "\n")
cat("Post-engine level multiplicative factor:", exp(mean(beta_engine_shift)), "\n")
cat("Additional post-engine yearly factor:", exp(mean(beta_interaction)), "\n")

p_m4_pp <- pp_check(m4, type = "dens_overlay", ndraws = 100) +
  ggtitle("Model 4 PPC - Density overlay")
ggsave(file.path(fig_dir, "m4_ppc_dens_overlay.png"), p_m4_pp, width = 9, height = 6, dpi = 300)

loo_m4 <- loo(m4)
cat("\n===== MODEL 4 LOO =====\n")
print(loo_m4)
cat("\n===== LOO COMPARE ON LONG DATA: M4 vs M3 vs M2_long vs M1_long =====\n")
loo_all <- loo_compare(loo_m4, loo_m3, loo_m2_long, loo_m1_long)
print(loo_all)

# Trace plots for four fixed effects
post_array_m4 <- as.array(m4)
trace_params <- c("b_Intercept", "b_Year_c", "b_PostEngineTRUE", "b_Year_c:PostEngineTRUE")

p_trace_m4 <- mcmc_trace(post_array_m4, pars = trace_params)
ggsave(file.path(fig_dir, "m4_trace_fixed_effects.png"), p_trace_m4, width = 11, height = 7, dpi = 300)

# Posterior density overlays for the same parameters
p_dens_m4 <- mcmc_dens_overlay(post_array_m4, pars = trace_params)
ggsave(file.path(fig_dir, "m4_density_fixed_effects.png"), p_dens_m4, width = 11, height = 7, dpi = 300)

# Residuals vs fitted diagnostic
fit_m4 <- fitted(m4, summary = TRUE)[, "Estimate"]
resid_m4 <- residuals(m4, summary = TRUE)[, "Estimate"]
diag_df <- tibble(fitted = fit_m4, residual = resid_m4)

p_resid_fit <- ggplot(diag_df, aes(x = fitted, y = residual)) +
  geom_point(alpha = 0.35, color = "#4c78a8") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  geom_smooth(method = "loess", se = FALSE, color = "#d95f02") +
  theme_minimal(base_size = 12) +
  labs(
    title = "Model 4 residuals vs fitted",
    x = "Fitted values (log ACPL)",
    y = "Residuals"
  )

ggsave(file.path(fig_dir, "m4_residuals_vs_fitted.png"), p_resid_fit, width = 9, height = 6, dpi = 300)

#################################
# Part 6 - Forecasting 2022-2031
#################################

forecast_years <- 2022:2031
new_forecast <- tibble(
  Year = forecast_years,
  Year_c = forecast_years - year_center,
  PostEngine = TRUE
)

# Population-level forecasts (no player-specific random effects)
ep_forecast <- posterior_epred(
  m4, newdata = new_forecast, re_formula = NA
)

# Convert from log(ACPL player-level) to ACPL player-level
forecast_player <- tibble(
  Year = forecast_years,
  fit = apply(ep_forecast, 2, mean),
  lwr95 = apply(ep_forecast, 2, quantile, probs = 0.025),
  upr95 = apply(ep_forecast, 2, quantile, probs = 0.975),
  lwr50 = apply(ep_forecast, 2, quantile, probs = 0.25),
  upr50 = apply(ep_forecast, 2, quantile, probs = 0.75)
) %>%
  mutate(
    fit_acpl = exp(fit),
    lwr95_acpl = exp(lwr95),
    upr95_acpl = exp(upr95),
    lwr50_acpl = exp(lwr50),
    upr50_acpl = exp(upr50)
  )

# Build historical + forecast trend on Combined ACPL scale.
# Combined ACPL is approximately White ACPL + Black ACPL, so we double
# player-level expected ACPL for compatibility with Combined.ACPL plots.
hist_grid <- tibble(
  Year = seq(min(chess_wide$Year), max(chess_wide$Year), by = 1)
) %>%
  mutate(
    Year_c = Year - year_center,
    PostEngine = Year >= 1996
  )

ep_hist <- posterior_epred(m4, newdata = hist_grid, re_formula = NA)
hist_pred <- hist_grid %>%
  mutate(
    fit_log = apply(ep_hist, 2, mean),
    lwr_log = apply(ep_hist, 2, quantile, probs = 0.025),
    upr_log = apply(ep_hist, 2, quantile, probs = 0.975),
    fit_combined = 2 * exp(fit_log),
    lwr_combined = 2 * exp(lwr_log),
    upr_combined = 2 * exp(upr_log)
  )

forecast_combined <- forecast_player %>%
  transmute(
    Year,
    fit_combined = 2 * fit_acpl,
    lwr95_combined = 2 * lwr95_acpl,
    upr95_combined = 2 * upr95_acpl,
    lwr50_combined = 2 * lwr50_acpl,
    upr50_combined = 2 * upr50_acpl
  )

p_forecast <- ggplot() +
  geom_point(
    data = chess_wide,
    aes(x = Year, y = Combined.ACPL, color = Era),
    alpha = 0.5, size = 1.5
  ) +
  geom_ribbon(
    data = hist_pred,
    aes(x = Year, ymin = lwr_combined, ymax = upr_combined),
    fill = "#4c78a8", alpha = 0.18
  ) +
  geom_line(
    data = hist_pred,
    aes(x = Year, y = fit_combined),
    color = "#1f4e79", linewidth = 1.1
  ) +
  geom_rect(
    aes(xmin = 2022, xmax = 2031, ymin = -Inf, ymax = Inf),
    fill = "gray70", alpha = 0.12
  ) +
  geom_ribbon(
    data = forecast_combined,
    aes(x = Year, ymin = lwr95_combined, ymax = upr95_combined),
    fill = "#e45756", alpha = 0.2
  ) +
  geom_ribbon(
    data = forecast_combined,
    aes(x = Year, ymin = lwr50_combined, ymax = upr50_combined),
    fill = "#e45756", alpha = 0.35
  ) +
  geom_line(
    data = forecast_combined,
    aes(x = Year, y = fit_combined),
    color = "#b22222", linewidth = 1.1
  ) +
  scale_color_manual(values = era_cols) +
  theme_minimal(base_size = 12) +
  labs(
    title = "Historical fit and forecast (2022-2031) from Model 4",
    x = "Year",
    y = "Combined ACPL (back-transformed)",
    color = "Era"
  )

ggsave(file.path(fig_dir, "m4_forecast_2022_2031.png"), p_forecast, width = 11, height = 7, dpi = 300)

########################
# Part 7 - Central figure
########################

# Player random intercepts from Model 4 for panel B
re_m4 <- ranef(m4)$Player[, , "Intercept"]
player_re_m4 <- tibble(
  Player = rownames(re_m4),
  mean = re_m4[, "Estimate"],
  lower = re_m4[, "Q2.5"],
  upper = re_m4[, "Q97.5"]
) %>%
  mutate(
    excludes_zero = ifelse(lower > 0 | upper < 0, "Excludes 0", "Includes 0")
  ) %>%
  arrange(mean) %>%
  mutate(Player_ranked = factor(Player, levels = Player))

# Panel A
panel_a <- ggplot() +
  geom_point(
    data = chess_wide,
    aes(x = Year, y = Combined.ACPL, color = Era),
    alpha = 0.45, size = 1.4
  ) +
  geom_ribbon(
    data = hist_pred,
    aes(x = Year, ymin = lwr_combined, ymax = upr_combined),
    fill = "#4c78a8", alpha = 0.18
  ) +
  geom_line(
    data = hist_pred,
    aes(x = Year, y = fit_combined),
    color = "#1f4e79", linewidth = 1.05
  ) +
  geom_rect(
    aes(xmin = 2022, xmax = 2031, ymin = -Inf, ymax = Inf),
    fill = "gray65", alpha = 0.12
  ) +
  geom_ribbon(
    data = forecast_combined,
    aes(x = Year, ymin = lwr95_combined, ymax = upr95_combined),
    fill = "#e45756", alpha = 0.20
  ) +
  geom_ribbon(
    data = forecast_combined,
    aes(x = Year, ymin = lwr50_combined, ymax = upr50_combined),
    fill = "#e45756", alpha = 0.35
  ) +
  geom_line(
    data = forecast_combined,
    aes(x = Year, y = fit_combined),
    color = "#b22222", linewidth = 1.1
  ) +
  scale_color_manual(values = era_cols) +
  theme_minimal(base_size = 12) +
  labs(
    title = "A. Combined ACPL over time with Model 4 fit and forecast",
    x = "Year",
    y = "Combined ACPL",
    color = "Era"
  )

# Panel B
panel_b <- ggplot(player_re_m4, aes(x = mean, y = Player_ranked, color = excludes_zero)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray45") +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.20, alpha = 0.85) +
  geom_point(size = 1.7) +
  scale_color_manual(values = c("Excludes 0" = "#d95f02", "Includes 0" = "#4c78a8")) +
  theme_minimal(base_size = 11) +
  labs(
    title = "B. Player effects from Model 4 (random intercepts)",
    x = "Player effect on log(ACPL)",
    y = "Player",
    color = "95% CrI"
  )

central_figure <- panel_a / panel_b +
  plot_annotation(
    title = "Central Figure: Bayesian trends in world championship chess accuracy"
  )

ggsave(
  file.path(fig_dir, "central_figure_model4.pdf"),
  central_figure,
  width = 10,
  height = 12,
  dpi = 300
)

####################################
# Part 8 - Optional creative models
####################################

# 8A. Gamma GLM alternative on ACPL scale
priors_m5 <- c(
  set_prior("normal(0, 10)", class = "Intercept"),
  set_prior("normal(0, 0.1)", class = "b", coef = "Year_c"),
  set_prior("normal(0, 1)", class = "b", coef = "PostEngineTRUE"),
  set_prior("normal(0, 0.1)", class = "b", coef = "Year_c:PostEngineTRUE"),
  set_prior("student_t(3, 0, 2.5)", class = "shape"),
  set_prior("student_t(3, 0, 2.5)", class = "sd", group = "Player")
)

m5_path <- file.path(model_dir, "m5_gamma_optional.rds")
m5 <- fit_or_load(
  m5_path,
  quote(
    brm(
      formula = ACPL ~ Year_c * PostEngine + (1 | Player),
      data = chess_long,
      family = Gamma(link = "log"),
      prior = priors_m5,
      chains = 4,
      cores = 4,
      iter = 3500,
      warmup = 1500,
      seed = 2026,
      control = list(adapt_delta = 0.98, max_treedepth = 14),
      backend = "rstan"
    )
  )
)

cat("\n===== MODEL 5 (Gamma) SUMMARY =====\n")
print(summary(m5))
loo_m5 <- loo(m5)
cat("\n===== LOO COMPARE: M5 (Gamma) vs M4 (log-normal) =====\n")
print(loo_compare(loo_m5, loo_m4))

# 8B. Random slopes extension, wrapped in tryCatch due to potential instability
priors_m6 <- c(
  set_prior("normal(0, 10)", class = "Intercept"),
  set_prior("normal(0, 0.1)", class = "b", coef = "Year_c"),
  set_prior("normal(0, 1)", class = "b", coef = "PostEngineTRUE"),
  set_prior("normal(0, 0.1)", class = "b", coef = "Year_c:PostEngineTRUE"),
  set_prior("student_t(3, 0, 2.5)", class = "sigma"),
  set_prior("student_t(3, 0, 2.5)", class = "sd", group = "Player")
)

m6_path <- file.path(model_dir, "m6_random_slope_optional.rds")
m6 <- NULL
if (file.exists(m6_path)) {
  m6 <- readRDS(m6_path)
} else {
  m6 <- tryCatch(
    {
      fit <- brm(
        formula = log_ACPL ~ Year_c * PostEngine + (1 + Year_c | Player),
        data = chess_long,
        family = gaussian(),
        prior = priors_m6,
        chains = 4,
        cores = 4,
        iter = 4000,
        warmup = 2000,
        seed = 2026,
        control = list(adapt_delta = 0.99, max_treedepth = 15),
        backend = "rstan"
      )
      saveRDS(fit, m6_path)
      fit
    },
    error = function(e) {
      cat("\nModel 6 failed to fit cleanly. Likely insufficient per-player time variation.\n")
      cat("Error message:\n", conditionMessage(e), "\n")
      NULL
    }
  )
}

if (!is.null(m6)) {
  cat("\n===== MODEL 6 (Random slopes) SUMMARY =====\n")
  print(summary(m6))
  loo_m6 <- loo(m6)
  cat("\n===== LOO COMPARE: M6 vs M4 =====\n")
  print(loo_compare(loo_m6, loo_m4))
}

############################################
# Final reporting tables and ranking outputs
############################################

# Model comparison table for core models on long data
loo_comp_core <- loo_compare(loo_m4, loo_m3, loo_m2_long, loo_m1_long)
loo_table <- extract_loo_df(loo_comp_core)

cat("\n===== FINAL MODEL COMPARISON TABLE (CORE MODELS, LONG DATA) =====\n")
print(loo_table)
write.csv(loo_table, file.path(fig_dir, "model_comparison_core_loo.csv"), row.names = FALSE)

# Wide-data comparison for Models 1 and 2 (Combined ACPL scale)
loo_comp_wide <- loo_compare(loo_m2, loo_m1)
loo_table_wide <- extract_loo_df(loo_comp_wide)
cat("\n===== WIDE-DATA COMPARISON (M2 vs M1) =====\n")
print(loo_table_wide)
write.csv(loo_table_wide, file.path(fig_dir, "model_comparison_wide_m1_m2.csv"), row.names = FALSE)

# Include optional gamma model in long-data table
loo_comp_with_gamma <- loo_compare(loo_m5, loo_m4, loo_m3, loo_m2_long, loo_m1_long)
loo_table_gamma <- extract_loo_df(loo_comp_with_gamma)

cat("\n===== MODEL COMPARISON INCLUDING GAMMA MODEL =====\n")
print(loo_table_gamma)
write.csv(loo_table_gamma, file.path(fig_dir, "model_comparison_with_gamma_loo.csv"), row.names = FALSE)

# Player ranking table from Model 4
player_rankings <- player_re_m4 %>%
  transmute(
    Player,
    posterior_mean = mean,
    ci_lower_95 = lower,
    ci_upper_95 = upper
  ) %>%
  arrange(posterior_mean)

top10_best <- player_rankings %>% slice_head(n = 10)
top10_worst <- player_rankings %>% slice_tail(n = 10)

cat("\n===== TOP 10 PLAYERS (LOWEST RANDOM INTERCEPT, BETTER THAN AVERAGE) =====\n")
print(top10_best)
cat("\n===== BOTTOM 10 PLAYERS (HIGHEST RANDOM INTERCEPT, WORSE THAN AVERAGE) =====\n")
print(top10_worst)

write.csv(top10_best, file.path(fig_dir, "top10_players_model4.csv"), row.names = FALSE)
write.csv(top10_worst, file.path(fig_dir, "bottom10_players_model4.csv"), row.names = FALSE)

# Save full rankings
write.csv(player_rankings, file.path(fig_dir, "all_player_rankings_model4.csv"), row.names = FALSE)

cat("\nAnalysis script completed.\n")

