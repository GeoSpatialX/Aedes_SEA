# ============================================================
# Two bias simulation experiments with TSS
# Exp 1: Case-location bias
# Exp 2: Pseudo-absence sampling bias
# K = 10
# ============================================================

library(terra)
library(sf)
library(dismo)
library(gbm)
library(dplyr)
library(ggplot2)

# ============================================================
# 1. Path settings
# ============================================================

env_path <- "path/to/environmental_variables.tif"
shp_path <- "path/to/study_area.shp"

out_dir <- "path/to/output_directory/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cat("Step 1 done: paths set.\n")

# ============================================================
# 2. Parameter settings
# ============================================================

K <- 100

# positive : PA ≈ 3 : 1
n_positive <- 900
n_presence <- 300
n_case <- 600
n_pa <- 300

n_test_presence <- 450
n_test_absence <- 150

gbm_x <- 2:8
gbm_y <- 1

cat("Step 2 done: simulation parameters set.\n")

# ============================================================
# 3. Read environmental variables and shapefile
# ============================================================

env <- rast(env_path)

names(env) <- c(
  "Temperature_Suitability",
  "Precipitation_of_Driest_Month",
  "Precipitation_of_Wettest_Month",
  "Relative_Humidity",
  "Urban_Fraction",
  "DEM",
  "POP"
)

shp <- vect(st_read(shp_path))

if (!same.crs(env, shp)) {
  shp <- project(shp, crs(env))
  cat("CRS mismatch detected: shp projected to raster CRS.\n")
} else {
  cat("CRS matched.\n")
}

env <- crop(env, shp)
env <- mask(env, shp)

cat("Step 3 done: environmental raster cropped and masked.\n")

# ============================================================
# 4. Generate the true virtual suitability surface
# ============================================================

env_df <- as.data.frame(env, xy = TRUE, na.rm = TRUE)

cat("Number of valid pixels:", nrow(env_df), "\n")

env_values <- env_df[, c(
  "Temperature_Suitability",
  "Precipitation_of_Driest_Month",
  "Precipitation_of_Wettest_Month",
  "Relative_Humidity",
  "Urban_Fraction",
  "DEM",
  "POP"
)]

env_scaled <- scale(env_values)

pca <- prcomp(env_scaled, center = TRUE, scale. = TRUE)

pc_df <- data.frame(
  x = env_df$x,
  y = env_df$y,
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2]
)

suit_raw <- dnorm(pc_df$PC1, mean = 0, sd = 2) *
  dnorm(pc_df$PC2, mean = 0, sd = 2)

env_df$virtual_suitability <- (
  suit_raw - min(suit_raw, na.rm = TRUE)
) / (
  max(suit_raw, na.rm = TRUE) - min(suit_raw, na.rm = TRUE)
)

pc_df$suitability <- env_df$virtual_suitability

virtual_suit <- rast(
  env_df[, c("x", "y", "virtual_suitability")],
  type = "xyz",
  crs = crs(env)
)

writeRaster(
  virtual_suit,
  file.path(out_dir, "virtual_species_suitability.tif"),
  overwrite = TRUE
)

cat("Step 4 done: virtual suitability created.\n")
print(summary(env_df$virtual_suitability))

# ============================================================
# 5. Helper functions
# ============================================================

sample_by_prob <- function(df, n, prob_col) {
  df %>%
    dplyr::sample_n(
      size = n,
      weight = .data[[prob_col]],
      replace = FALSE
    )
}

sample_random <- function(df, n) {
  df %>%
    dplyr::sample_n(
      size = n,
      replace = FALSE
    )
}

make_model_df <- function(pres_df, pa_df) {
  
  pres <- pres_df %>%
    dplyr::mutate(PRESENCE = 1)
  
  pa <- pa_df %>%
    dplyr::mutate(PRESENCE = 0)
  
  dplyr::bind_rows(pres, pa) %>%
    dplyr::select(
      PRESENCE,
      Temperature_Suitability,
      Precipitation_of_Driest_Month,
      Precipitation_of_Wettest_Month,
      Relative_Humidity,
      Urban_Fraction,
      DEM,
      POP
    )
}

calc_tss <- function(obs, pred) {
  
  thresholds <- seq(0, 1, by = 0.001)
  
  res <- data.frame(
    threshold = thresholds,
    sensitivity = NA,
    specificity = NA,
    TSS = NA
  )
  
  for (i in seq_along(thresholds)) {
    
    th <- thresholds[i]
    pred_bin <- ifelse(pred >= th, 1, 0)
    
    TP <- sum(obs == 1 & pred_bin == 1, na.rm = TRUE)
    TN <- sum(obs == 0 & pred_bin == 0, na.rm = TRUE)
    FP <- sum(obs == 0 & pred_bin == 1, na.rm = TRUE)
    FN <- sum(obs == 1 & pred_bin == 0, na.rm = TRUE)
    
    sensitivity <- TP / (TP + FN)
    specificity <- TN / (TN + FP)
    
    res$sensitivity[i] <- sensitivity
    res$specificity[i] <- specificity
    res$TSS[i] <- sensitivity + specificity - 1
  }
  
  res[which.max(res$TSS), ]
}

fit_predict_tss <- function(train_df, test_df) {
  
  model <- tryCatch(
    gbm::gbm(
      formula = PRESENCE ~ .,
      data = train_df,
      distribution = "bernoulli",
      n.trees = 1500,
      interaction.depth = 5,
      shrinkage = 0.02,
      bag.fraction = 0.5,
      train.fraction = 1.0,
      verbose = FALSE
    ),
    error = function(e) {
      cat("Model failed:", conditionMessage(e), "\n")
      return(NULL)
    }
  )
  
  if (is.null(model)) {
    return(data.frame(
      TSS = NA,
      Best_threshold = NA,
      Sensitivity = NA,
      Specificity = NA,
      Best_trees = NA
    ))
  }
  
  preds <- predict(
    model,
    newdata = test_df,
    n.trees = 1500,
    type = "response"
  )
  
  tss <- calc_tss(
    obs = test_df$PRESENCE,
    pred = preds
  )
  
  data.frame(
    TSS = tss$TSS,
    Best_threshold = tss$threshold,
    Sensitivity = tss$sensitivity,
    Specificity = tss$specificity,
    Best_trees = 1500
  )
}

cat("Step 5 done: helper functions created.\n")

# ============================================================
# 6. Simulation data pool
# ============================================================

sim_pool <- env_df %>%
  dplyr::filter(!is.na(virtual_suitability)) %>%
  dplyr::mutate(
    presence_weight = virtual_suitability + 1e-6,
    case_weight = virtual_suitability^2 + 1e-6,
    absence_weight = (1 - virtual_suitability)^2 + 1e-6,
    temp_absence_weight = (1 - Temperature_Suitability)^2 + 1e-6
  )

cat("Step 6 done: simulation pool created.\n")
print(summary(sim_pool[, c(
  "presence_weight",
  "case_weight",
  "absence_weight",
  "temp_absence_weight"
)]))

# ============================================================
# 7. Preliminary check of sampling validity
# ============================================================

set.seed(999)

check_presence <- sample_by_prob(sim_pool, n_presence, "presence_weight")
check_case <- sample_by_prob(sim_pool, n_case, "case_weight")
check_random_pa <- sample_random(sim_pool, n_pa)
check_temp_pa <- sample_by_prob(sim_pool, n_pa, "temp_absence_weight")

cat("Step 7 check: mean virtual suitability by sample type\n")
cat("Presence:", mean(check_presence$virtual_suitability), "\n")
cat("Case-like:", mean(check_case$virtual_suitability), "\n")
cat("Random PA:", mean(check_random_pa$virtual_suitability), "\n")
cat("Temp-weighted PA:", mean(check_temp_pa$virtual_suitability), "\n")

# ============================================================
# 8. Experiment 1: Case-location bias
# Fix PA as random PA
# Keep the total number of positive samples constant at 900
# No case: 900 presence + 300 PA
# With case: 300 presence + 600 case + 300 PA
# ============================================================

results_case <- data.frame()

for (k in 1:K) {
  
  cat("\n==============================\n")
  cat("Experiment 1: case-location bias | Simulation", k, "of", K, "\n")
  cat("==============================\n")
  
  set.seed(1000 + k)
  
  true_presence_no_case <- sample_by_prob(
    sim_pool,
    n_positive,
    "presence_weight"
  )
  
  true_presence <- sample_by_prob(
    sim_pool,
    n_presence,
    "presence_weight"
  )
  
  case_like <- sample_by_prob(
    sim_pool,
    n_case,
    "case_weight"
  )
  
  random_pa <- sample_random(
    sim_pool,
    n_pa
  )
  
  test_presence <- sample_by_prob(
    sim_pool,
    n_test_presence,
    "presence_weight"
  )
  
  test_absence <- sample_by_prob(
    sim_pool,
    n_test_absence,
    "absence_weight"
  )
  
  test_df <- make_model_df(test_presence, test_absence)
  
  train_no_case <- make_model_df(
    pres_df = true_presence_no_case,
    pa_df = random_pa
  )
  
  train_with_case <- make_model_df(
    pres_df = dplyr::bind_rows(true_presence, case_like),
    pa_df = random_pa
  )
  
  cat("Training data check:\n")
  print(table(train_no_case$PRESENCE))
  print(table(train_with_case$PRESENCE))
  
  cat("Mean virtual suitability:\n")
  cat("no-case presence =", mean(true_presence_no_case$virtual_suitability), "\n")
  cat("presence =", mean(true_presence$virtual_suitability), "\n")
  cat("case-like =", mean(case_like$virtual_suitability), "\n")
  cat("random PA =", mean(random_pa$virtual_suitability), "\n")
  cat("test presence =", mean(test_presence$virtual_suitability), "\n")
  cat("test absence =", mean(test_absence$virtual_suitability), "\n")
  
  res_no_case <- fit_predict_tss(train_no_case, test_df) %>%
    dplyr::mutate(
      Experiment = "Case-location bias",
      Simulation = k,
      Model = "No case",
      Comparison = "900 presence + 300 random PA"
    )
  
  res_with_case <- fit_predict_tss(train_with_case, test_df) %>%
    dplyr::mutate(
      Experiment = "Case-location bias",
      Simulation = k,
      Model = "With case",
      Comparison = "300 presence + 600 case + 300 random PA"
    )
  
  results_case <- dplyr::bind_rows(
    results_case,
    res_no_case,
    res_with_case
  )
}

# ============================================================
# 9. Experiment 2: Pseudo-absence bias
# Fix positive samples as 300 presence points + 600 case-like points
# Compare random PA with temperature-weighted PA
# ============================================================

results_pa <- data.frame()

for (k in 1:K) {
  
  cat("\n==============================\n")
  cat("Experiment 2: pseudo-absence bias | Simulation", k, "of", K, "\n")
  cat("==============================\n")
  
  set.seed(2000 + k)
  
  true_presence <- sample_by_prob(
    sim_pool,
    n_presence,
    "presence_weight"
  )
  
  case_like <- sample_by_prob(
    sim_pool,
    n_case,
    "case_weight"
  )
  
  presence_with_case <- dplyr::bind_rows(
    true_presence,
    case_like
  )
  
  random_pa <- sample_random(
    sim_pool,
    n_pa
  )
  
  temp_weighted_pa <- sample_by_prob(
    sim_pool,
    n_pa,
    "temp_absence_weight"
  )
  
  test_presence <- sample_by_prob(
    sim_pool,
    n_test_presence,
    "presence_weight"
  )
  
  test_absence <- sample_by_prob(
    sim_pool,
    n_test_absence,
    "absence_weight"
  )
  
  test_df <- make_model_df(test_presence, test_absence)
  
  train_random_pa <- make_model_df(
    pres_df = presence_with_case,
    pa_df = random_pa
  )
  
  train_temp_pa <- make_model_df(
    pres_df = presence_with_case,
    pa_df = temp_weighted_pa
  )
  
  cat("Training data check:\n")
  print(table(train_random_pa$PRESENCE))
  print(table(train_temp_pa$PRESENCE))
  
  cat("Mean virtual suitability:\n")
  cat("presence =", mean(true_presence$virtual_suitability), "\n")
  cat("case-like =", mean(case_like$virtual_suitability), "\n")
  cat("random PA =", mean(random_pa$virtual_suitability), "\n")
  cat("temp-weighted PA =", mean(temp_weighted_pa$virtual_suitability), "\n")
  cat("test presence =", mean(test_presence$virtual_suitability), "\n")
  cat("test absence =", mean(test_absence$virtual_suitability), "\n")
  
  res_random_pa <- fit_predict_tss(train_random_pa, test_df) %>%
    dplyr::mutate(
      Experiment = "Pseudo-absence bias",
      Simulation = k,
      Model = "Random PA",
      Comparison = "300 presence + 600 case + 300 random PA"
    )
  
  res_temp_pa <- fit_predict_tss(train_temp_pa, test_df) %>%
    dplyr::mutate(
      Experiment = "Pseudo-absence bias",
      Simulation = k,
      Model = "Temperature-weighted PA",
      Comparison = "300 presence + 600 case + 300 temperature-weighted PA"
    )
  
  results_pa <- dplyr::bind_rows(
    results_pa,
    res_random_pa,
    res_temp_pa
  )
}

# ============================================================
# 10. Combine and save results
# ============================================================

all_results <- dplyr::bind_rows(
  results_case,
  results_pa
)

write.csv(
  all_results,
  file.path(out_dir, "two_bias_simulation_TSS_results.csv"),
  row.names = FALSE
)

summary_table <- all_results %>%
  dplyr::group_by(Experiment, Model) %>%
  dplyr::summarise(
    Mean_TSS = mean(TSS, na.rm = TRUE),
    SD_TSS = sd(TSS, na.rm = TRUE),
    Median_TSS = median(TSS, na.rm = TRUE),
    Mean_threshold = mean(Best_threshold, na.rm = TRUE),
    Mean_sensitivity = mean(Sensitivity, na.rm = TRUE),
    Mean_specificity = mean(Specificity, na.rm = TRUE),
    Mean_best_trees = mean(Best_trees, na.rm = TRUE),
    N_success = sum(!is.na(TSS)),
    .groups = "drop"
  )

print(summary_table)

write.csv(
  summary_table,
  file.path(out_dir, "two_bias_simulation_TSS_summary.csv"),
  row.names = FALSE
)

# ============================================================
# 11. Create plots
# ============================================================

p_box <- ggplot(
  all_results %>% dplyr::filter(!is.na(TSS)),
  aes(x = Model, y = TSS, fill = Model)
) +
  geom_boxplot(width = 0.55, alpha = 0.75, outlier.shape = NA) +
  geom_jitter(width = 0.10, size = 1.4, alpha = 0.55) +
  facet_wrap(~Experiment, scales = "free_x") +
  theme_classic() +
  labs(
    x = NULL,
    y = "TSS",
    title = "Bias simulation experiments with TSS"
  ) +
  theme(
    legend.position = "none",
    strip.text = element_text(size = 20, face = "bold"),
    axis.text.x = element_text(size = 20, angle = 20, hjust = 1)
  )

ggsave(
  file.path(out_dir, "two_bias_simulation_TSS_boxplot.png"),
  p_box,
  width = 9,
  height = 4.5,
  dpi = 300
)

p_density <- ggplot(
  all_results %>% dplyr::filter(!is.na(TSS)),
  aes(x = TSS, color = Model)
) +
  geom_density(linewidth = 1) +
  facet_wrap(~Experiment, scales = "free_y") +
  theme_classic() +
  labs(
    x = "TSS",
    y = "Density",
    title = "TSS density across two bias simulation experiments",
    color = "Model"
  ) +
  theme(
    strip.text = element_text(size = 11, face = "bold")
  )

ggsave(
  file.path(out_dir, "two_bias_simulation_TSS_density.png"),
  p_density,
  width = 9,
  height = 4.5,
  dpi = 300
)

cat("\nFinished two bias simulation experiments.\n")

# ============================================================
# 10. Combine and save results
# ============================================================

all_results <- dplyr::bind_rows(
  results_case,
  results_pa
)

write.csv(
  all_results,
  file.path(out_dir, "two_bias_simulation_TSS_results.csv"),
  row.names = FALSE
)

summary_table <- all_results %>%
  dplyr::group_by(Experiment, Model) %>%
  dplyr::summarise(
    Mean_TSS = mean(TSS, na.rm = TRUE),
    SD_TSS = sd(TSS, na.rm = TRUE),
    Median_TSS = median(TSS, na.rm = TRUE),
    Mean_threshold = mean(Best_threshold, na.rm = TRUE),
    Mean_sensitivity = mean(Sensitivity, na.rm = TRUE),
    Mean_specificity = mean(Specificity, na.rm = TRUE),
    Mean_best_trees = mean(Best_trees, na.rm = TRUE),
    N_success = sum(!is.na(TSS)),
    .groups = "drop"
  )

print(summary_table)

write.csv(
  summary_table,
  file.path(out_dir, "two_bias_simulation_TSS_summary.csv"),
  row.names = FALSE
)

cat("Step 10 done: results saved.\n")

# ============================================================
# 11. Create plots
# ============================================================

p_box <- ggplot(
  all_results %>% dplyr::filter(!is.na(TSS)),
  aes(x = Model, y = TSS, fill = Model)
) +
  geom_boxplot(width = 0.55, alpha = 0.75, outlier.shape = NA) +
  geom_jitter(width = 0.10, size = 1.4, alpha = 0.55) +
  facet_wrap(~Experiment, scales = "free_x") +
  theme_classic() +
  labs(
    x = NULL,
    y = "TSS",
    title = "Bias simulation experiments with TSS"
  ) +
  theme(
    legend.position = "none",
    strip.text = element_text(size = 11, face = "bold"),
    axis.text.x = element_text(angle = 20, hjust = 1)
  )

p_box

ggsave(
  file.path(out_dir, "two_bias_simulation_TSS_boxplot.png"),
  p_box,
  width = 9,
  height = 4.5,
  dpi = 300
)

p_density <- ggplot(
  all_results %>% dplyr::filter(!is.na(TSS)),
  aes(x = TSS, color = Model)
) +
  geom_density(linewidth = 1) +
  facet_wrap(~Experiment, scales = "free_y") +
  theme_classic() +
  labs(
    x = "TSS",
    y = "Density",
    title = "TSS density across two bias simulation experiments",
    color = "Model"
  ) +
  theme(
    strip.text = element_text(size = 11, face = "bold")
  )

p_density

ggsave(
  file.path(out_dir, "two_bias_simulation_TSS_density.png"),
  p_density,
  width = 9,
  height = 4.5,
  dpi = 300
)

cat("\nFinished two bias simulation experiments.\n")

# ============================================================
# Framework figure for virtual bias simulation experiments
# ============================================================

library(terra)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(gridExtra)
library(grid)
library(cowplot)

# =========================
# 1. Paths and data
# =========================

out_dir <- "path/to/output_directory/"

all_results <- read.csv(
  file.path(out_dir, "two_bias_simulation_TSS_results.csv")
)

summary_table <- read.csv(
  file.path(out_dir, "two_bias_simulation_TSS_summary.csv")
)

virtual_suit <- rast(
  file.path(out_dir, "virtual_species_suitability.tif")
)

# Reload env if it is not available in the current environment
env <- rast("path/to/environmental_variables.tif")

names(env) <- c(
  "Temperature_Suitability",
  "Precipitation_of_Driest_Month",
  "Precipitation_of_Wettest_Month",
  "Relative_Humidity",
  "Urban_Fraction",
  "DEM",
  "POP"
)

# =========================
# 2. Panel 1: Environmental variables
# =========================

env_plot <- aggregate(env, fact = 8)

env_long <- as.data.frame(env_plot, xy = TRUE, na.rm = TRUE) %>%
  tidyr::pivot_longer(
    cols = -c(x, y),
    names_to = "Variable",
    values_to = "Value"
  )

p_env <- ggplot(env_long, aes(x = x, y = y, fill = Value)) +
  geom_tile() +
  facet_wrap(~Variable, ncol = 4) +
  coord_equal() +
  scale_fill_gradientn(
    colours = hcl.colors(100, "Spectral", rev = TRUE)
  ) +
  theme_void() +
  theme(
    strip.text = element_text(size = 7, face = "bold"),
    legend.position = "right",
    plot.title = element_text(size = 13, face = "bold")
  ) +
  labs(
    title = "1. Environmental variables",
    fill = NULL
  )

# =========================
# 3. Panel 2: Virtual suitability surface
# =========================

virtual_plot <- aggregate(virtual_suit, fact = 8)

virtual_df <- as.data.frame(
  virtual_plot,
  xy = TRUE,
  na.rm = TRUE
)

names(virtual_df)[3] <- "Suitability"

p_truth <- ggplot(virtual_df, aes(x = x, y = y, fill = Suitability)) +
  geom_tile() +
  coord_equal() +
  scale_fill_gradientn(
    colours = c("grey85", "yellow", "orange", "red"),
    limits = c(0, 1)
  ) +
  theme_void() +
  theme(
    plot.title = element_text(size = 13, face = "bold"),
    legend.position = "right"
  ) +
  labs(
    title = "2. Virtual species suitability",
    fill = "Suitability"
  )

# =========================
# 4. Reconstruct sim_pool
# =========================

env_df <- as.data.frame(env, xy = TRUE, na.rm = TRUE)

env_values <- env_df[, c(
  "Temperature_Suitability",
  "Precipitation_of_Driest_Month",
  "Precipitation_of_Wettest_Month",
  "Relative_Humidity",
  "Urban_Fraction",
  "DEM",
  "POP"
)]

env_scaled <- scale(env_values)

pca <- prcomp(env_scaled, center = TRUE, scale. = TRUE)

pc1 <- pca$x[, 1]
pc2 <- pca$x[, 2]

suit_raw <- dnorm(pc1, mean = 0, sd = 2) *
  dnorm(pc2, mean = 0, sd = 2)

env_df$virtual_suitability <- (
  suit_raw - min(suit_raw, na.rm = TRUE)
) / (
  max(suit_raw, na.rm = TRUE) - min(suit_raw, na.rm = TRUE)
)

sim_pool <- env_df %>%
  dplyr::filter(!is.na(virtual_suitability)) %>%
  dplyr::mutate(
    presence_weight = virtual_suitability + 1e-6,
    case_weight = virtual_suitability^2 + 1e-6,
    absence_weight = (1 - virtual_suitability)^2 + 1e-6,
    temp_absence_weight = (1 - Temperature_Suitability)^2 + 1e-6
  )

sample_by_prob <- function(df, n, prob_col) {
  df %>%
    dplyr::sample_n(
      size = n,
      weight = .data[[prob_col]],
      replace = FALSE
    )
}

sample_random <- function(df, n) {
  df %>%
    dplyr::sample_n(
      size = n,
      replace = FALSE
    )
}

# =========================
# 5. Panel 3: Sample simulation
# =========================

set.seed(123)

plot_presence <- sample_by_prob(sim_pool, 150, "presence_weight") %>%
  dplyr::mutate(Type = "Presence")

plot_case <- sample_by_prob(sim_pool, 150, "case_weight") %>%
  dplyr::mutate(Type = "Case-like")

plot_random_pa <- sample_random(sim_pool, 150) %>%
  dplyr::mutate(Type = "Random PA")

plot_temp_pa <- sample_by_prob(sim_pool, 150, "temp_absence_weight") %>%
  dplyr::mutate(Type = "Temp-weighted PA")

make_point_plot <- function(df, title){
  
  ggplot(df, aes(x = x, y = y, color = Type, shape = Type)) +
    geom_point(size = 0.7, alpha = 0.75) +
    coord_equal() +
    scale_color_manual(values = c(
      "Presence" = "#D73027",
      "Case-like" = "#FC8D59",
      "Random PA" = "#4575B4",
      "Temp-weighted PA" = "#1A9850"
    )) +
    scale_shape_manual(values = c(
      "Presence" = 16,
      "Case-like" = 17,
      "Random PA" = 1,
      "Temp-weighted PA" = 0
    )) +
    theme_void() +
    theme(
      legend.position = "none",
      plot.title = element_text(size = 9, face = "bold")
    ) +
    labs(title = title)
}

p_no_case <- make_point_plot(
  dplyr::bind_rows(plot_presence, plot_random_pa),
  "No case"
)

p_with_case <- make_point_plot(
  dplyr::bind_rows(plot_presence, plot_case, plot_random_pa),
  "With case"
)

p_random_pa <- make_point_plot(
  dplyr::bind_rows(plot_presence, plot_case, plot_random_pa),
  "Random PA"
)

p_temp_pa <- make_point_plot(
  dplyr::bind_rows(plot_presence, plot_case, plot_temp_pa),
  "Temperature-weighted PA"
)

p_sample <- (p_no_case | p_with_case) / 
  (p_random_pa | p_temp_pa)

# legend
legend_df <- dplyr::bind_rows(
  plot_presence[1, ],
  plot_case[1, ],
  plot_random_pa[1, ],
  plot_temp_pa[1, ]
)

p_legend <- ggplot(legend_df, aes(x = x, y = y, color = Type, shape = Type)) +
  geom_point(size = 3) +
  scale_color_manual(values = c(
    "Presence" = "#D73027",
    "Case-like" = "#FC8D59",
    "Random PA" = "#4575B4",
    "Temp-weighted PA" = "#1A9850"
  )) +
  scale_shape_manual(values = c(
    "Presence" = 16,
    "Case-like" = 17,
    "Random PA" = 1,
    "Temp-weighted PA" = 0
  )) +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.title = element_blank()
  )

legend_grob <- cowplot::get_legend(p_legend)

p_sample_full <- p_sample / patchwork::wrap_elements(legend_grob) +
  plot_layout(heights = c(1, 0.12)) +
  plot_annotation(
    title = "3. Sample simulation",
    theme = theme(
      plot.title = element_text(size = 13, face = "bold")
    )
  )

# =========================
# 6. Panel 4: Model workflow
# =========================

workflow_df <- data.frame(
  x = c(1, 1, 1, 1),
  y = c(4, 3, 2, 1),
  label = c(
    "Extract predictor values",
    "Fit BRT model",
    "Predict independent test set",
    "Calculate TSS"
  )
)

arrow_df <- data.frame(
  x = 1,
  xend = 1,
  y = c(3.75, 2.75, 1.75),
  yend = c(3.25, 2.25, 1.25)
)

p_workflow <- ggplot(workflow_df, aes(x = x, y = y)) +
  geom_label(
    aes(label = label),
    size = 4,
    label.size = 0.35,
    fill = "grey95"
  ) +
  geom_segment(
    data = arrow_df,
    aes(x = x, xend = xend, y = y, yend = yend),
    arrow = arrow(length = unit(0.18, "cm")),
    inherit.aes = FALSE
  ) +
  xlim(0.4, 1.6) +
  ylim(0.6, 4.4) +
  theme_void() +
  labs(title = "4. Model fit and validation") +
  theme(
    plot.title = element_text(size = 13, face = "bold")
  )

# =========================
# 5. Panel 3: Sample simulation
# =========================

set.seed(123)

plot_presence <- sample_by_prob(sim_pool, 150, "presence_weight") %>%
  dplyr::mutate(Type = "Presence")

plot_case <- sample_by_prob(sim_pool, 150, "case_weight") %>%
  dplyr::mutate(Type = "Case-like")

plot_random_pa <- sample_random(sim_pool, 150) %>%
  dplyr::mutate(Type = "Random PA")

plot_temp_pa <- sample_by_prob(sim_pool, 150, "temp_absence_weight") %>%
  dplyr::mutate(Type = "Temp-weighted PA")

make_point_plot <- function(df, title){
  
  ggplot(df, aes(x = x, y = y, color = Type, shape = Type)) +
    geom_point(size = 0.7, alpha = 0.75) +
    coord_equal() +
    scale_color_manual(values = c(
      "Presence" = "#D73027",
      "Case-like" = "#FC8D59",
      "Random PA" = "#4575B4",
      "Temp-weighted PA" = "#1A9850"
    )) +
    scale_shape_manual(values = c(
      "Presence" = 16,
      "Case-like" = 17,
      "Random PA" = 1,
      "Temp-weighted PA" = 0
    )) +
    theme_void() +
    theme(
      legend.position = "none",
      plot.title = element_text(size = 9, face = "bold")
    ) +
    labs(title = title)
}

p_no_case <- make_point_plot(
  dplyr::bind_rows(plot_presence),
  "No case"
)

p_with_case <- make_point_plot(
  dplyr::bind_rows(plot_presence, plot_case),
  "With case"
)

p_random_pa <- make_point_plot(
  dplyr::bind_rows(plot_presence, plot_case, plot_random_pa),
  "Random PA"
)

p_temp_pa <- make_point_plot(
  dplyr::bind_rows(plot_presence, plot_case, plot_temp_pa),
  "Temperature-weighted PA"
)

# Arrange the 2 x 2 panel with cowplot to avoid patchwork wrap_dims errors
p_sample_grid <- cowplot::plot_grid(
  p_no_case,
  p_with_case,
  p_random_pa,
  p_temp_pa,
  ncol = 2,
  align = "hv"
)

# legend
legend_df <- dplyr::bind_rows(
  plot_presence[1, ],
  plot_case[1, ],
  plot_random_pa[1, ],
  plot_temp_pa[1, ]
)

p_legend <- ggplot(
  legend_df,
  aes(x = x, y = y, color = Type, shape = Type)
) +
  geom_point(size = 3) +
  scale_color_manual(values = c(
    "Presence" = "#D73027",
    "Case-like" = "#FC8D59",
    "Random PA" = "#4575B4",
    "Temp-weighted PA" = "#1A9850"
  )) +
  scale_shape_manual(values = c(
    "Presence" = 16,
    "Case-like" = 17,
    "Random PA" = 1,
    "Temp-weighted PA" = 0
  )) +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.title = element_blank()
  )

legend_grob <- cowplot::get_legend(p_legend)

p_sample_full <- cowplot::plot_grid(
  ggdraw() + draw_label(
    "3. Sample simulation",
    fontface = "bold",
    size = 13,
    x = 0,
    hjust = 0
  ),
  p_sample_grid,
  legend_grob,
  ncol = 1,
  rel_heights = c(0.08, 1, 0.12)
)

# =========================
# 6. Panel 4: Model workflow
# =========================

workflow_df <- data.frame(
  x = c(1, 1, 1, 1),
  y = c(4, 3, 2, 1),
  label = c(
    "Extract predictor values",
    "Fit BRT model",
    "Predict independent test set",
    "Calculate TSS"
  )
)

arrow_df <- data.frame(
  x = 1,
  xend = 1,
  y = c(3.75, 2.75, 1.75),
  yend = c(3.25, 2.25, 1.25)
)

p_workflow <- ggplot(workflow_df, aes(x = x, y = y)) +
  geom_label(
    aes(label = label),
    size = 4,
    label.size = 0.35,
    fill = "grey95"
  ) +
  geom_segment(
    data = arrow_df,
    aes(x = x, xend = xend, y = y, yend = yend),
    arrow = arrow(length = unit(0.18, "cm")),
    inherit.aes = FALSE
  ) +
  xlim(0.4, 1.6) +
  ylim(0.6, 4.4) +
  theme_void() +
  labs(title = "4. Model fit and validation") +
  theme(
    plot.title = element_text(size = 13, face = "bold")
  )

# =========================
# 9. Combine all panels with cowplot to avoid patchwork errors
# =========================

left_panel <- cowplot::plot_grid(
  p_env,
  p_truth,
  ncol = 1,
  rel_heights = c(1.2, 0.9)
)

right_panel <- cowplot::plot_grid(
  p_sample_full,
  p_workflow,
  ncol = 1,
  rel_heights = c(1.3, 0.8)
)

top_panel <- cowplot::plot_grid(
  left_panel,
  right_panel,
  ncol = 2,
  rel_widths = c(1.1, 1)
)

bottom_panel <- cowplot::plot_grid(
  p_tss,
  p_table,
  ncol = 2,
  rel_widths = c(1.1, 1)
)

final_fig <- cowplot::plot_grid(
  ggdraw() + draw_label(
    "Virtual species bias simulation experiment",
    fontface = "bold",
    size = 16,
    x = 0.02,
    hjust = 0
  ),
  top_panel,
  bottom_panel,
  ncol = 1,
  rel_heights = c(0.06, 1.4, 0.9)
)

# =========================
# 10. Save outputs
# =========================

ggsave(
  file.path(out_dir, "virtual_bias_simulation_framework.png"),
  final_fig,
  width = 14,
  height = 10,
  dpi = 300
)

ggsave(
  file.path(out_dir, "virtual_bias_simulation_framework.pdf"),
  final_fig,
  width = 14,
  height = 10
)




# ============================================================
# Two bias simulation experiments with TSS
# Exp 1: Case-location bias
# Exp 2: Pseudo-absence sampling bias
#        Random PA vs Buffer random PA vs Temperature-weighted PA
# K = 10
# ============================================================

library(terra)
library(sf)
library(dismo)
library(gbm)
library(dplyr)
library(ggplot2)

# ============================================================
# 1. Path settings
# ============================================================

env_path <- "path/to/environmental_variables.tif"
shp_path <- "path/to/study_area.shp"

out_dir <- "path/to/output_directory/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 2. Parameter settings
# ============================================================

K <- 10

n_positive <- 900
n_presence <- 300
n_case <- 600
n_pa <- 300

n_test_presence <- 450
n_test_absence <- 150

buffer_km <- 10

# ============================================================
# 3. Read environmental variables and shapefile
# ============================================================

env <- rast(env_path)

names(env) <- c(
  "Temperature_Suitability",
  "Precipitation_of_Driest_Month",
  "Precipitation_of_Wettest_Month",
  "Relative_Humidity",
  "Urban_Fraction",
  "DEM",
  "POP"
)

shp <- vect(st_read(shp_path))

if (!same.crs(env, shp)) {
  shp <- project(shp, crs(env))
}

env <- crop(env, shp)
env <- mask(env, shp)

# ============================================================
# 4. Generate the true virtual suitability surface
# ============================================================

env_df <- as.data.frame(env, xy = TRUE, na.rm = TRUE)

env_values <- env_df[, c(
  "Temperature_Suitability",
  "Precipitation_of_Driest_Month",
  "Precipitation_of_Wettest_Month",
  "Relative_Humidity",
  "Urban_Fraction",
  "DEM",
  "POP"
)]

env_scaled <- scale(env_values)

pca <- prcomp(env_scaled, center = TRUE, scale. = TRUE)

pc_df <- data.frame(
  x = env_df$x,
  y = env_df$y,
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2]
)

suit_raw <- dnorm(pc_df$PC1, mean = 0, sd = 2) *
  dnorm(pc_df$PC2, mean = 0, sd = 2)

env_df$virtual_suitability <- (
  suit_raw - min(suit_raw, na.rm = TRUE)
) / (
  max(suit_raw, na.rm = TRUE) - min(suit_raw, na.rm = TRUE)
)

virtual_suit <- rast(
  env_df[, c("x", "y", "virtual_suitability")],
  type = "xyz",
  crs = crs(env)
)

writeRaster(
  virtual_suit,
  file.path(out_dir, "virtual_species_suitability.tif"),
  overwrite = TRUE
)

# ============================================================
# 5. Helper functions
# ============================================================

sample_by_prob <- function(df, n, prob_col) {
  df %>%
    dplyr::sample_n(
      size = n,
      weight = .data[[prob_col]],
      replace = FALSE
    )
}

sample_random <- function(df, n) {
  df %>%
    dplyr::sample_n(
      size = n,
      replace = FALSE
    )
}

sample_buffer_random_pa <- function(pool_df, pres_df, n, buffer_km = 10) {
  
  pres_sf <- st_as_sf(
    pres_df,
    coords = c("x", "y"),
    crs = crs(env)
  )
  
  pool_sf <- st_as_sf(
    pool_df,
    coords = c("x", "y"),
    crs = crs(env)
  )
  
  pres_buffer <- pres_sf %>%
    st_transform(3857) %>%
    st_buffer(dist = buffer_km * 1000) %>%
    st_union()
  
  pool_proj <- st_transform(pool_sf, 3857)
  
  outside_buffer <- lengths(st_intersects(pool_proj, pres_buffer)) == 0
  
  candidate_df <- pool_df[outside_buffer, ]
  
  if (nrow(candidate_df) < n) {
    stop("Not enough candidate PA points outside buffer. Reduce buffer_km.")
  }
  
  candidate_df %>%
    dplyr::sample_n(size = n, replace = FALSE)
}

make_model_df <- function(pres_df, pa_df) {
  
  pres <- pres_df %>%
    dplyr::mutate(PRESENCE = 1)
  
  pa <- pa_df %>%
    dplyr::mutate(PRESENCE = 0)
  
  dplyr::bind_rows(pres, pa) %>%
    dplyr::select(
      PRESENCE,
      Temperature_Suitability,
      Precipitation_of_Driest_Month,
      Precipitation_of_Wettest_Month,
      Relative_Humidity,
      Urban_Fraction,
      DEM,
      POP
    )
}

calc_tss <- function(obs, pred) {
  
  thresholds <- seq(0, 1, by = 0.001)
  
  res <- data.frame(
    threshold = thresholds,
    sensitivity = NA,
    specificity = NA,
    TSS = NA
  )
  
  for (i in seq_along(thresholds)) {
    
    th <- thresholds[i]
    pred_bin <- ifelse(pred >= th, 1, 0)
    
    TP <- sum(obs == 1 & pred_bin == 1, na.rm = TRUE)
    TN <- sum(obs == 0 & pred_bin == 0, na.rm = TRUE)
    FP <- sum(obs == 0 & pred_bin == 1, na.rm = TRUE)
    FN <- sum(obs == 1 & pred_bin == 0, na.rm = TRUE)
    
    sensitivity <- TP / (TP + FN)
    specificity <- TN / (TN + FP)
    
    res$sensitivity[i] <- sensitivity
    res$specificity[i] <- specificity
    res$TSS[i] <- sensitivity + specificity - 1
  }
  
  res[which.max(res$TSS), ]
}

fit_predict_tss <- function(train_df, test_df) {
  
  model <- tryCatch(
    gbm::gbm(
      formula = PRESENCE ~ .,
      data = train_df,
      distribution = "bernoulli",
      n.trees = 1500,
      interaction.depth = 5,
      shrinkage = 0.02,
      bag.fraction = 0.5,
      train.fraction = 1.0,
      verbose = FALSE
    ),
    error = function(e) {
      cat("Model failed:", conditionMessage(e), "\n")
      return(NULL)
    }
  )
  
  if (is.null(model)) {
    return(data.frame(
      TSS = NA,
      Best_threshold = NA,
      Sensitivity = NA,
      Specificity = NA,
      Best_trees = NA
    ))
  }
  
  preds <- predict(
    model,
    newdata = test_df,
    n.trees = 1500,
    type = "response"
  )
  
  tss <- calc_tss(
    obs = test_df$PRESENCE,
    pred = preds
  )
  
  data.frame(
    TSS = tss$TSS,
    Best_threshold = tss$threshold,
    Sensitivity = tss$sensitivity,
    Specificity = tss$specificity,
    Best_trees = 1500
  )
}

# ============================================================
# 6. Simulation data pool
# ============================================================

sim_pool <- env_df %>%
  dplyr::filter(!is.na(virtual_suitability)) %>%
  dplyr::mutate(
    presence_weight = virtual_suitability + 1e-6,
    case_weight = virtual_suitability^2 + 1e-6,
    absence_weight = (1 - virtual_suitability)^2 + 1e-6,
    temp_absence_weight = (1 - Temperature_Suitability)^2 + 1e-6
  )

# ============================================================
# 7. Experiment 1: Case-location bias
# ============================================================

results_case <- data.frame()

for (k in 1:K) {
  
  cat("\nExperiment 1 | Simulation", k, "of", K, "\n")
  
  set.seed(1000 + k)
  
  true_presence_no_case <- sample_by_prob(
    sim_pool,
    n_positive,
    "presence_weight"
  )
  
  true_presence <- sample_by_prob(
    sim_pool,
    n_presence,
    "presence_weight"
  )
  
  case_like <- sample_by_prob(
    sim_pool,
    n_case,
    "case_weight"
  )
  
  random_pa <- sample_random(
    sim_pool,
    n_pa
  )
  
  test_presence <- sample_by_prob(
    sim_pool,
    n_test_presence,
    "presence_weight"
  )
  
  test_absence <- sample_by_prob(
    sim_pool,
    n_test_absence,
    "absence_weight"
  )
  
  test_df <- make_model_df(test_presence, test_absence)
  
  train_no_case <- make_model_df(
    pres_df = true_presence_no_case,
    pa_df = random_pa
  )
  
  train_with_case <- make_model_df(
    pres_df = dplyr::bind_rows(true_presence, case_like),
    pa_df = random_pa
  )
  
  res_no_case <- fit_predict_tss(train_no_case, test_df) %>%
    dplyr::mutate(
      Experiment = "Case-location bias",
      Simulation = k,
      Model = "No case",
      Comparison = "900 presence + 300 random PA"
    )
  
  res_with_case <- fit_predict_tss(train_with_case, test_df) %>%
    dplyr::mutate(
      Experiment = "Case-location bias",
      Simulation = k,
      Model = "With case",
      Comparison = "300 presence + 600 case + 300 random PA"
    )
  
  results_case <- dplyr::bind_rows(
    results_case,
    res_no_case,
    res_with_case
  )
}

# ============================================================
# 8. Experiment 2: Pseudo-absence sampling bias
# Random PA vs Buffer random PA vs Temperature-weighted PA
# ============================================================

results_pa <- data.frame()

for (k in 1:K) {
  
  cat("\nExperiment 2 | Simulation", k, "of", K, "\n")
  
  set.seed(2000 + k)
  
  true_presence <- sample_by_prob(
    sim_pool,
    n_presence,
    "presence_weight"
  )
  
  case_like <- sample_by_prob(
    sim_pool,
    n_case,
    "case_weight"
  )
  
  presence_with_case <- dplyr::bind_rows(
    true_presence,
    case_like
  )
  
  random_pa <- sample_random(
    sim_pool,
    n_pa
  )
  
  buffer_random_pa <- sample_buffer_random_pa(
    pool_df = sim_pool,
    pres_df = presence_with_case,
    n = n_pa,
    buffer_km = buffer_km
  )
  
  temp_weighted_pa <- sample_by_prob(
    sim_pool,
    n_pa,
    "temp_absence_weight"
  )
  
  test_presence <- sample_by_prob(
    sim_pool,
    n_test_presence,
    "presence_weight"
  )
  
  test_absence <- sample_by_prob(
    sim_pool,
    n_test_absence,
    "absence_weight"
  )
  
  test_df <- make_model_df(test_presence, test_absence)
  
  train_random_pa <- make_model_df(
    pres_df = presence_with_case,
    pa_df = random_pa
  )
  
  train_buffer_random_pa <- make_model_df(
    pres_df = presence_with_case,
    pa_df = buffer_random_pa
  )
  
  train_temp_pa <- make_model_df(
    pres_df = presence_with_case,
    pa_df = temp_weighted_pa
  )
  
  cat("Mean virtual suitability:\n")
  cat("presence =", mean(true_presence$virtual_suitability), "\n")
  cat("case-like =", mean(case_like$virtual_suitability), "\n")
  cat("random PA =", mean(random_pa$virtual_suitability), "\n")
  cat("buffer random PA =", mean(buffer_random_pa$virtual_suitability), "\n")
  cat("temp-weighted PA =", mean(temp_weighted_pa$virtual_suitability), "\n")
  
  res_random_pa <- fit_predict_tss(train_random_pa, test_df) %>%
    dplyr::mutate(
      Experiment = "Pseudo-absence bias",
      Simulation = k,
      Model = "Random PA",
      Comparison = "300 presence + 600 case + 300 random PA"
    )
  
  res_buffer_random_pa <- fit_predict_tss(train_buffer_random_pa, test_df) %>%
    dplyr::mutate(
      Experiment = "Pseudo-absence bias",
      Simulation = k,
      Model = "Buffer random PA",
      Comparison = "300 presence + 600 case + 300 buffer random PA"
    )
  
  res_temp_pa <- fit_predict_tss(train_temp_pa, test_df) %>%
    dplyr::mutate(
      Experiment = "Pseudo-absence bias",
      Simulation = k,
      Model = "Temperature-weighted PA",
      Comparison = "300 presence + 600 case + 300 temperature-weighted PA"
    )
  
  results_pa <- dplyr::bind_rows(
    results_pa,
    res_random_pa,
    res_buffer_random_pa,
    res_temp_pa
  )
}

# ============================================================
# 9. Combine and save results
# ============================================================

all_results <- dplyr::bind_rows(
  results_case,
  results_pa
)

all_results$Model <- factor(
  all_results$Model,
  levels = c(
    "No case",
    "With case",
    "Random PA",
    "Buffer random PA",
    "Temperature-weighted PA"
  )
)

write.csv(
  all_results,
  file.path(out_dir, "two_bias_simulation_TSS_results.csv"),
  row.names = FALSE
)

summary_table <- all_results %>%
  dplyr::group_by(Experiment, Model) %>%
  dplyr::summarise(
    Mean_TSS = mean(TSS, na.rm = TRUE),
    SD_TSS = sd(TSS, na.rm = TRUE),
    Median_TSS = median(TSS, na.rm = TRUE),
    Mean_threshold = mean(Best_threshold, na.rm = TRUE),
    Mean_sensitivity = mean(Sensitivity, na.rm = TRUE),
    Mean_specificity = mean(Specificity, na.rm = TRUE),
    Mean_best_trees = mean(Best_trees, na.rm = TRUE),
    N_success = sum(!is.na(TSS)),
    .groups = "drop"
  )

print(summary_table)

write.csv(
  summary_table,
  file.path(out_dir, "two_bias_simulation_TSS_summary.csv"),
  row.names = FALSE
)

# ============================================================
# 10. Boxplot
# ============================================================

p_box <- ggplot(
  all_results %>% dplyr::filter(!is.na(TSS)),
  aes(x = Model, y = TSS, fill = Model)
) +
  geom_boxplot(width = 0.55, alpha = 0.75, outlier.shape = NA) +
  geom_jitter(width = 0.10, size = 1.8, alpha = 0.55) +
  facet_wrap(~Experiment, scales = "free_x") +
  theme_classic() +
  labs(
    x = NULL,
    y = "TSS"
  ) +
  theme(
    legend.position = "none",
    strip.text = element_text(size = 20, face = "bold"),   # Facet titles
    axis.text.x = element_text(size = 18, angle = 20, hjust = 1), # X-axis text
    axis.text.y = element_text(size = 18),                  # Y-axis text
    axis.title.y = element_text(size = 20),                 # Y-axis title
    axis.title.x = element_text(size = 20)               # X-axis title (left blank here)
  )
p_box

ggsave(
  file.path(out_dir, "two_bias_simulation_TSS_boxplot.png"),
  p_box,
  width = 10,
  height = 4.5,
  dpi = 300
)

# ============================================================
p_case <- ggplot(
  all_results %>%
    filter(
      Experiment == "Case-location bias",
      !is.na(TSS)
    ),
  aes(x = Model, y = TSS, fill = Model)
) +
  geom_boxplot(width = 0.55, alpha = 0.75, outlier.shape = NA) +
  geom_jitter(width = 0.10, size = 1.8, alpha = 0.55) +
  theme_classic() +
  labs(
    x = NULL,
    y = "TSS"
  ) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    axis.title.y = element_text(size = 20),
    axis.title.x = element_text(size = 20)
  )

p_case

p_pa <- ggplot(
  all_results %>%
    filter(
      Experiment == "Pseudo-absence bias",
      !is.na(TSS)
    ),
  aes(x = Model, y = TSS, fill = Model)
) +
  geom_boxplot(width = 0.55, alpha = 0.75, outlier.shape = NA) +
  geom_jitter(width = 0.10, size = 1.8, alpha = 0.55) +
  theme_classic() +
  labs(
    x = NULL,
    y = "TSS"
  ) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18),
    axis.title.y = element_text(size = 20),
    axis.title.x = element_text(size = 20)
  )

p_pa