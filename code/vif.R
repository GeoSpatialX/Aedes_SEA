# ============================================================
# Multicollinearity analysis using environmental rasters
# Table S1: VIF results
# Figure S2: Correlation matrix
# ============================================================

library(terra)
library(corrplot)
library(usdm)


env_path <- "C:/data/env/ae_combined_7bands_new.tif"

out_dir <- "C:/multicollinearity/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

env <- rast(env_path)

names(env) <- c(
  "Temperature_Suitability",
  "Precipitation_Driest_Month",
  "Precipitation_Wettest_Month",
  "Relative_Humidity",
  "Urban_Fraction",
  "DEM",
  "POP"
)

print(env)
print(names(env))

env_df <- as.data.frame(
  env,
  na.rm = TRUE
)

env_df <- env_df[complete.cases(env_df), ]

set.seed(123)

if (nrow(env_df) > 100000) {
  env_df_sample <- env_df[
    sample(seq_len(nrow(env_df)), 100000),
  ]
} else {
  env_df_sample <- env_df
}

cat("Number of pixels used:", nrow(env_df_sample), "\n")

fit_dem <- lm(
  DEM ~ Temperature_Suitability,
  data = env_df_sample
)
env_df_sample$DEM_resid <- residuals(fit_dem)

cor_mat <- cor(
  env_df_sample,
  use = "complete.obs",
  method = "pearson"
)

write.csv(
  round(cor_mat, 3),
  file.path(out_dir, "Figure_S2_correlation_matrix_values.csv")
)

png(
  file.path(out_dir, "Figure_S2_correlation_matrix.png"),
  width = 2400,
  height = 2000,
  res = 300
)

corrplot(
  cor_mat,
  method = "color",
  type = "upper",
  addCoef.col = "black",
  number.cex = 0.75,
  tl.col = "black",
  tl.srt = 45,
  tl.cex = 0.85,
  col = colorRampPalette(
    c("#2166AC", "white", "#B2182B")
  )(200),
  diag = TRUE
)

dev.off()


vif_result <- vif(env_df_sample)

vif_table <- as.data.frame(vif_result)

write.csv(
  vif_table,
  file.path(out_dir, "Table_S1_VIF_results.csv"),
  row.names = FALSE
)

print(vif_table)

cat("\nFinished multicollinearity analysis.\n")
cat("Outputs saved in:\n", out_dir, "\n")