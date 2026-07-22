# ============================================================
# Suitability difference:
# Proposed Case-Augmented Model - Mosquito-Only Model
#
# Six panels with one continuous legend
# ============================================================

library(terra)
library(ggplot2)
library(scales)
library(sf)
library(rnaturalearth)
library(dplyr)

# ---------------------------
# 1. 文件路径
# ---------------------------
input_dir <- "C:/data/suitability_tiff"

output_dir <- paste0(
  "C:/figure/",
  "difference_figures"
)

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

# ---------------------------
# 2. 读取东南亚国家边界
# ---------------------------
country_boundary <- ne_countries(
  scale = "medium",
  returnclass = "sf"
) %>%
  filter(
    admin %in% c(
      "Myanmar",
      "Thailand",
      "Lao PDR",
      "Cambodia",
      "Vietnam",
      "Malaysia",
      "Singapore",
      "Indonesia",
      "Philippines",
      "Brunei",
      "Timor-Leste"
    )
  )

country_boundary <- st_make_valid(
  country_boundary
)

# ---------------------------
# 3. 物种和时期
# ---------------------------
species_list <- c("ae", "al")

period_list <- c(
  "baseline",
  "SSP245_2050",
  "SSP245_2080"
)

# ---------------------------
# 4. 保存六张图的数据
# ---------------------------
all_difference_df <- list()

list_index <- 1

reference_extent <- NULL
reference_crs <- NULL

# ---------------------------
# 5. 循环计算 difference
# ---------------------------
for (species in species_list) {
  
  for (period in period_list) {
    
    # new = Proposed Case-Augmented Model
    proposed_file <- file.path(
      input_dir,
      paste0(
        species,
        "_",
        period,
        "_new.tif"
      )
    )
    
    # orig = Mosquito-Only Model
    mosquito_only_file <- file.path(
      input_dir,
      paste0(
        species,
        "_",
        period,
        "_orig.tif"
      )
    )
    
    # 检查文件
    if (!file.exists(proposed_file)) {
      warning(
        "找不到文件：",
        proposed_file
      )
      next
    }
    
    if (!file.exists(mosquito_only_file)) {
      warning(
        "找不到文件：",
        mosquito_only_file
      )
      next
    }
    
    # 读取栅格
    proposed_raster <- rast(
      proposed_file
    )
    
    mosquito_only_raster <- rast(
      mosquito_only_file
    )
    
    # 检查两个栅格是否一致
    same_geometry <- compareGeom(
      proposed_raster,
      mosquito_only_raster,
      stopOnError = FALSE
    )
    
    if (!same_geometry) {
      
      message(
        species,
        " ",
        period,
        "：两个栅格不一致，",
        "正在重采样 Mosquito-Only 栅格。"
      )
      
      mosquito_only_raster <- resample(
        mosquito_only_raster,
        proposed_raster,
        method = "bilinear"
      )
    }
    
    # ---------------------------
    # 计算 difference
    # ---------------------------
    # 正值：
    # Proposed Case-Augmented Model 更高
    #
    # 负值：
    # Mosquito-Only Model 更高
    
    difference <- proposed_raster -
      mosquito_only_raster
    
    names(difference) <- "Difference"
    
    # 输出实际范围
    difference_range <- global(
      difference,
      c("min", "max"),
      na.rm = TRUE
    )
    
    message(
      species,
      " ",
      period,
      ": ",
      round(difference_range$min, 3),
      " to ",
      round(difference_range$max, 3)
    )
    
    # 保存参考范围与坐标系
    if (is.null(reference_extent)) {
      
      reference_extent <- ext(
        difference
      )
      
      reference_crs <- st_crs(
        crs(difference)
      )
    }
    
    # 转换为数据框
    difference_df <- as.data.frame(
      difference,
      xy = TRUE,
      na.rm = TRUE
    )
    
    names(difference_df) <- c(
      "Longitude",
      "Latitude",
      "Difference"
    )
    
    # ---------------------------
    # 每个小图的标题
    # ---------------------------
    panel_title <- case_when(
      species == "ae" &&
        period == "baseline" ~
        "AE Baseline",
      
      species == "ae" &&
        period == "SSP245_2050" ~
        "AE 2050",
      
      species == "ae" &&
        period == "SSP245_2080" ~
        "AE 2080",
      
      species == "al" &&
        period == "baseline" ~
        "AL Baseline",
      
      species == "al" &&
        period == "SSP245_2050" ~
        "AL 2050",
      
      species == "al" &&
        period == "SSP245_2080" ~
        "AL 2080"
    )
    
    difference_df$Panel <- panel_title
    
    all_difference_df[[list_index]] <-
      difference_df
    
    list_index <- list_index + 1
  }
}

# ---------------------------
# 6. 合并六张图的数据
# ---------------------------
combined_difference_df <- bind_rows(
  all_difference_df
)

# 固定六张图顺序
combined_difference_df$Panel <- factor(
  combined_difference_df$Panel,
  levels = c(
    "AE Baseline",
    "AE 2050",
    "AE 2080",
    "AL Baseline",
    "AL 2050",
    "AL 2080"
  )
)

# ---------------------------
# 7. 裁剪国界
# ---------------------------
if (is.na(reference_crs)) {
  stop("栅格没有有效坐标系。")
}

boundary_transformed <- st_transform(
  country_boundary,
  reference_crs
)

reference_bbox <- st_bbox(
  c(
    xmin = xmin(reference_extent),
    ymin = ymin(reference_extent),
    xmax = xmax(reference_extent),
    ymax = ymax(reference_extent)
  ),
  crs = reference_crs
)

boundary_crop <- suppressWarnings(
  st_crop(
    boundary_transformed,
    reference_bbox
  )
)

# ---------------------------
# 8. 连续渐变图例参数
# ---------------------------
diff_min <- -0.5
diff_max <- 0.5

legend_breaks <- seq(
  -0.5,
  0.5,
  by = 0.1
)

legend_labels <- c(
  "< -0.5",
  "-0.4",
  "-0.3",
  "-0.2",
  "-0.1",
  "0",
  "0.1",
  "0.2",
  "0.3",
  "0.4",
  "> 0.5"
)

# ---------------------------
# 9. 绘制六联图
# ---------------------------
combined_plot <- ggplot() +
  
  geom_raster(
    data = combined_difference_df,
    aes(
      x = Longitude,
      y = Latitude,
      fill = Difference
    )
  ) +
  
  geom_sf(
    data = boundary_crop,
    fill = NA,
    colour = "grey20",
    linewidth = 0.15,
    inherit.aes = FALSE
  ) +
  
  # 六个小图，每个图上方显示独立标题
  facet_wrap(
    ~ Panel,
    ncol = 3
  ) +
  
  coord_sf(
    xlim = c(
      xmin(reference_extent),
      xmax(reference_extent)
    ),
    ylim = c(
      ymin(reference_extent),
      ymax(reference_extent)
    ),
    crs = reference_crs,
    expand = FALSE
  ) +
  
  # 连续渐变色带
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(
      diff_min,
      diff_max
    ),
    breaks = legend_breaks,
    labels = legend_labels,
    oob = squish,
    na.value = "transparent",
    name = paste0(
      "Suitability difference\n",
      "(Proposed Case-Augmented Model −\n",
      "Mosquito-Only Model)"
    )
  ) +
  
  # 只保留一个总标题
  labs(
    title = paste0(
      "Suitability Difference between the ",
      "Proposed Case-Augmented Model and ",
      "the Mosquito-Only Model"
    ),
    x = NULL,
    y = NULL
  ) +
  
  theme_void() +
  
  theme(
    plot.title = element_text(
      size = 20,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 15)
    ),
    
    strip.text = element_text(
      size = 15,
      face = "bold"
    ),
    
    strip.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    legend.position = "bottom",
    
    legend.direction = "horizontal",
    
    legend.box = "horizontal",
    
    legend.title = element_text(
      size = 13,
      face = "bold",
      hjust = 0.5
    ),
    
    legend.text = element_text(
      size = 11
    ),
    
    panel.spacing = unit(
      0.1,
      "cm"
    ),
    
    plot.margin = margin(
      5,
      5,
      5,
      5
    )
  ) +
  
  guides(
    fill = guide_colourbar(
      title.position = "top",
      title.hjust = 0.5,
      direction = "horizontal",
      barwidth = unit(12, "cm"),
      barheight = unit(0.45, "cm"),
      ticks = TRUE,
      frame.colour = "black"
    )
  )
# ---------------------------
# 10. 显示图片
# ---------------------------
print(combined_plot)

# ---------------------------
# 11. 保存 PNG
# ---------------------------
png_output <- file.path(
  output_dir,
  "Suitability_difference_case_augmented_vs_mosquito_only.png"
)

ggsave(
  filename = png_output,
  plot = combined_plot,
  width = 16,
  height = 10,
  units = "in",
  dpi = 600,
  bg = "white"
)


message("六张图已合并完成。")
message("PNG：", png_output)
message("PDF：", pdf_output)