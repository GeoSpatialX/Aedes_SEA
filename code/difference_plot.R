# ============================================================
# Metropolitan-area suitability comparison
#
# Difference =
# Proposed Case-Augmented Model - Mosquito-Only Model
#
# Outputs:
# 1. Long-format CSV
# 2. Wide-format CSV
# 3. Metropolitan-area statistical comparison figure
# ============================================================

library(terra)
library(sf)
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)

# suitability 栅格文件夹
input_dir <- "C:/Users/lls/Desktop/output/revision/shp"

# 都市区 Shapefile 文件夹
metro_shp_dir <- "C:/Users/lls/Desktop/MegaCities/MegaCities/"

# 输出文件夹
output_dir <- paste0(
  "C:/Users/lls/Desktop/output/revision/",
  "metropolitan_statistics"
)

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)


city_information <- data.frame(
  City = c(
    "Singapore",
    "Kuala Lumpur",
    "Bangkok",
    "Manila",
    "Jakarta",
    "Hanoi",
    "Ho Chi Minh City",
    "Vientiane",
    "Phnom Penh"
  ),
  File_name_1 = c(
    "Singapore",
    "Kuala Lumpur",
    "Bangkok",
    "Manila",
    "Jakarta",
    "Hanoi",
    "Ho Chi Minh City",
    "Vientiane",
    "Phnom Penh"
  ),
  File_name_2 = c(
    NA,
    NA,
    NA,
    NA,
    "Jakata",
    NA,
    "Ho_Chi_Minh_City",
    NA,
    NA
  ),
  stringsAsFactors = FALSE
)

species_list <- c(
  "ae",
  "al"
)

period_list <- c(
  "baseline",
  "SSP245_2050",
  "SSP245_2080"
)

# 最终显示的时期名称
period_labels <- c(
  baseline = "Baseline",
  SSP245_2050 = "2050",
  SSP245_2080 = "2080"
)

all_shapefiles <- list.files(
  metro_shp_dir,
  pattern = "\\.shp$",
  full.names = TRUE,
  recursive = TRUE,
  ignore.case = TRUE
)

if (length(all_shapefiles) == 0) {
  stop(
    "no Shapefile：",
    metro_shp_dir
  )
}

clean_name <- function(x) {
  
  x <- tools::file_path_sans_ext(
    basename(x)
  )
  
  x <- tolower(x)
  
  x <- gsub(
    "[^a-z0-9]",
    "",
    x
  )
  
  return(x)
}

all_shapefile_names <- clean_name(
  all_shapefiles
)

find_city_shapefile <- function(
    candidate_1,
    candidate_2 = NA
) {
  
  candidates <- c(
    candidate_1,
    candidate_2
  )
  
  candidates <- candidates[
    !is.na(candidates)
  ]
  
  candidates <- candidates[
    candidates != ""
  ]
  
  cleaned_candidates <- clean_name(
    candidates
  )
  
  matched_index <- which(
    all_shapefile_names %in%
      cleaned_candidates
  )
  
  if (length(matched_index) == 0) {
    
    matched_index <- which(
      vapply(
        all_shapefile_names,
        function(x) {
          any(
            vapply(
              cleaned_candidates,
              function(candidate) {
                grepl(
                  candidate,
                  x,
                  fixed = TRUE
                )
              },
              logical(1)
            )
          )
        },
        logical(1)
      )
    )
  }
  
  if (length(matched_index) == 0) {
    return(NA_character_)
  }
  
  if (length(matched_index) > 1) {
    
    warning(
      "many possible files",
      paste(
        all_shapefiles[matched_index],
        collapse = "; "
      ),
      "use the first"
    )
  }
  
  return(
    all_shapefiles[
      matched_index[1]
    ]
  )
}

city_information$Shapefile <- mapply(
  find_city_shapefile,
  city_information$File_name_1,
  city_information$File_name_2,
  USE.NAMES = FALSE
)

print(
  city_information[
    c(
      "City",
      "Shapefile"
    )
  ]
)

missing_cities <- city_information %>%
  filter(
    is.na(Shapefile)
  )

if (nrow(missing_cities) > 0) {
  
  warning(
    "city without shapefile",
    paste(
      missing_cities$City,
      collapse = ", "
    )
  )
}

city_information <- city_information %>%
  filter(
    !is.na(Shapefile)
  )

if (nrow(city_information) == 0) {
  stop(
    "no shapefile"
  )
}


calculate_exact_statistics <- function(
    raster_stack,
    polygon_vector
) {
  
  extracted_values <- terra::extract(
    raster_stack,
    polygon_vector,
    exact = TRUE,
    cells = TRUE
  )
  
  if (
    is.null(extracted_values) ||
    nrow(extracted_values) == 0
  ) {
    
    return(
      data.frame(
        Mosquito_Only = NA_real_,
        Proposed_Case_Augmented = NA_real_,
        Suitability_Change = NA_real_,
        Mosquito_Only_SD = NA_real_,
        Proposed_Case_Augmented_SD = NA_real_,
        Difference_SD = NA_real_,
        Valid_Cell_Count = 0
      )
    )
  }
  
  if ("fraction" %in% names(extracted_values)) {
    
    weights <- extracted_values$fraction
    
  } else if ("weight" %in% names(extracted_values)) {
    
    weights <- extracted_values$weight
    
  } else {
    
    weights <- rep(
      1,
      nrow(extracted_values)
    )
  }
  
  weighted_mean_safe <- function(
    values,
    weights
  ) {
    
    valid <- !is.na(values) &
      !is.na(weights) &
      weights > 0
    
    if (!any(valid)) {
      return(NA_real_)
    }
    
    weighted.mean(
      values[valid],
      weights[valid]
    )
  }
  
  weighted_sd_safe <- function(
    values,
    weights
  ) {
    
    valid <- !is.na(values) &
      !is.na(weights) &
      weights > 0
    
    if (sum(valid) <= 1) {
      return(NA_real_)
    }
    
    values_valid <- values[valid]
    weights_valid <- weights[valid]
    
    weighted_average <- weighted.mean(
      values_valid,
      weights_valid
    )
    
    weighted_variance <- sum(
      weights_valid *
        (
          values_valid -
            weighted_average
        )^2
    ) /
      sum(weights_valid)
    
    sqrt(
      weighted_variance
    )
  }
  
  mosquito_values <-
    extracted_values$Mosquito_Only
  
  proposed_values <-
    extracted_values$Proposed_Case_Augmented
  
  difference_values <-
    extracted_values$Suitability_Change
  
  valid_cells <- sum(
    !is.na(mosquito_values) |
      !is.na(proposed_values)
  )
  
  data.frame(
    Mosquito_Only = weighted_mean_safe(
      mosquito_values,
      weights
    ),
    
    Proposed_Case_Augmented =
      weighted_mean_safe(
        proposed_values,
        weights
      ),
    
    Suitability_Change =
      weighted_mean_safe(
        difference_values,
        weights
      ),
    
    Mosquito_Only_SD =
      weighted_sd_safe(
        mosquito_values,
        weights
      ),
    
    Proposed_Case_Augmented_SD =
      weighted_sd_safe(
        proposed_values,
        weights
      ),
    
    Difference_SD =
      weighted_sd_safe(
        difference_values,
        weights
      ),
    
    Valid_Cell_Count =
      valid_cells
  )
}

all_city_results <- list()

result_index <- 1

for (species in species_list) {
  
  for (period in period_list) {
    
    message(
      "processing",
      toupper(species),
      " ",
      period
    )
    
    # Proposed Case-Augmented Model
    proposed_file <- file.path(
      input_dir,
      paste0(
        species,
        "_",
        period,
        "_new.tif"
      )
    )
    
    # Mosquito-Only Model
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
        "not found",
        proposed_file
      )
      
      next
    }
    
    if (!file.exists(mosquito_only_file)) {
      
      warning(
        "not found",
        mosquito_only_file
      )
      
      next
    }
    
    proposed_raster <- rast(
      proposed_file
    )
    
    mosquito_only_raster <- rast(
      mosquito_only_file
    )
   
    same_geometry <- compareGeom(
      proposed_raster,
      mosquito_only_raster,
      stopOnError = FALSE
    )
    
    if (!same_geometry) {
      
      message(
        "not the same",
        "resampling"
      )
      
      mosquito_only_raster <- resample(
        mosquito_only_raster,
        proposed_raster,
        method = "bilinear"
      )
    }
    
    difference_raster <-
      proposed_raster -
      mosquito_only_raster
   
    names(mosquito_only_raster) <-
      "Mosquito_Only"
    
    names(proposed_raster) <-
      "Proposed_Case_Augmented"
    
    names(difference_raster) <-
      "Suitability_Change"
    
    suitability_stack <- c(
      mosquito_only_raster,
      proposed_raster,
      difference_raster
    )
   
    for (
      city_index in seq_len(
        nrow(city_information)
      )
    ) {
      
      current_city <-
        city_information$City[
          city_index
        ]
      
      current_shapefile <-
        city_information$Shapefile[
          city_index
        ]
      
      message(
        " city",
        current_city
      )
      
  
      city_boundary <- tryCatch(
        
        st_read(
          current_shapefile,
          quiet = TRUE
        ),
        
        error = function(e) {
          
          warning(
            "failed",
            current_shapefile,
            "；",
            e$message
          )
          
          return(NULL)
        }
      )
      
      if (is.null(city_boundary)) {
        next
      }
     
      city_boundary <- city_boundary[
        !st_is_empty(city_boundary),
      ]
      
      if (nrow(city_boundary) == 0) {
        
        warning(
          current_city,
          " no valid geometries"
        )
        
        next
      }
   
      city_boundary <- st_make_valid(
        city_boundary
      )
      
      city_boundary <- city_boundary %>%
        summarise(
          geometry = st_union(geometry)
        )
    
      if (is.na(st_crs(city_boundary))) {
        
        warning(
          current_city,
          " no coord"
        )
        
        next
      }
     
      city_boundary <- st_transform(
        city_boundary,
        crs(proposed_raster)
      )
      
      city_vector <- vect(
        city_boundary
      )
      
      city_extent <- ext(
        city_vector
      )
      
      raster_extent <- ext(
        proposed_raster
      )
      
      has_overlap <- !(
        xmax(city_extent) <
          xmin(raster_extent) ||
          
          xmin(city_extent) >
          xmax(raster_extent) ||
          
          ymax(city_extent) <
          ymin(raster_extent) ||
          
          ymin(city_extent) >
          ymax(raster_extent)
      )
      
      if (!has_overlap) {
        
        warning(
          current_city,
          " not the scope"
        )
        
        next
      }
   
      city_statistics <-
        calculate_exact_statistics(
          suitability_stack,
          city_vector
        )
      
      city_result <- data.frame(
        City = current_city,
        
        Species = toupper(
          species
        ),
        
        Period = unname(
          period_labels[
            period
          ]
        ),
        
        Mosquito_Only =
          city_statistics$Mosquito_Only,
        
        Proposed_Case_Augmented =
          city_statistics$
          Proposed_Case_Augmented,
        
        Suitability_Change =
          city_statistics$
          Suitability_Change,
        
        Mosquito_Only_SD =
          city_statistics$
          Mosquito_Only_SD,
        
        Proposed_Case_Augmented_SD =
          city_statistics$
          Proposed_Case_Augmented_SD,
        
        Difference_SD =
          city_statistics$
          Difference_SD,
        
        Valid_Cell_Count =
          city_statistics$
          Valid_Cell_Count,
        
        stringsAsFactors = FALSE
      )
      
      all_city_results[[result_index]] <- city_result
      
      result_index <- result_index + 1
    }
  }
}


city_results <- bind_rows(
  all_city_results
)

city_results <- city_results %>%
  mutate(
    Change_Direction = case_when(
      
      Suitability_Change > 0 ~
        "Higher in Proposed Case-Augmented Model",
      
      Suitability_Change < 0 ~
        "Higher in Mosquito-Only Model",
      
      Suitability_Change == 0 ~
        "No difference",
      
      TRUE ~ NA_character_
    )
  )

city_order <- c(
  "Singapore",
  "Kuala Lumpur",
  "Bangkok",
  "Manila",
  "Jakarta",
  "Hanoi",
  "Ho Chi Minh City",
  "Vientiane",
  "Phnom Penh"
)

city_results$City <- factor(
  city_results$City,
  levels = city_order
)

city_results$Species <- factor(
  city_results$Species,
  levels = c(
    "AE",
    "AL"
  )
)

city_results$Period <- factor(
  city_results$Period,
  levels = c(
    "Baseline",
    "2050",
    "2080"
  )
)

city_results <- city_results %>%
  arrange(
    Species,
    Period,
    City
  )


full_precision_output <- file.path(
  output_dir,
  paste0(
    "Metropolitan_area_",
    "suitability_statistics_",
    "full_precision.csv"
  )
)

write.csv(
  city_results,
  full_precision_output,
  row.names = FALSE,
  fileEncoding = "UTF-8"
)


city_results_rounded <- city_results %>%
  mutate(
    Mosquito_Only = round(
      Mosquito_Only,
      4
    ),
    
    Proposed_Case_Augmented = round(
      Proposed_Case_Augmented,
      4
    ),
    
    Suitability_Change = round(
      Suitability_Change,
      4
    ),
    
    Mosquito_Only_SD = round(
      Mosquito_Only_SD,
      4
    ),
    
    Proposed_Case_Augmented_SD =
      round(
        Proposed_Case_Augmented_SD,
        4
      ),
    
    Difference_SD = round(
      Difference_SD,
      4
    )
  )

long_format_output <- file.path(
  output_dir,
  paste0(
    "Metropolitan_area_",
    "suitability_statistics.csv"
  )
)

write.csv(
  city_results_rounded,
  long_format_output,
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

city_results_wide <- city_results_rounded %>%
  select(
    City,
    Species,
    Period,
    Mosquito_Only,
    Proposed_Case_Augmented,
    Suitability_Change
  ) %>%
  pivot_wider(
    names_from = c(
      Species,
      Period
    ),
    values_from = c(
      Mosquito_Only,
      Proposed_Case_Augmented,
      Suitability_Change
    ),
    names_sep = "_"
  )

wide_format_output <- file.path(
  output_dir,
  paste0(
    "Metropolitan_area_",
    "suitability_statistics_wide.csv"
  )
)

write.csv(
  city_results_wide,
  wide_format_output,
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

print(
  city_results_rounded
)


plot_data <- city_results %>%
  filter(
    !is.na(Mosquito_Only),
    !is.na(Proposed_Case_Augmented)
  ) %>%
  mutate(
    Change_Label = ifelse(
      Suitability_Change >= 0,
      paste0(
        "+",
        sprintf(
          "%.3f",
          Suitability_Change
        )
      ),
      sprintf(
        "%.3f",
        Suitability_Change
      )
    ),
    
    Label_Position = pmax(
      Mosquito_Only,
      Proposed_Case_Augmented
    ) + 0.025
  )


x_min <- min(
  plot_data$Mosquito_Only,
  plot_data$Proposed_Case_Augmented,
  na.rm = TRUE
)

x_max <- max(
  plot_data$Mosquito_Only,
  plot_data$Proposed_Case_Augmented,
  na.rm = TRUE
)

x_range <- x_max - x_min


if (!is.finite(x_range) || x_range == 0) {
  x_range <- 0.05
}


axis_lower <- max(
  0,
  x_min - x_range * 0.08
)

axis_upper <- min(
  1,
  x_max + x_range * 0.08
)


if ((axis_upper - axis_lower) < 0.08) {
  
  axis_mid <- (
    axis_lower +
      axis_upper
  ) / 2
  
  axis_lower <- max(
    0,
    axis_mid - 0.04
  )
  
  axis_upper <- min(
    1,
    axis_mid + 0.04
  )
}


axis_breaks <- pretty(
  c(
    axis_lower,
    axis_upper
  ),
  n = 5
)

axis_breaks <- axis_breaks[
  axis_breaks >= axis_lower &
    axis_breaks <= axis_upper
]


comparison_plot <- ggplot(
  plot_data,
  aes(
    y = City
  )
) +
  
  
  geom_segment(
    aes(
      x = Mosquito_Only,
      xend = Proposed_Case_Augmented,
      yend = City
    ),
    colour = "grey70",
    linewidth = 0.9,
    lineend = "round"
  ) +
  
  # Mosquito-Only Model
  geom_point(
    aes(
      x = Mosquito_Only,
      colour = "Mosquito-Only Model"
    ),
    size = 3.8
  ) +
  
  # Proposed Case-Augmented Model
  geom_point(
    aes(
      x = Proposed_Case_Augmented,
      colour = "Proposed Case-Augmented Model"
    ),
    size = 3.8
  ) +
  
  
  facet_grid(
    Species ~ Period
  ) +
  
  
  scale_colour_manual(
    values = c(
      "Mosquito-Only Model" = "#2166AC",
      "Proposed Case-Augmented Model" = "#B2182B"
    ),
    name = NULL
  ) +
  
  
  scale_x_continuous(
    breaks = axis_breaks,
    labels = number_format(
      accuracy = 0.01
    ),
    expand = expansion(
      mult = c(
        0,
        0
      )
    )
  ) +
  
  labs(
    title = paste0(
      "Metropolitan-Area Suitability under ",
      "Alternative Modelling Approaches"
    ),
    x = "Mean suitability",
    y = NULL
  ) +
  
  theme_bw() +
  
  theme(
    plot.title = element_text(
      size = 18,
      face = "bold",
      hjust = 0.5,
      margin = margin(
        b = 14
      )
    ),
    
    axis.title.x = element_text(
      size = 13,
      face = "bold",
      margin = margin(
        t = 10
      )
    ),
    
    axis.text.x = element_text(
      size = 11,
      colour = "black"
    ),
    
    axis.text.y = element_text(
      size = 11,
      colour = "black"
    ),
    
    axis.ticks = element_line(
      colour = "black",
      linewidth = 0.4
    ),
    
    strip.text = element_text(
      size = 13,
      face = "bold",
      colour = "black"
    ),
    
    strip.background = element_rect(
      fill = "grey95",
      colour = "grey55",
      linewidth = 0.5
    ),
    
    legend.position = "bottom",
    
    legend.direction = "horizontal",
    
    legend.text = element_text(
      size = 11
    ),
    
    legend.key.width = unit(
      1.3,
      "cm"
    ),
    
    panel.grid.major.y = element_line(
      colour = "grey92",
      linewidth = 0.35
    ),
    
    panel.grid.major.x = element_line(
      colour = "grey90",
      linewidth = 0.35
    ),
    
    panel.grid.minor = element_blank(),
    
    panel.spacing = unit(
      0.7,
      "lines"
    ),
    
    panel.border = element_rect(
      colour = "grey55",
      fill = NA,
      linewidth = 0.5
    ),
    
    plot.margin = margin(
      10,
      15,
      10,
      10
    )
  ) +
  
  coord_cartesian(
    xlim = c(
      axis_lower,
      axis_upper
    ),
    clip = "on"
  )


print(comparison_plot)
