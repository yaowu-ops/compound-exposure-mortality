rm(list = ls()); gc(); gc()

library(dplyr)
library(lubridate)

project_root <- getwd()
data_file <- file.path(project_root, "data", "analysis_data.RData")
output_dir <- file.path(project_root, "results")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

load(data_file)

dlist <- dlist[order(names(dlist))]
cities <- cities[order(cities$locationID), ]

outcome_specs <- data.frame(
  outcome = c("allcause", "cvd", "resp"),
  outcome_label = c("All-cause mortality", "Cardiovascular mortality", "Respiratory mortality"),
  outcome_var = c("y", "cvd", "resp"),
  stringsAsFactors = FALSE
)

exposure_specs <- data.frame(
  exposure_code = c(1, 2, 3),
  exposure_category = c("SFAP-only", "Heatwave-only", "Compound"),
  stringsAsFactors = FALSE
)

lag_choice_specs <- data.frame(
  outcome = c(rep("allcause", 3), rep("cvd", 3), rep("resp", 3)),
  exposure_category = rep(c("SFAP-only", "Heatwave-only", "Compound"), 3),
  lag_index = c(0, 9, 14, 0, 6, 14, 0, 10, 15),
  lag_label = c("lag0", "lag0-9", "lag0-14", "lag0", "lag0-6", "lag0-14", "lag0", "lag0-10", "lag0-15"),
  stringsAsFactors = FALSE
)

for(i in seq_along(dlist)) {
  data <- dlist[[i]]
  row.names(data) <- NULL
  
  data$year <- year(data$date)
  data$dow <- as.factor(wday(data$date))
  
  data$single_fire <- 0
  data$single_heatwave <- 0
  data$compound_day <- 0
  
  data$single_fire[data$expose_SFAP == 1 & data$heatwave90 == 0] <- 1
  data$single_heatwave[data$expose_SFAP == 0 & data$heatwave90 == 1] <- 1
  data$compound_day[data$expose_SFAP == 1 & data$heatwave90 == 1] <- 1
  
  data$compound <- 0
  data$compound[data$single_fire == 1] <- 1
  data$compound[data$single_heatwave == 1] <- 2
  data$compound[data$compound_day == 1] <- 3
  data$compound <- factor(data$compound, levels = c(0, 1, 2, 3))
  
  if(all(c("total_PM25", "fire_PM25") %in% names(data))) {
    data$non_fire_PM25 <- data$total_PM25 - data$fire_PM25
  }
  if(all(c("total_O3", "fire_O3") %in% names(data))) {
    data$non_fire_O3 <- data$total_O3 - data$fire_O3
  }
  
  dlist[[i]] <- data
}

save(
  dlist,
  cities,
  location_group,
  outcome_specs,
  exposure_specs,
  lag_choice_specs,
  file = file.path(output_dir, "analysis_data_defined.RData")
)
