rm(list = ls()); gc(); gc()

library(dplyr)

project_root <- getwd()
output_dir <- file.path(project_root, "results")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

load(file.path(output_dir, "analysis_data_defined.RData"))
load(file.path(output_dir, "main_model_cumulative_rr.RData"))

calculate_an <- function(outcome_name, outcome_var, location_ids) {
  selected_rr <- main_rr %>%
    inner_join(lag_choice_specs, by = c("outcome", "exposure_category", "lag_label")) %>%
    filter(outcome == outcome_name)
  
  out <- data.frame()
  dlist_sub <- dlist[location_ids]
  
  for(i in seq_along(dlist_sub)) {
    cat(outcome_name, i, "")
    data <- dlist_sub[[i]]
    location_id <- names(dlist_sub)[i]
    
    loc_tmp <- data.frame(
      locationID = location_id,
      outcome = outcome_name,
      deaths = sum(data[[outcome_var]], na.rm = TRUE),
      sfap_only_an = NA_real_,
      heatwave_only_an = NA_real_,
      compound_an = NA_real_
    )
    
    rr_fire <- selected_rr$rr[selected_rr$exposure_category == "SFAP-only"]
    rr_heatwave <- selected_rr$rr[selected_rr$exposure_category == "Heatwave-only"]
    rr_compound <- selected_rr$rr[selected_rr$exposure_category == "Compound"]
    
    loc_tmp$sfap_only_an <- sum(data[[outcome_var]] * data$single_fire * (1 - 1 / rr_fire), na.rm = TRUE)
    loc_tmp$heatwave_only_an <- sum(data[[outcome_var]] * data$single_heatwave * (1 - 1 / rr_heatwave), na.rm = TRUE)
    loc_tmp$compound_an <- sum(data[[outcome_var]] * data$compound_day * (1 - 1 / rr_compound), na.rm = TRUE)
    
    out <- rbind(out, loc_tmp)
  }
  
  return(out)
}

an_all <- calculate_an("allcause", "y", loc_all)
an_cvd <- calculate_an("cvd", "cvd", loc_cvd)
an_resp <- calculate_an("resp", "resp", loc_resp)

location_an <- rbind(an_all, an_cvd, an_resp) %>%
  left_join(location_group, by = "locationID")

burden_summary <- location_an %>%
  group_by(outcome) %>%
  summarise(
    deaths = sum(deaths, na.rm = TRUE),
    sfap_only_an = sum(sfap_only_an, na.rm = TRUE),
    heatwave_only_an = sum(heatwave_only_an, na.rm = TRUE),
    compound_an = sum(compound_an, na.rm = TRUE),
    sfap_only_af = sfap_only_an / deaths * 100,
    heatwave_only_af = heatwave_only_an / deaths * 100,
    compound_af = compound_an / deaths * 100,
    .groups = "drop"
  )

write.csv(location_an, file.path(output_dir, "table_attributable_deaths_by_location.csv"), row.names = FALSE)
write.csv(burden_summary, file.path(output_dir, "table_attributable_burden_summary.csv"), row.names = FALSE)
save(location_an, burden_summary, file = file.path(output_dir, "attributable_burden.RData"))
