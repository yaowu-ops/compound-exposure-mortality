rm(list = ls()); gc(); gc()

library(dlnm)
library(splines)
library(lubridate)
library(dplyr)
library(mixmeta)

project_root <- getwd()
output_dir <- file.path(project_root, "results")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

load(file.path(output_dir, "analysis_data_defined.RData"))

lag_max <- 15
lag_nk <- 3

run_first_stage <- function(outcome_var, loc_final) {
  dlist_sub <- dlist[loc_final]
  
  coef_1 <- coef_2 <- coef_3 <- matrix(
    NA_real_, nrow = length(dlist_sub), ncol = lag_max + 1,
    dimnames = list(names(dlist_sub), paste0("lag", 0:lag_max))
  )
  se_1 <- se_2 <- se_3 <- coef_1
  
  for(i in seq_along(dlist_sub)) {
    cat(outcome_var, i, "")
    data <- dlist_sub[[i]]
    row.names(data) <- NULL
    
    if(sum(data$expose_SFAP == 1, na.rm = TRUE) == 0) next
    if(sum(data$heatwave90 == 1, na.rm = TRUE) == 0) next
    
    cb.compound <- crossbasis(
      data$compound,
      lag = lag_max,
      argvar = list(fun = "integer"),
      arglag = list(knots = logknots(lag_max, lag_nk))
    )
    
    model_formula <- as.formula(
      paste0(outcome_var, " ~ cb.compound + dow + ns(date, df = 7 * length(unique(year)))")
    )
    
    fit <- try(glm(model_formula, data, family = quasipoisson, na.action = "na.exclude"))
    if("try-error" %in% class(fit)) next
    
    pred1 <- try(crosspred(cb.compound, fit, at = 1, cumul = TRUE))
    pred2 <- try(crosspred(cb.compound, fit, at = 2, cumul = TRUE))
    pred3 <- try(crosspred(cb.compound, fit, at = 3, cumul = TRUE))
    
    if(!"try-error" %in% class(pred1)) {
      coef_1[i, ] <- pred1$cumfit
      se_1[i, ] <- pred1$cumse
    }
    if(!"try-error" %in% class(pred2)) {
      coef_2[i, ] <- pred2$cumfit
      se_2[i, ] <- pred2$cumse
    }
    if(!"try-error" %in% class(pred3)) {
      coef_3[i, ] <- pred3$cumfit
      se_3[i, ] <- pred3$cumse
    }
  }
  
  return(list(coef_1 = coef_1, coef_2 = coef_2, coef_3 = coef_3,
              se_1 = se_1, se_2 = se_2, se_3 = se_3))
}

pool_cumulative <- function(first_stage, loc_final, outcome_name) {
  pooled <- data.frame()
  
  for(j in seq_len(nrow(exposure_specs))) {
    coef_mat <- first_stage[[paste0("coef_", exposure_specs$exposure_code[j])]]
    se_mat <- first_stage[[paste0("se_", exposure_specs$exposure_code[j])]]
    
    for(k in 0:lag_max) {
      lag_name <- paste0("lag", k)
      coef_vec <- coef_mat[loc_final, lag_name]
      se_vec <- se_mat[loc_final, lag_name]
      keep <- !is.na(coef_vec) & !is.na(se_vec)
      
      meta <- mixmeta(coef_vec[keep] ~ 1, S = se_vec[keep]^2, method = "reml")
      
      pooled <- rbind(
        pooled,
        data.frame(
          outcome = outcome_name,
          exposure_category = exposure_specs$exposure_category[j],
          lag = lag_name,
          est = coef(meta)[1],
          se = sqrt(vcov(meta)[1, 1])
        )
      )
    }
  }
  
  return(pooled)
}

all_locations <- names(dlist)
loc_all <- loc_cvd <- loc_resp <- all_locations

out_all <- run_first_stage("y", loc_all)
out_cvd <- run_first_stage("cvd", loc_cvd)
out_resp <- run_first_stage("resp", loc_resp)

save(out_all, out_cvd, out_resp, loc_all, loc_cvd, loc_resp,
     file = file.path(output_dir, "main_model_first_stage.RData"))

main_rr <- rbind(
  pool_cumulative(out_all, loc_all, "allcause"),
  pool_cumulative(out_cvd, loc_cvd, "cvd"),
  pool_cumulative(out_resp, loc_resp, "resp")
) %>%
  mutate(
    rr = exp(est),
    rr_low = exp(est - 1.96 * se),
    rr_high = exp(est + 1.96 * se),
    lag_label = ifelse(lag == "lag0", "lag0", paste0("lag0-", sub("lag", "", lag)))
  )

write.csv(main_rr, file.path(output_dir, "table_main_cumulative_rr.csv"), row.names = FALSE)
save(main_rr, file = file.path(output_dir, "main_model_cumulative_rr.RData"))
