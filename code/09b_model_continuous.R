#' =============================================================================
#' @name model_continuous
#' @description sub-pipeline corresponding to the model fitting procedure for
#' continuous data. Called via the model_wrapper.R function, thus no default
#' parameter values are defined.
#' 
#' @param CALL the call object from the master pipeline. 
#' @param QUERY the query object from the master pipeline.
#' 
#' @return returns a list object containing the best model, associated hyper
#' parameters and predicted values per re sampling folds

model_continuous <- function(CALL, QUERY){
  
  # --- 1. Initialize
  # --- 1.1. Store hyperparameter set in MODEL object
  MODEL <- CALL$HP
  
  # --- 1.2. Get model list
  model_name <- CALL$MODEL_LIST
  rm(CALL) # Remove CALL for memory use
  gc()
  
  # --- 2. Loop with all selected models
  for(i in seq_along(model_name)){
    
    message(paste(Sys.time(), "--- Start hyper parameter tuning for", model_name[i], "---"))
    
    # --- 2.1. Define the formula
    # General formula for most models; special handling for GAM
    if(model_name[i] != "GAM"){
      formula_vars <- QUERY$SUBFOLDER_INFO$ENV_VAR %>% paste(collapse = " + ")
    } else {
      # GAM requires spline terms
      # [SP 2026-12-07] Features with <= 5 unique values (binary / categorical) enter as linear terms:
      # mgcv needs at least k distinct values for s(x, k = 3) (binary features stop it with an error);
      # the same <= 5 threshold as in query_check() (06) is used.
      n_unique <- sapply(QUERY$SUBFOLDER_INFO$ENV_VAR, function(v) length(unique(QUERY$X[[v]])))
      smooth_vars <- QUERY$SUBFOLDER_INFO$ENV_VAR[n_unique > 5]
      linear_vars <- QUERY$SUBFOLDER_INFO$ENV_VAR[n_unique <= 5]
      formula_vars <- c(if(length(smooth_vars) > 0) paste0("s(", smooth_vars, ", k = 3)"), linear_vars) %>%
        paste(collapse = " + ")
    }
    formula <- paste0("measurementvalue ~ ", formula_vars) %>% as.formula()
    
    # --- 2.2. Define workflow adapted to hyper parameter tuning
    model_wf <- workflow() %>% 
      add_variables(outcomes = "measurementvalue", predictors = QUERY$SUBFOLDER_INFO$ENV_VAR) %>% 
      add_model(MODEL[[model_name[i]]][["model_spec"]], formula = formula)
    
    # --- 2.3. Run the model for each fold x (hyper parameter grid rows)
    # Runs hyper parameter tuning if a grid is present in the HP (e.g. no GLM tune)
    if(!is.null(MODEL[[model_name[i]]][["model_grid"]])){
      model_res <- model_wf %>% 
        tune_grid(resamples = QUERY$FOLDS$resample_split,
                  grid = MODEL[[model_name[i]]][["model_grid"]],
                  metrics = yardstick::metric_set(rmse),
                  control = control_grid(verbose = TRUE, allow_par = FALSE))
    } else {
      model_res <- model_wf %>% 
        fit_resamples(resamples = QUERY$FOLDS$resample_split,
                      control = control_resamples(verbose = TRUE, allow_par = FALSE))
    }
    
    # --- 2.4. Select best hyper parameter set
    # Based on RMSE values per model run (rsq does not work with 0's)
    model_best <- model_res %>% select_best(metric = "rmse")
    # Retrieve the corresponding RMSE as well 
    MODEL[[model_name[i]]][["best_fit"]] <- model_res %>% show_best(metric = "rmse") %>% .[1,]
    
    # --- 2.5. Define final workflow
    final_wf <- model_wf %>% finalize_workflow(model_best)
    
    # --- 2.6. Run the model on same cross validation splits
    # We have one fit per cross validation saved in a list, to be passed to further steps
    # [SP 2026-11-19] Nested CV if enabled with knndm_setup(NESTED = TRUE) (see function/spatial_folds.R):
    # each outer fold is re-tuned on its own training part before predicting its test part.
    # final_wf (tuned on all folds, as upstream) is still the one used for the projections.
    if(isTRUE(QUERY$CV$NESTED)){
      final_fit <- knndm_nested_last_fit(model_wf, MODEL[[model_name[i]]][["model_grid"]], QUERY)
    } else {
      final_fit <- lapply(seq_along(QUERY$FOLDS$resample_folds), function(x){
        out <- final_wf %>% last_fit(QUERY$FOLDS$resample_split$splits[[x]])
        return(out)
      }) # loop over the same cross validation folds
    }
    
    MODEL[[model_name[i]]][["final_wf"]] <- final_wf
    MODEL[[model_name[i]]][["final_fit"]] <- final_fit
    
    # --- 2.7. Display information
    message(paste(Sys.time(), "--- DONE ---"))
  }
  
  return(MODEL)
  
} # END FUNCTION



