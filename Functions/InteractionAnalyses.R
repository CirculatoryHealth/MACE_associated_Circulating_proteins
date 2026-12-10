perform_cox_regression_interaction <- function(data, targets, measurements, interaction_terms, additional_variables, time_period, multiple_test_method, col_multiple_test, signif_digits = 3) {
  time_var <- names(targets)[1]
  event_var <- names(targets)[2]
  
  if (!(is.numeric(data[[event_var]]) | all(data[[event_var]] %in% c(0,1)))) { 
    stop("The class of the event variable must be numeric for cox regression and either with 0 and 1 values only")
  } 
  
  if (!(is.numeric(data[[time_var]]) | all((data[[time_var]] >= time_period[1] & data[[time_var]] <= time_period[2])))) {
    stop(paste("The class of the time variable must be numeric fot the cox regression and all variables must be within the time_interval:", time_period[1], "-", time_period[2]))
  }
  
  # store results 
  result_df <- data.frame()
  
  for (i in seq_along(measurements)) {
    measurement <- measurements[i]
    
    if (is_empty(additional_variables)) {
      formula <- as.formula(paste0('Surv(', time_var, ',', event_var, ')~ `', measurement, "` *", interaction_term ))
    } else {
      formula <- as.formula(paste0('Surv(', time_var, ',', event_var, ')~ `', measurement, "` *", interaction_term, " + ", paste(additional_variables, collapse  = " + ")))
    }
    
    model <- coxph(formula, data = data)
    x <- summary(model)
    results_stored <- cbind(
      measurement = measurement,
      HR.p = signif(x$coef[1, 2], digits = signif_digits), 
      lower_HR.p = signif(x$conf.int[1,"lower .95"], digits = signif_digits), 
      upper_HR.p = signif(x$conf.int[1,"upper .95"], digits = signif_digits), 
      P.value.p = signif(x$coef[1, 5], digits = signif_digits), 
      HR.r = signif(x$coef[2, 2], digits = signif_digits), 
      lower_HR.r = signif(x$conf.int[2,"lower .95"], digits = signif_digits), 
      upper_HR.r = signif(x$conf.int[2,"upper .95"], digits = signif_digits), 
      P.value.r = signif(x$coef[2, 5], digits = signif_digits),
      HR.i = signif(x$coef[3, 2], digits = signif_digits), 
      lower_HR.i = signif(x$conf.int[3,"lower .95"], digits = signif_digits), 
      upper_HR.i = signif(x$conf.int[3,"upper .95"], digits = signif_digits), 
      P.value.i = signif(x$coef[3, 5], digits = signif_digits)
    )
    
    # gather the results and store the hazard ratios and p.value for the tested proteins by model 
    results_stored[2:13] <- signif(as.numeric(results_stored[2:13]), digits = signif_digits) 
    result_df[i,1:13] <- results_stored
    
    colnames(result_df) <- colnames(results_stored)
  }
  
  
  # code is setup to perform multiple testing correction on the p.values of the indicated models 
  if (!is_empty(col_multiple_test) & col_multiple_test %in% names(models)) {
    for (col in col_multiple_test) {
      result_df[ ,paste("P.value.adjusted", "-", col, "interaction")] <- 
        signif(p.adjust(result_df[ ,paste("P.value.i")], method = multiple_test_method), digits = signif_digits)
    }
  }
  
  return(result_df)
}
