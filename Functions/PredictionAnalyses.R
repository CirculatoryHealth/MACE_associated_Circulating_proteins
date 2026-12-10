# Functions used for prediction analyses 

# TimeROC - proteins, proteins + riskfactors and riskfactors only as model 
perform_timeROC_analysis <- function(data, measurements, targets, riskfactors, time_points){
  time_var <- names(targets)[1]
  event_var <- names(targets)[2] 
  
  # Store results 
  results <- data.frame(matrix(data = NA, nrow = length(measurements)+1, ncol = 7))
  colnames(results) <- c("protein: AUC",
                         "protein: AUC lower CI",
                         "protein: AUC upper CI",
                         "protein + risk: AUC",
                         "protein + risk: AUC lower CI",
                         "protein + risk: AUC upper CI",
                         "p-value")
  rownames(results) <- c("riskfactors", measurements)
  
  # Riskfactors only model
  formula.risk <- as.formula(paste0('Surv(', time_var, ',', event_var, ')~', paste(riskfactors, collapse  = "+")))
  model.risk <- coxph(formula.risk, data = data)
  pred.risk <- predict(model.risk, type = "lp")
  roc.risk <- timeROC(T = data[[time_var]],
                      delta = data[[event_var]],
                      marker = pred.risk,
                      cause = 1,
                      weighting = "marginal",
                      times = time_points,
                      ROC = TRUE,
                      iid = TRUE)
  
  results["riskfactors", c("protein + risk: AUC", "protein + risk: AUC lower CI", "protein + risk: AUC upper CI")] <- 
    c(round(roc.risk$AUC[2], digits = 3), confint(roc.risk, level = 0.95, n.sim = 1000)$CI_AUC[1:2]/100)
  
  
  for (measurement in measurements){
    # TimeROC of measurement only as well as riskfactors 
    formula.risk.protein <- as.formula(paste0('Surv(', time_var, ',', event_var, ')~ `', measurement, '` +', paste(riskfactors, collapse  = "+")))
    model.risk.protein <- coxph(formula.risk.protein, data = data)
    pred.risk.protein <- predict(model.risk.protein, type = "lp")
    roc.risk.protein <- timeROC(T = data[[time_var]],
                                delta = data[[event_var]],
                                marker = pred.risk.protein,
                                cause = 1,
                                weighting = "marginal",
                                times = time_points,
                                ROC = TRUE,
                                iid = TRUE)
    
    results[measurement, c("protein + risk: AUC", "protein + risk: AUC lower CI", "protein + risk: AUC upper CI")] <- 
      c(round(roc.risk.protein$AUC[2], digits = 3), confint(roc.risk.protein, level = 0.95, n.sim = 1000)$CI_AUC[1:2]/100)
    
    # calculate significant differences in riskfactors and riskfactors+single protein models 
    results[measurement, "p-value"] <- compare(roc.risk.protein, roc.risk)$p_values_AUC[2] 
    
    # TimeROC of measurement only 
    formula.protein <- as.formula(paste0('Surv(', time_var, ',', event_var, ')~ `', measurement, "`"))
    model.protein <- coxph(formula.protein, data = data)
    pred.protein <- predict(model.protein, type = "lp")
    roc.protein <- timeROC(T = data[[time_var]],
                           delta = data[[event_var]],
                           marker = pred.protein,
                           cause = 1,
                           weighting = "marginal",
                           times = time_points,
                           ROC = TRUE,
                           iid = TRUE)
    results[measurement, c("protein: AUC", "protein: AUC lower CI", "protein: AUC upper CI")] <- 
      c(round(roc.protein$AUC[2], digits = 3), confint(roc.protein, level = 0.95, n.sim = 1000)$CI_AUC[1:2]/100)
    
  }
  
  return(results)
}



plot_timeROC <- function(results, measurements, n_top, non.standard.protein.names){
  
  # prep dataframe - filter, add row to facilitate jitter and assign colors
  results <- results[measurements, ]
  results$n <- 1:nrow(results)
  color <- ifelse(measurements == "riskfactors", "#9B8EDA", "#6699FF")
  
  # create separate assay columns for naming 
  results <- results %>%
    rownames_to_column("measurements") %>%
    separate(measurements, into = c("OlinkID", "UniProt", "Assay"), remove = FALSE, sep = "_") %>%
    left_join(non.standard.protein.names, by = "OlinkID", suffix = c("", ".corrected")) %>%
    mutate(
      UniProt = coalesce(UniProt.corrected, UniProt),
      Assay   = coalesce(Assay.corrected, Assay)
    ) %>%
    dplyr::select(-ends_with(".corrected")) 
  
  results[results$OlinkID == "riskfactors", "Assay"] <- "riskfactors"
  
  
  # plot
  plotAUC <- ggplot(results) +
    # First set (shift slightly left)
    geom_point(aes(x = n - 0.1, y = `protein + risk: AUC`),
               size = 2, alpha = 0.75, color = color) +
    geom_errorbar(aes(x = n - 0.1,
                      ymin = `protein + risk: AUC lower CI`,
                      ymax = `protein + risk: AUC upper CI`),
                  width = 0.1, color = color) +
    # Second set (centered or right)
    geom_point(aes(x = n + 0.1 , y = `protein: AUC`),
               size = 2, alpha = 0.75, color = "#52B6A8") +
    geom_errorbar(aes(x = n + 0.1,
                      ymin = `protein: AUC lower CI`,
                      ymax = `protein: AUC upper CI`),
                  width = 0.1, color = "#52B6A8") + 
    scale_y_continuous(limits = c(0.5, 0.87), breaks = seq(0.5, 1, 0.05)) +
    scale_x_continuous(breaks = as.numeric(results$n), labels = results$Assay) +
    labs(#title = "AUC with 95% Confidence Intervals",
      x = "", 
      y = "AUC") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
          axis.text.y = element_text(size = 10),
          plot.title = element_text(), 
          axis.title.x = element_text(size=11), 
          axis.title.y = element_text(size=11))
  
  return(plotAUC)
}





# ======================= FUNCTIONS ========================
# code written by Kristina

required_packages <- c("glmnet", "splitTools", "xgboost", "dplyr", 
                       "randomForest", "pROC", "ada", "ggplot2")

# Install missing packages
for(pkg in required_packages) {
  if(!require(pkg, character.only = TRUE)) {
    install.packages(pkg)
    library(pkg, character.only = TRUE)
  }
}

# Function to calculate confidence interval
calc_model_stats <- function(auc_values, conf_level) {
  mean_auc <- mean(auc_values)
  sd_auc <- sd(auc_values)
  n <- length(auc_values)
  error_margin <- qt(1 - (1 - conf_level) / 2, df = n - 1) * (sd_auc / sqrt(n))
  lower <- mean_auc - error_margin
  upper <- mean_auc + error_margin
  return(c(mean = mean_auc, sd = sd_auc, lower_ci = lower, upper_ci = upper))
}

# Feature selection with glmnet
glmnet <- function(x_data_train, y_data_train, alpha) {
  if (length(unique(y_data_train)) > 2) {
    warning("Code was written for binomial values, y_value is multinomial")
  }
  
  class_weights <- ifelse(y_data_train == 1, 
                          sum(y_data_train == 0) / length(y_data_train), 
                          sum(y_data_train == 1) / length(y_data_train))
  
  glmnet_model <- cv.glmnet(as.matrix(x_data_train),
                            y_data_train,
                            family = "binomial",
                            alpha = alpha,
                            weights = class_weights
  )
  
  # Determine best lambda value
  best_lambda <- glmnet_model$lambda.min
  
  # Selected features using glmnet
  glmnet_coefficients <- coef(glmnet_model, s = best_lambda)
  glmnet_number <- as.vector(glmnet_coefficients)[-1] # Remove intercept
  names(glmnet_number) <- glmnet_coefficients@Dimnames[[1]][-1]
  selected_features <- names(glmnet_number)[glmnet_number != 0]
  
  return(selected_features)
}

# XGBoost model function
XGB <- function(x_data_train, x_data_test, y_data_train, y_data_test) {
  # prep data for prediction model
  y_data_train <- as.numeric(y_data_train) 
  y_data_test <- as.numeric(y_data_test) 
  dtrain <- xgb.DMatrix(data = data.matrix(x_data_train), label = y_data_train)
  dtest <- xgb.DMatrix(data = data.matrix(x_data_test), label = y_data_test)
  
  # Train an XGBoost model
  params <- list(
    objective = "binary:logistic",
    eval_metric = "auc",
    max_depth = 7,
    eta = 0.1,
    nthread = 2
  )
  
  model_xgb <- xgb.train(
    params = params,
    data = dtrain,
    nrounds = 50,
    verbose = 0
  )
  
  # Predict using XGBoost
  preds <- predict(model_xgb, dtest)
  roc <- roc(y_data_test, preds)
  
  return(roc)
}

# Random Forest model function
RandomForest <- function(x_data_train, x_data_test, y_data_train, y_data_test) {
  y_data_train <- as.factor(y_data_train)
  y_data_test  <- as.factor(y_data_test)
  
  # Prep data for prediction model
  dtrain <- data.frame(x_data_train, y = y_data_train)
  
  # Train random forest model
  rf_model <- randomForest(formula("y ~ ."),
                           data = dtrain,
                           proximity = TRUE
  )
  
  preds <- predict(rf_model, x_data_test, type = "prob")
  roc <- roc(y_data_test, preds[, 2]) # TODO: Check if this is correct. Selecting Column 1: Probability of class 0 (negative class), SelectingColumn 2: Probability of class 1 (positive class)
  
  return(roc)
}

# AdaBoost model function
Adaboost <- function(x_data_train, x_data_test, y_data_train, y_data_test) {
  # Prep data for prediction model
  dtrain <- data.frame(x_data_train, y = y_data_train)
  
  # Train the AdaBoost model
  ada_model <- ada(formula("y ~ ."),
                   data = dtrain,
                   type = "discrete",
                   iter = 50
  )
  
  # Get prediction probabilities
  preds <- predict(ada_model, x_data_test, type = "prob")
  roc <- roc(y_data_test, preds[, 2]) # TODO: Check if this is correct. Selecting Column 1: Probability of class 0 (negative class), SelectingColumn 2: Probability of class 1 (positive class)
  
  return(roc)
}


# univariable cox regression for protein data
perform_cox_regression <- function(data, targets, measurements, models, col_multiple_test, time_period, multiple_test_method = "BH", signif_digits = 3) {
  time_var <- names(targets)[1]
  event_var <- names(targets)[2]
  
  if (!(is.numeric(data[[event_var]]) | all(data[[event_var]] %in% c(0,1)))) { 
    stop("The class of the event variable must be numeric for cox regression and either with 0 and 1 values only")
  } 
  
  if (!(is.numeric(data[[time_var]]) | all((data[[time_var]] >= time_period[1] & data[[time_var]] <= time_period[2])))) {
    stop(paste("The class of the time variable must be numeric fot the cox regression and all variables must be within the time_interval:", time_period[1], "-", time_period[2]))
  }
  
  # store results 
  result_df <- data.frame(
    measurement = measurements,
    stringsAsFactors = FALSE)
  
  for (model_name in names(models)) {
    variables <- models[[model_name]]
    
    for (i in seq_along(measurements)) {
      measurement <- measurements[i]
      
      if (length(variables) == 0) {
        formula <- as.formula(paste0('Surv(', time_var, ',', event_var, ')~ `', measurement, "`" ))
      } else {
        formula <- as.formula(paste0('Surv(', time_var, ',', event_var, ')~ `', measurement, "` + ", paste(variables, collapse  = " + ")))
      }
      
      model <- coxph(formula, data = data)
      x <- summary(model)
      results_stored <- cbind(
        Beta = signif(x$coef[1, 1], digits = signif_digits), 
        HR = signif(x$coef[1, 2], digits = signif_digits), 
        lower_HR = signif(x$conf.int[1,"lower .95"], digits = signif_digits), 
        upper_HR = signif(x$conf.int[1,"upper .95"], digits = signif_digits), 
        P.value = signif(x$coef[1, 5], digits = signif_digits)
      )
      
      # gather the results and store the hazard ratios and p.value for the tested proteins by model 
      results_stored <- signif(results_stored, digits = signif_digits) 
      result_df[i, paste(c("Beta", "Hazard.Ratio", "lower.CI", "higher.CI", "P.value"), "-", model_name)] <- results_stored
    }
  }
  
  # code is setup to perform multiple testing correction on the p.values of the indicated models 
  if (length(col_multiple_test)>0 & col_multiple_test %in% names(models)) {
    for (col in col_multiple_test) {
      result_df[ ,paste("P.value.adjusted", "-", col)] <- 
        signif(p.adjust(result_df[ ,paste("P.value", "-", col)], method = multiple_test_method), digits = signif_digits)
    }
  }
  
  return(result_df)
}


# Main prediction function
Predict <- function(data, x_variables, y_variable, n_fold, employ_glmnet = FALSE, alpha = 0, conf_level = 0.95, 
                    features_to_exclude_from_glm = c()) {
  
  set.seed(89981)
  
  # targeted outcome
  y_data <- data[[y_variable]]
  
  # n-fold cross validation used
  folds <- splitTools::create_folds(y_data, k = n_fold, type = "stratified", seed = 108)
  
  # Store ROC per method
  ROCs_XGB <- list()
  ROCs_RF <- list()
  ROCs_Ada <- list()
  
  # Store AUC values per method
  auc_XGB <- c()
  auc_RF <- c()
  auc_Ada <- c()
  
  features <- list()
  
  for (i in 1:n_fold) {
    
    if (!"uni_proteins" %in% x_variables){
      x_data <- data[,x_variables]
      colnames(x_data) <- make.names(colnames(x_data))
      all_var <- colnames(x_data)
      
      # Split data
      x_data_train <- x_data[folds[[i]], ]
      y_data_train <- y_data[folds[[i]]]
      x_data_test <- x_data[-folds[[i]], ]
      y_data_test <- y_data[-folds[[i]]]
      
    } else if ("uni_proteins" %in% x_variables){

      proteins <- grep("^OID", colnames(data), value = TRUE)
      models <- list("univariable model" = c())
      
      # obtain significant proteins in subset
      results_uni <- perform_cox_regression(
        data = data[folds[[i]], ], 
        targets = targets, 
        measurements = proteins, 
        models = models, 
        col_multiple_test = "univariable model", 
        time_period, 
        multiple_test_method = "BH", 
        signif_digits = 3)
      
      val_sel <- results_uni %>% 
        filter(`P.value.adjusted - univariable model` < 0.05) %>% 
        pull(measurement) 
      
      print(paste0("In fold ", i, " when selecting only univariable significant proteins ", length(val_sel), " were selected"))
      x_variables_sel <- c(setdiff(x_variables, c("uni_proteins")), val_sel)
      
      x_data <- data[,x_variables_sel]
      colnames(x_data) <- make.names(colnames(x_data))
      all_var <- colnames(x_data)
      
      # Split data
      x_data_train <- x_data[folds[[i]], ]
      y_data_train <- y_data[folds[[i]]]
      x_data_test <- x_data[-folds[[i]], ]
      y_data_test <- y_data[-folds[[i]]]
      
    }
    
    print(dim(x_data_train))  
    
    # Use glmnet for feature selection
    if (employ_glmnet) {
      selected_features <- glmnet(x_data_train[,!(all_var %in% features_to_exclude_from_glm)], 
                                  y_data_train, alpha)
      
      features[[i]] <- selected_features
      
      if (length(selected_features) >= 1) {  # Fixed to handle cases with just 1 feature
        x_data_train <- x_data_train[,intersect(all_var, union(selected_features, features_to_exclude_from_glm))]
        x_data_test <- x_data_test[,intersect(all_var, union(selected_features, features_to_exclude_from_glm))]
        cat("Selected variables using glmnet =", length(selected_features), "\n")
      } else {
        warning("glmnet reduced the number of features all the way down to 0")
        next
      }
    }
    
    # XGBoost model
    roc <- XGB(x_data_train, x_data_test, y_data_train, y_data_test)
    ROCs_XGB[[paste0("fold_",i)]] <- roc
    auc_XGB <- c(auc_XGB, roc$auc)
    
    # Random Forest model
    roc <- RandomForest(x_data_train, x_data_test, y_data_train, y_data_test)
    ROCs_RF[[paste0("fold_",i)]] <- roc
    auc_RF <- c(auc_RF, roc$auc)
    
    # Adaboost model
    roc <- Adaboost(x_data_train, x_data_test, y_data_train, y_data_test)
    ROCs_Ada[[paste0("fold_",i)]] <- roc
    auc_Ada <- c(auc_Ada, roc$auc)
  }
  
  # Calculate statistics for each model
  stats_XGB <- calc_model_stats(auc_XGB, conf_level)
  stats_RF <- calc_model_stats(auc_RF, conf_level)
  stats_Ada <- calc_model_stats(auc_Ada, conf_level)
  
  # Print results
  if (employ_glmnet == TRUE){
    cat("Glmnet was used for feature selection with alpha:", alpha, "\n")
  } else {
    cat("Glmnet was not used for feature selection\n")
  }
  
  cat("AUC values XGB:", paste(round(auc_XGB, 3), collapse=", "), "; avg:", round(mean(auc_XGB), 3), "\n")
  cat("AUC values Random forest:", paste(round(auc_RF, 3), collapse=", "), "; avg:", round(mean(auc_RF), 3), "\n")
  cat("AUC values Adaboost:", paste(round(auc_Ada, 3), collapse=", "), "; avg:", round(mean(auc_Ada), 3), "\n")
  
  # Return a list with results
  return(list(
    ROCs_XGB = ROCs_XGB,
    AUCs_XGB = auc_XGB,
    XGB = stats_XGB,
    ROCs_RF = ROCs_RF,
    AUCs_RF = auc_RF,
    RF = stats_RF,
    ROCs_Ada = ROCs_Ada,
    AUCs_Ada = auc_Ada,
    Ada = stats_Ada,
    features = features
  ))
}

# plot results analysis - CI 
plot_prediction_results <- function(results, name) {
  ggplot(results, aes(x = Alpha, y = Mean_AUC, color = Model)) +
    geom_point(size = 3, alpha = 0.75) +
    geom_errorbar(aes(ymin = Lower_CI, ymax = Upper_CI), width = 0.03, alpha = 0.75) +
    labs(
      title = "Mean AUC and Confidence Interval Across Alpha Values",
      subtitle = paste("Variables as input;", name),
      x = "Alpha Value (Elastic Net Parameter)",
      y = "AUC"
    ) +
    scale_x_continuous(limits = c(-0.05, 1.05), breaks = seq(0, 1, by = 0.1)) +
    scale_y_continuous(breaks = seq(0.4, 0.8, by = 0.05)) +
    scale_color_manual(values = c("XGBoost" = "#FB6222", "Random Forest" = "#17AB6F", "Adaboost" = "#572DB6")) +
    coord_cartesian(ylim = c(0.4, 0.8)) +
    theme_minimal() +
    theme(
      legend.position = "top",
      plot.title = element_text(face = "bold"),
      plot.subtitle = element_text(face = "italic")
    ) +
    guides(color = guide_legend(title = "Model"))
}

