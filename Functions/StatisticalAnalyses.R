

### import libraries 
library(survival)       # version 3.8-3
library(pheatmap)       # version 1.0.13
library(ggplot2)        # version 4.0.0
library(forestplot)     # version 3.1.7

# univariable cox regression for protein data
perform_cox_regression <- function(data, targets, measurements, models, time_period, multiple_test_method, col_multiple_test, signif_digits = 3) {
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


plot_volcano <- function(results, variables, label_max = 10, title = "") {
  message("function assumes the same test was used for each result dataframe")
  
  # detemine x-values and y-values
  results$logP <- -log10(results[[variables[["P.values"]]]])
  results$significance = ifelse(results[[variables[["Adj.p.values"]]]] < 0.05, "Significant", "Not Significant")
  results$x_value <- as.numeric(results[[variables[["HR"]]]])
  results$name <- results[[variables[["name"]]]]
  x_label <- "Hazard Ratio"
  
  # Label top n hits
  results <- results %>%
    arrange(desc(abs(log2(results$x_value)) + results$logP)) %>%
    mutate(label = if_else(row_number() <= label_max, str_split_fixed(name, "_", 3)[,3], NA_character_))
  
  # Set y-axis upper limit
  y_max <- max(results$logP, na.rm = TRUE)
  y_lim <- y_max * 1.1  # add 10% buffer
  x_max <- max(log(abs(results$x_value)), na.rm = TRUE)
  x_lim <- x_max * 1.1  # add 10% buffer
  
  # Plot
  p <- ggplot(results, aes(x = log(x_value), y = logP)) +
    geom_point(aes(color = significance), size = 1.5, alpha = 0.9) +
    scale_color_manual(values = c("Significant" = "red", "Not Significant" = "grey30")) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
    geom_text(aes(label = label), hjust = -0.3, size = 5, na.rm = TRUE) +
    labs(x = paste0("log (",x_label, ")") , y = expression(-log[10](P.value)), color = NULL, title = title) +
    coord_cartesian(xlim = c(-x_lim, x_lim), ylim = c(0, y_lim)) +
    theme_minimal(base_size = 11) + #scale_x_continuous(trans='log') +
    theme(legend.position = "none")
  
  return(p)
}


# prepare data for forest plotting 
preparation_dataset_forestplot <- function(data, proteins_of_interest, non.standard.protein.names, models){
  
  data <- data %>% 
    # select proteins and make them report by assay names 
    filter(measurement %in% proteins_of_interest) %>%
    separate(measurement, into = c("OlinkID", "UniProt", "Assay"), remove = FALSE, sep = "_") %>%
    left_join(non.standard.protein.names, by = "OlinkID", suffix = c("", ".corrected")) %>%
    mutate(
      UniProt = coalesce(UniProt.corrected, UniProt),
      Assay   = coalesce(Assay.corrected, Assay)
    ) %>%
    dplyr::select(-ends_with(".corrected")) %>%
    dplyr::select(!starts_with("Beta")) %>%
    # pivor to long format such that we can group by assay 
    pivot_longer(
      cols = c(#starts_with("P.value -"), 
               starts_with("Hazard.Ratio -"), 
               starts_with("lower.CI -"), 
               starts_with("higher.CI -")),
      names_to = c(".value", "Model"),
      names_sep = " - "
    ) %>% 
    # select for the models we want to print results of 
    filter(Model %in% models) %>%
   # mutate("Model" = str_split_i(Model, ": ", 2)) %>%
    # Column names fit for forest plot
    rename("lower" = lower.CI,
           "upper" = higher.CI,
           "mean" = Hazard.Ratio) %>%
    mutate("HR" = signif(mean ,digits = 3)) %>%
    mutate("Assay" = Assay) 

  return(data)
}


plot_HR <- function(data, var1, var2, lab1, lab2, min, max, title, legend) {
  # Spearman correlation
  cor_val <- round(
    cor(as.numeric(data[[var1]]), as.numeric(data[[var2]]), method = "spearman"),
    3
  )
  
  # Build ggplot
  p <- ggplot(data, aes(
    x = as.numeric(.data[[var1]]),
    y = as.numeric(.data[[var2]]),
    color = Color
  )) +
    geom_point(size = 2, alpha = 0.9) +
    scale_color_identity() + 
    scale_x_log10(limits = c(min, max)) +
    scale_y_log10(limits = c(min, max)) +
    geom_hline(yintercept = 1, color = "darkgrey", linetype = "dashed") +
    geom_vline(xintercept = 1, color = "darkgrey", linetype = "dashed") +
    labs(
      x = lab1,
      y = lab2,
      title = paste(title, cor_val)
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(size = 11, face = "italic"),
      legend.position = legend
    )
  
  print(p)
  return(p)
}

# # Create legend
# legend("topright", legend = c("Explore 3072: adj.p < 0.05,   Panel 96: adj.p < 0.05", 
#                                  "Explore 3072: adj.p < 0.05,   Panel 96 adj.p >= 0.05", 
#                                  "Explore 3072: adj.p >= 0.05, Panel 96 adj.p < 0.05", 
#                                  "Explore 3072: adj.p >= 0.05, Panel 96 adj.p >= 0.05 "), 
#        col = c("red", "#AA3377", "#4477AA", "#BBBBBB"), 
#        pch = 20, pt.cex = 1.4, cex = 0.8, bty = "n")

### making heatmaps 

prep_data_for_heatmap <- function(data, non.standard.protein.names, color_by, columns, n_top, order_top_col, signif_col, signif_val){
  
  data <- data %>% separate(measurement, into = c("OlinkID", "UniProt", "Assay"), remove = FALSE, sep = "_") %>%
    left_join(non.standard.protein.names, by = "OlinkID", suffix = c("", ".corrected")) %>%
    mutate(
      UniProt = coalesce(UniProt.corrected, UniProt),
      Assay   = coalesce(Assay.corrected, Assay)
    ) %>%
    dplyr::select(-ends_with(".corrected")) %>% 
    mutate(!!sym(order_top_col) := as.numeric(trimws(!!sym(order_top_col)))) %>%  # convert the target column
    arrange(!!sym(order_top_col)) %>%  
    column_to_rownames("Assay") 
  
  message(paste("top proteins are selected based on lowest", order_top_col))
  
  if (!is.na(n_top)) {
    data <- data %>%
      slice_min(!!sym(order_top_col), n = n_top)
  }
  
  data <- data %>% 
    filter(!!sym(signif_col) < signif_val) %>% 
    select(any_of(columns)) %>%
    relocate(any_of(columns)) 
  
  colnames(data) <- unlist(lapply(colnames(data), str_split_i, pattern = " - ", 2))
  
  return(data)
}

asterisk_p_values <- function(data){
  asterisk_matrix <- data
  asterisk_matrix[data < 0.05 & data >= 0.01] <- "*"
  asterisk_matrix[data < 0.01 & data >= 0.001] <- "**"
  asterisk_matrix[data < 0.001] <- "***"
  asterisk_matrix[data > 0.05 & data < 0.1] <- "~"
  asterisk_matrix[data > 0.1 ] <- ""
  
  return(asterisk_matrix)
}

