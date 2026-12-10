### general script with functions 

###  Imputation of missing variables
impute <- function(data, impute_col, imputation_threshold, seed){
  message("reminder: only use meaningfull columns (leave out AE numbers enz)")
  
  print(data %>%
          dplyr::select(any_of(impute_col)) %>%
          summarise(across(everything(), ~ mean(is.na(.))*100)))
  
  data.to.impute <- data %>%
    dplyr::select(intersect(colnames(data),impute_col)) %>%
    dplyr::select(where(~ mean(is.na(.)) <= imputation_threshold))
  
  if (length(setdiff(colnames(data.to.impute), impute_col)) == 0){
    print("all factors met the imputation threshold")
  } else{
    print(paste(setdiff(colnames(data.to.impute), impute_col), "do not meet the imputation threshold"))
  }
  
  # check settings 
  imp <- mice(data.to.impute, maxit = 0)
  predM <- imp$predictorMatrix
  meth <- imp$method
  
  # print to allow for a quick check
  print("methods imputation per colum:")
  print(meth)
  # print("order predictorMatrix")
  # print(predM)
  
  # actual imputation
  imputateModel <- mice(data = data.to.impute, 
                        m = 20, 
                        maxit = 100, 
                        seed = seed, 
                        plot = TRUE, 
                        printFlag = FALSE)
  
  # extract a imputed and complete data set 
  data.imputed <- complete(imputateModel)
  p <- densityplot(imputateModel)
  plot(imputateModel)
  
  data.imputed[ ,setdiff(colnames(data), impute_col)] <- data[ ,setdiff(colnames(data), impute_col)]
  
  return(data.imputed)
}




### creating a baseline table 

library(table1)           # version 1.4.3
library(tidyr)            # version 1.3.1
library(stringr)          # version 1.5.1
library(dplyr)            # version 1.1.4

make_baseline_table <- function(data, baseline_charateristics, target, caption = "", abbreviations = "", sig_digits = 3, add_estimate = FALSE) {
  message("because the setup with the normality tests is a bit weird here: always first run continous_vars, as it is setup within this function")
  message("table is adjusted to the target variable, make sure it's type is either factor or numerical")
  
  my.render.cont <- function(x, data, continuous_vars, digits = sig_digits, ...) {
    full_x <- data[ ,continuous_vars[1]]
    stats_result <- stats.default(x)
    if (shapiro.test(full_x)$p.value >= 0.05) {
      mean_str <- sprintf("%s", signif(stats_result$MEAN, digits))
      sd_str <- sprintf("%s", signif(stats_result$SD, digits))
      result <- sprintf("%s (&plusmn; %s)", mean_str, sd_str)
    } else { 
      median_str <- sprintf("%s", signif(stats_result$MEDIAN, digits))
      IQR_str <- sprintf("%s, %s", signif(stats_result$Q1, digits), signif(stats_result$Q3, digits))
      result <- sprintf("%s [%s]", median_str, IQR_str)
    }
    continuous_vars <<- continuous_vars[-1]
    return(result)
  }
  
  my.render.cat <- function(x, digits = sig_digits) {
    if (length(unique(x)) == 2) {
      if ("yes" %in% levels(x)) {
        q <- list()
        q$yes <- stats.default(x)$yes
        result <- c(sapply(q, function(y) {
          freq_str <- sprintf("%s", signif(y$FREQ, digits))
          pct_str <- sprintf("%s", signif(y$PCT, digits))
          return(sprintf("%s (%s %%)", freq_str, pct_str))
        }))
      } else {
        result <- c("", sapply(stats.default(x), function(y) {
          freq_str <- sprintf("%s", signif(y$FREQ, digits))
          pct_str <- sprintf("%s", signif(y$PCT, digits))
          return(sprintf("%s (%s %%)", freq_str, pct_str))
        }))
      }
    } else {
      result <- c("", sapply(stats.default(x), function(y) {
        freq_str <- sprintf("%s", signif(y$FREQ, digits))
        pct_str <- sprintf("%s", signif(y$PCT, digits))
        return(sprintf("%s (%s %%)", freq_str, pct_str))
      }))
    }
    return(result)
  }
  
  data <- data[ ,colnames(data) %in% c(baseline_charateristics, target)]
  footnote_base <- "Numerical characteristics are presented as mean ± standard 
      deviation for normally distributed variables, and as median [Q1, Q3] for 
      non-normally distributed variables. Categorical characteristics are 
      reported as number of patients (percentage)."
  
  continuous_vars <- rep(data %>%
                           dplyr::select(where(is.numeric)) %>%
                           dplyr::select(all_of(intersect(names(.), baseline_charateristics))) %>%
                           names(), each = 2)
  
  pvalue <- function(x, ...) {
    
    y_is_cat <- is.factor(data[ ,target])
    y <- if (y_is_cat) factor(rep(1:length(x), times=sapply(x, length))) else data[ ,target]
    x <- if (y_is_cat) unlist(x) else x$overall
    x_is_cat <- is.factor(x)
    
    # Default: 1 row result
    pvalue <- NA
    if (is.numeric(y)) {
      y_normal <- shapiro.test(y)$p.value >= 0.05
      if (is.numeric(x)) {
        x_normal <- shapiro.test(x)$p.value >= 0.05
        test <- cor.test(x, y, method = if (y_normal && x_normal) "pearson" else "spearman")
        pvalue <- test$p.value
      } 
      else if (is.factor(x)) {
        k <- nlevels(x)
        if (k == 2) {
          test <- if (y_normal) t.test(y ~ x) else wilcox.test(y ~ x)
          pvalue <- test$p.value
        } 
        else if (k > 2) {
          test <- if (y_normal) summary(aov(y ~ x)) else kruskal.test(y ~ x)
          pvalue <- if (y_normal) test[[1]]$`Pr(>F)`[1] else test$p.value
        }
      } 
    } 
    
    if (y_is_cat) {
      if (x_is_cat){
        pvalue <- chisq.test(table(y, x))$p.value
      } 
      else if (is.numeric(x)){
        x_normal <- shapiro.test(x)$p.value >= 0.05
        pvalue <- if (x_normal) t.test(x ~ y)$p.value else wilcox.test(x ~ y)$p.value          
      } 
    }
    
    pvalue <- format.pval(round(as.numeric(pvalue), sig_digits), eps = 0.001)
    return(pvalue)
  }
  
  direction <- function(x, ...) {
    # function can be adjusted to return the direction (does not handle chi-square cases the best atm)
    y_is_cat <- is.factor(data[ ,target])
    y <- if (y_is_cat) factor(rep(1:length(x), times=sapply(x, length))) else data[ ,target]
    y_names <- if (y_is_cat) names(x) else NA
    x <- if (y_is_cat) unlist(x) else x$overall
    x_is_cat <- is.factor(x)
    
    est <- NA
    direction <- "—"  # default symbol if not applicable
    
    if (is.numeric(y)) {
      if (is.numeric(x)) {
        y_normal <- shapiro.test(y)$p.value >= 0.05
        x_normal <- shapiro.test(x)$p.value >= 0.05
        test <- cor.test(x, y, method = if (y_normal && x_normal) "pearson" else "spearman")
        est <- test$estimate
        direction <- if (est > 0.05) "+" else if (est < -0.05) "-" else "~"
      } 
      else if (x_is_cat && nlevels(x) == 2) {
        test <- t.test(y ~ x) 
        est <- diff(rev(test$estimate))[[1]]  
        direction <- if (est > 0.05) "+" else if (est < -0.05) "-" else "~"
      }
    }
    
    else if (y_is_cat) {
      if (x_is_cat) {
        prop_tab <- prop.table(table(x, y), margin = 2)  # column-wise proportions (per group of y)
        top_levels <- apply(prop_tab, 2, function(col) names(which.max(col)))  # dominant x-level in each y-level
        
        max_comb <- which(prop_tab == max(prop_tab), arr.ind = TRUE)
        top_x <- rownames(prop_tab)[max_comb[1]]
        top_y <- y_names[max_comb[2]]
        est <- paste(top_x, "in", top_y)
        if (length(unique(top_levels)) > 1) {
          direction <- "<>"  # Difference in dominant categories
        } 
        else {
          direction <- "~"
        }
      } 
      else if (is.numeric(x)){
        test <- t.test(x ~ y)  
        if (!is.null(test$estimate) && length(test$estimate) == 2) {
          est <- diff(as.numeric(test$estimate))  
          direction <- if (est > 0.05) "+" else if (est < -0.05) "-" else "~"
        } else {
          direction <- "~"   # Same dominant category in all y levels
        }
      } 
    }
    
    #return(direction)
    est <- if (is.numeric(est)) signif(est, digits = sig_digits) else est
    return(est)
  }
  
  
  if (is.factor(data[ ,target])) {
    formula <- as.formula(paste0("~.|", target))
    overall <- FALSE
    footnote <- paste(footnote_base, "The associations between baseline 
      charateristics and" ,target, "were tested. Depending on the normality of 
      distribution of the target variable (assessed via the Shapiro–Wilk test), 
      parametric or non-parametric tests were applied. Pearson or Spearman 
      correlations were used for numeric baseline charateristics. For categorical 
      baseline charateristics, t-tests or Wilcoxon rank-sum tests were used for 
      binary variables, and ANOVA or Kruskal–Wallis tests for variables 
      with more than two categories.", abbreviations)
  } 
  
  if (is.numeric(data[ ,target])) {
    formula <- as.formula("~.")
    overall <- TRUE
    footnote <-  paste(footnote_base, "Normality was assessed using 
      the Shapiro–Wilk test. For statistical testing of associations 
      between", target, "and the baseline variables we used 
      numeric variables were analyzed using independent two-sample t-tests, and 
      non-normally distributed variables using Mann–Whitney U tests. Categorical 
      variables were compared using the chi-square test of independence.", 
                       abbreviations)
  }
  
  extra.col <- if (add_estimate) list(`P-value` = pvalue, 'Estimate' = direction) else list(`P-value` = pvalue)
  if (add_estimate) message("test for direction did not account for non-normality")
  
  table <- table1(formula, 
                  data = data,  
                  overall = overall, 
                  extra.col = extra.col,
                  caption = caption, 
                  footnote = footnote, 
                  render.continuous = function(x){
                    my.render.cont(x, data, continuous_vars)},
                  render.categorical = my.render.cat, 
                  topclass = "Rtable1-zebra")
  
  return(table)
}



### LOD histograms per panel
make_LOD_freq_histogram <- function(missing_freq, LOD_percentage){
  breaks <- 100
  
  hist_result <- hist(missing_freq, breaks = breaks, plot = FALSE)              # Compute the histogram
  max_freq_index <- which.max(hist_result$counts)                               # Find the bin with the maximum frequency
  
  colors <- ifelse(seq_along(hist_result$counts) == max_freq_index, "darkgreen", "grey")
  colors[2:LOD_percentage] <- "lightgreen"
  
  # Plot the histogram
  p <- hist(missing_freq, breaks = breaks, xlab = "Fraction NPX values below LOD",
            ylab = "Number of proteins", main = "", ylim = c(0, 100),
            col = colors,
            border = colors)
  # Annotate the bar with the maximum frequency
  text(hist_result$mids[max_freq_index] + 0.04, 100 - 8,
       labels = paste("-", hist_result$counts[max_freq_index], sep = ""), pos = 3, col = "darkgreen", cex = 0.9)
  
  invisible(p)
}



### corrplot double measured assays 

library(tibble)
library(cowplot)
library(ggplotify)
library(pheatmap)

make_heatmap_double_measurements <- function(data.long, proteins_multiple_measurements){
  breaks <- seq(0, 1, length.out = 101)
  plot_list <- list()
  i <- 1
  
  for (measurement in multiple_measurements){
    data <- data.long %>% 
      filter(Assay == measurement) %>% 
      select(STUDY_NUMBER, NPX, OlinkID) %>% 
      pivot_wider(names_from = OlinkID, values_from = c("NPX")) %>% 
      column_to_rownames("STUDY_NUMBER")
    
    cor_matrix <- cor(data)
    p <- as.ggplot(pheatmap(cor_matrix, 
                            breaks = breaks, 
                            type = "full", 
                            order = "hclust", 
                            method = "color",
                            tl.pos = 'n', 
                            cluster_rows = F,
                            cluster_cols = F, 
                            main = measurement, 
                            legend = ))
    plot_list[[i]] <- p
    i <- i + 1
  } 
  
  # Arrange plots in a 4 by 3 grid using cowplot
  final_plot <- plot_grid(plotlist = plot_list)
  
  invisible(final_plot)
}


