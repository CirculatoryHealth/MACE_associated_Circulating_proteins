# settings within the analysis 

### preprocessing settings
module <- getOption("current_module", default = "default")
if (module == "Preprocessing"){
  # panel selected for multiple measurements
  panel_multiple_measurements <- "Cardiometabolic"
  
  # exclude or impute missing target values
  strategy_missingness_targets <- "impute"
  
  # AE data processing 
  imputation_threshold <- 0.30                                                    # maximum fraction for imputation 
  imputation_seed <- 34890
  
  # Baseline characteristics and table 
  baseline_charateristics <- riskfactors
  baseline_stratify <- "eventMACE"
  abbreviations <- "POAD = Peripheral arterial occlusive disease, CAD = Coronary artery disease. eGFR = Glomular filtration rate based on MDRD formula."
  add_estimate <- TRUE
  
  # Explore olink processing 
  missing_threshold_olink <- 0.25
  assay_warn_threshold_olink.exp <- 0.10
} 

### settings statistical testing 
if (module == "StatisticalAnalyses" | module == "PathwayAnalysis"){
  
  ### multivariable models included in forest plot
  non.standard.protein.names <- data.frame(
    OlinkID = c("OID20344","OID20593","OID20721","OID21013","OID21327","OID21373","OID21406","OID30267","OID30990"), 
    UniProt = c("P59665", "Q29980_Q29983", "P12532", "P21217_Q11128", "P29459_P29460", "O15263", "P47929",  "Q9H3K6", "Q96QH8"),
    Assay = c("DEFA1_DEFA1B", "MICB_MICA", "CKMT1A_CKMT1B", "FUT3_FUT5", "IL12A_IL12B", "DEFB4A_DEFB4B", "LGALS7_LGALS7B", "BOLA2_BOLA2B", "SPACA5_SPACA5B")
  )

  if (module == "StatisticalAnalyses"){
    
    riskfactors_in_analysis <- c("Age", "Sex", "SmokerStatus", "Hypertension1", 
                                 "Diabetes", "GFR_MDRD", "HDL_final", "TC_final", 
                                 "hb", "CAD_history", "PAOD")
    
    # variables statistical models tested in Explore dataset
    models <- list(
      "univariable model" = c(), 
      "Age" = c("Age"), 
      "Sex" = c("Sex"), 
      "SmokerStatus" = c("SmokerStatus"), 
      "Hypertension" = c("Hypertension1"), 
      "Diabetes" = c("Diabetes"), 
      "eGFR" = c("GFR_MDRD"), 
      "HDL" = c("HDL_final"), 
      "Total cholesterol" = c("TC_final"), 
      "Hemoglobin" = c("hb"), 
      "CAD_history" = c("CAD_history"), 
      "PAOD" = c("PAOD"), 
      "multivariable model" = riskfactors_in_analysis
    )
    
    # Cox regression analyses 
    multiple_test_method <- "BH"
    
    # Variables statistical models tested in the CVD23 and CM datasets 
    models_validation <- list(
      "univariable model" = c()
    )
    
    
    # Setting for printing forest plots 
    # figure 2; selection of top proteins 
    multivariable_models_print <- c("univariable model", "multivariable model")
    n_print_forest <- 30
    order_by_forest <- 'P.value - multivariable model'
    multivariable_models_colors <- c("#F32323", "#5FABEF") # "#9110D4", "#FBDE7B", "#333028"
    
    # making heatmaps 
    heatmap_setting <- list(
      univariable_p_top = list(
        color_by = 'P.value',
        columns = paste("P.value -", c("univariable model", "Hypertension",  "SmokerStatus", "CAD_history",
                                       "Sex", "Age", "HDL", "PAOD", "Hemoglobin", "Diabetes", "Total cholesterol", "eGFR")),
        n_top = 30, 
        order_top_col = "P.value - univariable model", 
        signif_col = "P.value.adjusted - univariable model", 
        signif_val = 0.05, 
        print_rownames = TRUE, 
        p_val_asterix = TRUE, 
        height = 4
      ), 
      univariable_p_all_signif = list(
        color_by = 'P.value',
        columns = paste("P.value -", c("univariable model", "Hypertension",  "SmokerStatus", "CAD_history",
                                       "Sex", "Age", "HDL", "PAOD","Hemoglobin", "Diabetes", "Total cholesterol", "eGFR")),
        n_top = NA, 
        order_top_col = "P.value - univariable model", 
        signif_col = "P.value.adjusted - univariable model", 
        signif_val = 0.05, 
        print_rownames = FALSE, 
        p_val_asterix = FALSE, 
        height = 8
      ),
      univariable_HR_top = list(
        color_by = 'Hazard.Ratio',
        columns = paste("Hazard.Ratio -", c("univariable model", "Hypertension", "SmokerStatus", "CAD_history", 
                                            "Sex", "Age", "HDL", "PAOD", "Hemoglobin", "Diabetes", "Total cholesterol", "eGFR")),
        n_top = 30,
        order_top_col = "P.value - univariable model",
        signif_col = "P.value.adjusted - univariable model",
        signif_val = 0.05,
        print_rownames = TRUE,
        p_val_asterix = FALSE, 
        height = 4
      ),
      univariable_HR_all_signif = list(
        color_by = 'Hazard.Ratio',
        columns = paste("Hazard.Ratio -", c("univariable model", "Hypertension", "SmokerStatus", "CAD_history",
                                            "Sex", "Age", "HDL","PAOD", "Hemoglobin", "Diabetes", "Total cholesterol", "eGFR")),  # columns also determines the order
        n_top = NA,
        order_top_col = "P.value - univariable model",
        signif_col = "P.value.adjusted - univariable model",
        signif_val = 0.05,
        print_rownames = FALSE,
        p_val_asterix = FALSE, 
        height = 8
      )
    )
    
    # making beta shift plots 
    filter_col <- "P.value.adjusted - univariable model"
    filter_below <- 0.05
    col_compare_shift <- "Beta - univariable model"
    beta_shift_riskfactors <- c("CAD_history", "Hypertension", "SmokerStatus",
                                "Sex", "Age", "HDL","PAOD", "Hemoglobin",
                                "Diabetes", "Total cholesterol", "eGFR")
    ylim_values = c(0.4, 0.3, rep(0.2, 10))
    
    # corrplot - also uses filter_col and filter_below
    dataset_corrplot <- "Explore"
    
  } else if (module == "PathwayAnalysis"){
    
    ### pathway analysis 
    GSEA_technique <- "gseGO"                                                       # str: "GSEA" or "gseGO" - basic GSEA is executed or a more elaborate gseGO with simplification and plots
    msigdbr_subcollection <- c("GO:BP")                                             # GSEA dataset
    methods_genelist_rank <- "estimate"                                             # select "estimate" or "p.value_with_signs" - which is the -log(p.value) - with negative signs
    source_gene_list <- "univariable"                                               # select "univariable" or "multivariable" - to select the results used to create the geneList from
    model_gene_list <- ifelse(source_gene_list == "univariable", NA, "model 1: Age & Sex & Creatinine") # if source_gene_list != univariable - pick a tested model here
    core_enrichment_similarity <- F                                                 # make a heatmap of the similarity of core enrichment genes within significant pathways
    message("calculating the core set entichment similarity takes a substantial amount of time. \n To speed up the code make this logical FALSE" )
  }
}

if (module == "PredictionAnalyses"){
  # timeROC analysis
  dataset_timeROC <- "Explore"
  time_points <- c(2.99)  # end-time to calculate towards
  riskfactors_in_analysis <- c("Age", "Sex", "SmokerStatus", "Hypertension1", 
                               "Diabetes", "GFR_MDRD", "HDL_final", "TC_final", 
                               "hb", "CAD_history", "PAOD")
  
  # select proteins to analyse
  filter_col <- "P.value.adjusted - univariable model"
  filter_below <- 0.05 
  # n proteins to print 
  n_top <- 34                                                                    
  
  # prediction Modelling 
  dataset_prediction <- "Explore"
  # Define alpha values to test
  alphas <- seq(0, 1, by = 0.1)
  # smoker status 1 is added as a dummy variable
  riskfactors_in_prediction <- c("Age", "Sex", "SmokerStatus", "Hypertension1", 
                                 "Diabetes", "GFR_MDRD", "HDL_final", "TC_final", 
                                 "hb", "CAD_history", "PAOD", "SmokerStatus1")
  
  
  ### currently done in Rmd file:
  # Define the variable sets - 5 different input options will be used in order to find the best performing model
  # is filled within the .rmd as data on significance is accessible there 
  
  # IMPORTANT: The Predict function is designed to let you decide where to input the risk factors. 
  # Currently, all 5 options are giving the proteins only to the glmnet function, 
  # which selects features (this is done to prevent glmnet from choosing a protein which acts as a proxy for a risk factor).
  # for the risk factor only option the glm does not reduce anything though
  # Then, the risk factors are given to the tree models.
  
}

if (module %in% c("EnrichedOrganAnalysis", "EnrichedGeneticsAnalysis")){
  sheet <- "ST2"
  non.standard.protein.names <- data.frame(
    OlinkID = c("OID20344","OID20593","OID20721","OID21013","OID21327","OID21373","OID21406","OID30267","OID30990"), 
    UniProt = c("P59665", "Q29980_Q29983", "P12532", "P21217_Q11128", "P29459_P29460", "O15263", "P47929",  "Q9H3K6", "Q96QH8"),
    Assay = c("DEFA1_DEFA1B", "MICB_MICA", "CKMT1A_CKMT1B", "FUT3_FUT5", "IL12A_IL12B", "DEFB4A_DEFB4B", "LGALS7_LGALS7B", "BOLA2_BOLA2B", "SPACA5_SPACA5B")
  )
}
