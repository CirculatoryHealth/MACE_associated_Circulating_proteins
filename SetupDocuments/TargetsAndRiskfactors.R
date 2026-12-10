### setup targets and other factors used for subsequent analyses

targets <- c("timeMACE" = "ep_major_t_3years", "eventMACE" = "epmajor.3years")  # time first then event!!!                                          
time_period <- c(0, 3) 

# risk factors and outcomes to include, some may still be excluded due to missing values (set imputation_threshold)
# MACEcolumns <- c(timeMACE = "ep_major_t_3years", eventMACE = "epmajor.3years")  # columns used for mace definition 
riskfactors <- c("Age", "Sex", "BMI", "SmokerStatus", "AlcoholStatus", "systolic", 
                 "diastoli", "Hypertension1", "Diabetes", "creat", 
                 "GFR_MDRD", "HDL_final", "TC_final", "LDL_final",
                 "TG_final", "hb", "ht", "CAD_history", "Stroke_history", 
                 "PAOD", "Symptoms", "Med.statin.derived", names(targets))  

includedPatientData <- c("STUDY_NUMBER", "Artery_summary", riskfactors, names(targets))

