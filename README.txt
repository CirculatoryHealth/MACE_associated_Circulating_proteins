# Circulating proteins associate with the risk of secondary major adverse cardiovascular events after carotid endarterectomy

Analysis code for identifying circulating (Olink) proteins associated with major adverse cardiovascular events (MACE), studies confounding risk factors, inferring their likely organ of origin, and evaluating how well they predict MACE.

**Author-scripts:** Floor van der Zalm
**Coautors manuscript:** Kristina Dimitrova, Joost K.R. Hoekstra, Noortje A.M. van den Dungen, Anna E. Spiering, Tania C. Roa, Peter Kastner, Dominique P.V. de Kleijn, Hester M. den Ruijter, Sander W. van der Laan, Charlotte Onland-Moret, Gerard Pasterkamp, Michal Mokry


## Overview
The analysis is split into R Markdown scripts that are run in order. Each script starts by sourcing the shared setup files and then often loads results from previous step.

| Step | Script | Purpose | Main outputs |
|------|--------|---------|--------------|
| 1.0 | `1.0_StatisticalAnalyses` | Univariable and multivariable Cox regression of each protein on MACE | `Cox_results_explore.RData` |
| 1.0 | `1.1_Analyses_potential_confouding` | Study condfounding risk factors in protein MACE associations  | heatmaps, density plots and intersection plot |
| 1.0 | `1.2_SexStratified_Analyses` | Univariable Cox regression analyses for MACE, sex statified | vulcano and forest plot |
| 2.0 | `2.0_PathwayAnlayses` | Pathway (gene set) enrichment on the ranked Cox results (GSEA with MSigDB or `gseGO`, set in `SettingsAnalysis.R`) | `gse`, `simplified.gse`, `dotplot.gse`, `treeplot.gse` |
| 3.0 | `3.0_OrganEnrichment.Rmd` | Organ-of-origin enrichment of MACE-associated proteins using GTEx expression | Forest plot, cnetplot, supplementary table, organ TPM matrix|
| 4.0 | `4.0_PredictionAnalyses.Rmd` | timeROC and machine-learning prediction of MACE | AUC results, ROC plots |

## Repository structure

```
<project root>/
├── SetupAnalyses/
│   ├── SetupLocations.R          # file paths (data, results, GTEx, mapping files) - in gitingnore
│   ├── TargetsAndRiskfactors.R   # outcome definitions, risk factors, non-standard protein names
│   └── SettingsAnalysis.R        # analysis settings (e.g. pathway method, alphas, timeROC settings)
├── <Functions>/                  # helper functions (e.g. Functions_PredictionAnalyses)
│   ├── Preprocessing.R         
│   ├── StatisticalAnayses.R   
|   ├── InteractionAnayses.R 
|   ├── PathwayAnayses.R 
│   └── PredictionAnalysis.R        
├── 1.0_Preprocessing.Rmd
├── 1.1_StatisticalAnalyses.Rmd
├── 1.2_SexStratified_Analyses.Rmd
├── 2.0_PathwayAnalyses.Rmd
├── 3.0_OrganEnrichment.Rmd
├── 4.0_PredictionAnalyses.Rmd
└── 
```
