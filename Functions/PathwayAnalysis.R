# functions used for pathway analysis 

### libraries 
library(org.Hs.eg.db)     # version 3.21.0
library(GOSemSim)         # version 2.34.0
library(enrichplot)       # version 1.28.4
library(clusterProfiler)  # version 4.16.0

# functions used for analysis 
import_msigdb <- function(species = "Homo sapiens", msigdbr_collection = "C5", msigdbr_subcollection = c("GO:BP", "GO:CC", "GO:MF")){
  # import msigdb  
  msig_df <- msigdbr::msigdbr(species = species, collection = msigdbr_collection) %>% 
    filter(gs_subcollection %in% msigdbr_subcollection) %>%
    dplyr::select(gs_name, gene_symbol, ensembl_gene)
  
  message("This function did not use olink vingette for execution, as such datasets have not been additionally checked for: \n duplicate uniprots, missing LOD values, QC_warnings and repreated IDs. \n These charateristics should all have been checked in previous preprocessing steps")
  
  return(msig_df)
}

import_semData <- function(org.Hs.eg.db, ontology = "BP"){
  semData <- godata(annoDb = org.Hs.eg.db, 
                    ont = ontology, 
                    keytype = "SYMBOL", 
                    computeIC = FALSE)
  return(semData)
}

create_geneList <- function(test_results, rank_by = "estimate") {
  
  # on which column to rank
  if (unique(test_results$test) == "spearman") {
    test_results <- test_results %>%
      dplyr::rename(estimate = rho)
  } else if (unique(test_results$test) == "ANOVA") {
    test_results <- test_results %>%
      dplyr::rename(estimate = coef)
  } else if (unique(test_results$test) %in% c("glm - binomial", "beta regression", "glm - quasibinomial")){
    # this data should be pre-filtered to contain the results form only a single model 
    test_results <- test_results %>%
      dplyr::rename(estimate = dplyr::starts_with("Odds.Ratio")) %>%
      dplyr::rename(P.value = dplyr::starts_with("P.value ")) %>%
      mutate(estimate = log(estimate))
  } else if (unique(test_results$test) == "cox regression") {
    test_results <- test_results %>%
      dplyr::rename(estimate = dplyr::starts_with("Hazard.Ratio")) %>%
      dplyr::rename(P.value = dplyr::starts_with("P.value ")) %>%
      mutate(estimate = log(estimate))
  }
  
  # make a geneList 
  if (tolower(rank_by) == "estimate") {
    geneList <- test_results$estimate
  } 
  
  else if (tolower(rank_by) == "p.value_with_signs") {
    geneList <- sign(test_results$estimate)*(-log10(test_results$P.value))
  }
  
  else {
    warning("method of ranking the gene list mentioned was not among the options.
            The options were: estimate or p.value_with_signs")
  }
  
  names(geneList) <- test_results$UniProt
  geneList <- sort(geneList, decreasing = T)
 
  return(geneList)
}

execute_GSEA <- function(geneList, msig_df, pvalueCutoff = 0.05, seed = 10342){
  # Execute GSEA 
  result.GSEA <- clusterProfiler::GSEA(geneList = geneList, 
                                       TERM2GENE = msig_df, 
                                       pvalueCutoff = pvalueCutoff, 
                                       minGSSize = 5,
                                       maxGSSize = 500,
                                       nPermSimple = 50000, 
                                       seed = seed)
  result.GSEA <- result.GSEA@result  # ch to to only store the result data frame 
  
  return(result.GSEA)
}

execute_gseGO <- function(geneList, semData, cutoff_simplify = 0.7, core_enrichment_similarity = F, seed = 10342, pvalueCutoff = 0.05, GO_set = "BP"){
  # Execute pathway analysis with gseGO 
  set.seed(seed)
  
  results.gse <- clusterProfiler::gseGO(geneList = geneList,
                                        OrgDb = org.Hs.eg.db,
                                        minGSSize = 5,
                                        maxGSSize = 500,
                                        ont = GO_set,
                                        keyType = "UNIPROT",
                                        by = "fgsea", 
                                        seed = TRUE, 
                                        pvalueCutoff = pvalueCutoff)
  
  simplified.gse <- simplify(results.gse, 
                             cutoff = cutoff_simplify,
                             by = "p.adjust", 
                             select_fun = min,
                             measure = "Wang",
                             semData = semData)
  
  n_pathways <- dim(simplified.gse@result)[1]
  
  if (n_pathways == 0){
    results <- c("no significant pathways found")
  }
  else if (n_pathways == 1){
    message("A single pathway was found - result is return no plots were made")
    results <- list("simplified.gse" = simplified.gse)
  } else {
    n_cluster <- ifelse(n_pathways < 5, 2, 5)
    # further explore similarity between pathways 
    treeplot <- treeplot(pairwise_termsim(simplified.gse), 
                         showCategory = n_pathways, 
                         label_format = 50, 
                         fontsize = 3, 
                         cluster.params = list(label_words_n = 6,  
                                               n = n_cluster)) + 
      theme(legend.position = "none") 
    #+ 
     # set_enrichplot_color(type='fill', colors=c("red", "blue"))
    
    # use treeplot order to inform order in other graphs
    order_treeplot <- treeplot %>% 
      dplyr::filter(isTip == TRUE) %>% 
      dplyr::select(y, label) %>% 
      dplyr::rename("order_treeplot" = y) %>% 
      dplyr::rename("Description" = label)
    
    simplified.gse@result <- simplified.gse@result %>% 
      left_join(order_treeplot, by = 'Description') %>% 
      arrange(desc(order_treeplot))
    
    similarity_pathways <- mgoSim(simplified.gse@result$ID, 
                                  simplified.gse@result$ID, 
                                  semData=semData, measure="Wang", 
                                  combine=NULL)
    heatmap_GO.similarity <- pheatmap(similarity_pathways, 
                                      cluster_rows = FALSE,
                                      cluster_cols = FALSE, 
                                      show_colnames = FALSE, 
                                      cutree_rows = TRUE,
                                      cutree_cols = TRUE, 
                                      breaks = seq(0, 1, length.out = 101))
    
    # make dotplot with same order as treeplot 
    dotplot <- dotplot(simplified.gse, 
                       orderBy = "order_treeplot", 
                       font.size = 10,
                       showCategory = n_pathways,
                       label_format = 80,
                       split = ".sign") + 
      facet_grid(. ~ .sign) + 
      theme(legend.position = "bottom") + 
      set_enrichplot_color(type='fill', colors=c("red", "blue"))
    
    # make heatplot of the similarity between proteins 
    rownames(simplified.gse@result) <- simplified.gse@result$ID
    heatplot <- enrichplot::heatplot(simplified.gse,
                                     foldChange = geneList,
                                     showCategory = n_pathways,
                                     label_format = 80)   # Optional: named vector of gene stats (e.g., logFC)
    
    results <- list("simplified.gse" = simplified.gse@result, 
                    "treeplot.gse" = treeplot, 
                    "dotplot.gse" = dotplot, 
                    "heatmap_GO.similarity.gse" = heatmap_GO.similarity, 
                    "heatplot.gse" = heatplot, 
                    "gse" = results.gse@result)
    
    
    # Similarity between core_enrichment genes 
    if (core_enrichment_similarity == T){
      cluster_list <- simplified.gse@result %>% 
        arrange(desc(order_treeplot)) %>% 
        dplyr::pull(core_enrichment)
      cluster_list <- list(str_split(cluster_list, "/"))[[1]]
      names(cluster_list) <- simplified.gse@result %>% 
        arrange(desc(order_treeplot)) %>% 
        dplyr::pull(ID)  
      
      similarity_core.enrichment <- GOSemSim::mclusterSim(cluster_list, 
                                                          semData = semData, 
                                                          measure = "Wang")
      
      heatmap_GO.similarity_core.enrichment <- pheatmap(similarity_core.enrichment, 
                                                        cluster_rows = FALSE,
                                                        cluster_cols = FALSE, 
                                                        show_colnames = FALSE, 
                                                        cutree_rows = TRUE,
                                                        cutree_cols = TRUE, 
                                                        breaks = seq(0, 1, length.out = 101))
      
      results[["heatmap_GO.similarity_core.enrichment.gse"]] <- heatmap_GO.similarity_core.enrichment
    }
  } 
  return(results)
}

execute_pathway_analysis <- function(test_result, non.standard.protein.names, assays_in_dataset, GSEA_technique, core_enrichment_similarity = F, pvalueCutoff = 0.05, GO_set = "BP"){
  test_results <- test_results %>%
    separate(protein, into = c("OlinkID", "UniProt", "Assay"), remove = FALSE, sep = "_") %>%
    left_join(non.standard.protein.names, by = "OlinkID", suffix = c("", ".corrected")) %>%
    mutate(
      UniProt = coalesce(UniProt.corrected, UniProt),
      Assay   = coalesce(Assay.corrected, Assay)
    ) %>%
    dplyr::select(-ends_with(".corrected"))
  
  # check for assays with unknown gene_symbol 
  if(length(setdiff(test_results$Assay, assays_in_dataset) != 0)) {
    message(paste0(length(setdiff(test_results$Assay, assays_in_dataset)),
                   " assays are not found in the database. We use Uniprot labels instead"))
  }
  
  geneList <- create_geneList(test_results, methods_genelist_rank)
  
  # execute gene set enrichment analysis 
  if (GSEA_technique == "GSEA"){
    results <- execute_GSEA(geneList, msig_df)
  } 
  else if (GSEA_technique == "gseGO"){
    results <- execute_gseGO(
      geneList, 
      semData, 
      core_enrichment_similarity = core_enrichment_similarity, 
      pvalueCutoff = pvalueCutoff, 
      GO_set = GO_set)
  }
  
  return(results)
}

store_gseGO_results <- function(Analyse, dataset, target, strat_level, group, results, core_enrichment_similarity = F){
  # this functions helps with storing stratified go results - and keep the code clean
  
  if (is.null(group)) {
    Analyse[[dataset]][["Simplified.gse"]][[target]][[strat_level]] <- results$simplified.gse
    Analyse[[dataset]][["Plots"]][["Treeplot.gse"]][[target]][[strat_level]] <- results$treeplot.gse
    Analyse[[dataset]][["Plots"]][["Dotplot.gse"]][[target]][[strat_level]] <- results$dotplot.gse
    Analyse[[dataset]][["Plots"]][["Heatmap_GO.similarity.gse"]][[target]][[strat_level]] <- results$heatmap_GO.similarity.gse
    Analyse[[dataset]][["Plots"]][["Heatplot.gse"]][[target]][[strat_level]] <- results$heatplot.gse
    Analyse[[dataset]][["gse"]][[target]][[strat_level]] <- results$gse
    if (core_enrichment_similarity == T){
      Analyse[[dataset]][["Plots"]][["heatmap_GO.similarity_core.enrichment.gse"]][[target]][[strat_level]] <- results[["heatmap_GO.similarity_core.enrichment.gse"]]
    }
  } 
  
  else {
    Analyse[[dataset]][["Simplified.gse"]][[target]][[strat_level]][[group]] <- results$simplified.gse
    Analyse[[dataset]][["Plots"]][["Treeplot.gse"]][[target]][[strat_level]][[group]] <- results$treeplot.gse
    Analyse[[dataset]][["Plots"]][["Dotplot.gse"]][[target]][[strat_level]][[group]] <- results$dotplot.gse
    Analyse[[dataset]][["Plots"]][["Heatmap_GO.similarity.gse"]][[target]][[strat_level]][[group]] <- results$heatmap_GO.similarity.gse
    Analyse[[dataset]][["Plots"]][["Heatplot.gse"]][[target]][[strat_level]][[group]] <- results$heatplot.gse
    Analyse[[dataset]][["gse"]][[target]][[strat_level]][[group]] <- results$gse
    if (core_enrichment_similarity == T){
      Analyse[[dataset]][["Plots"]][["heatmap_GO.similarity_core.enrichment.gse"]][[target]][[strat_level]] <- results[["heatmap_GO.similarity_core.enrichment.gse"]]
    }
  }
  
  return(Analyse)
}
