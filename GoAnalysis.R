library(ggplot2)
library(WebGestaltR)
outputDirectory <- "/Users/tinarabbani/Desktop/PCIF/finalGO/"

# ORA ---------------------------------------------------------------------
###UP
background_union<-unique(row.names(dge_results_2),row.names(dge_results_1))
name_test_group <- "commonUp"
UPfile <- paste0(outputDirectory,name_test_group,".txt")
write.table(comUP, file = UPfile, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

Bkgfile <- paste0(outputDirectory,"commonBkg.txt")
write.table(background_union, file = Bkgfile, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

###FILTERING

WebGestaltR( sigMethod = "top",
             topThr = 50,
             enrichMethod = "ORA",                  
             organism = "hsapiens",                  
             enrichDatabase = "geneontology_Biological_Process_noRedundant",        
             interestGeneFile = UPfile,            
             interestGeneType = "ensembl_gene_id",        
             referenceGeneFile = Bkgfile,            
             referenceGeneType = "ensembl_gene_id",       
             isOutput = TRUE,                        
             outputDirectory = outputDirectory,      
             projectName = name_test_group                     
)



###BAR PLOT(UP)
##enrichment results
outputDirectory
EnrichResUp=read.delim(paste0(outputDirectory,"Project_",name_test_group,"/enrichment_results_",name_test_group,".txt"))
Filtered=EnrichResUp[EnrichResUp$overlap>5 & EnrichResUp$pValue<0.05,]
Filtered$FDR <- round(Filtered$FDR, 3)
Filtered$description <- reorder(Filtered$description, Filtered$enrichmentRatio)

#colour based on FDR
unique_p <- sort(unique(Filtered$pValue))
gold_to_navy_muted_gradient <- colorRampPalette(c("blue3", "midnightblue"))(length(unique_p))
bar_colors <- gold_to_navy_muted_gradient[match(Filtered$pValue, unique_p)]

par(mar = c(5, 14, 3, 0.5))
barplot(
  Filtered$enrichmentRatio ~ Filtered$description,
  main = "Common Up Regulated Genes",
  horiz = TRUE,
  col = bar_colors,
  las = 1,
  xlab = "EnrichRatio",
  ylab = " ",
  cex.names = 0.8
)

###DOWN
background_union<-unique(row.names(dge_results_2),row.names(dge_results_1))
name_test_group <- "commonDown"
DOWNfile <- paste0(outputDirectory,name_test_group,".txt")
write.table(comDOWN, file = DOWNfile, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

Bkgfile <- paste0(outputDirectory,"commonBkg.txt")
write.table(background_union, file = Bkgfile, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

###FILTERING

WebGestaltR( sigMethod = "top",
             topThr = 50,
             enrichMethod = "ORA",                  
             organism = "hsapiens",                  
             enrichDatabase = "geneontology_Biological_Process_noRedundant",        
             interestGeneFile = DOWNfile,            
             interestGeneType = "ensembl_gene_id",        
             referenceGeneFile = Bkgfile,            
             referenceGeneType = "ensembl_gene_id",       
             isOutput = TRUE,                        
             outputDirectory = outputDirectory,      
             projectName = name_test_group                     
)

###BAR PLOT(DOWN)

#enrichment results
EnrichResDown=read.delim(paste0(outputDirectory,"Project_",name_test_group,"/enrichment_results_",name_test_group,".txt"))
Filtered=EnrichResDown[EnrichResDown$overlap>5 & EnrichResDown$pValue<0.05,]
Filtered$FDR <- round(Filtered$FDR, 5)
Filtered$description <- reorder(Filtered$description, Filtered$enrichmentRatio)

#color based on FDR
rose_to_navy_muted_gradient <- colorRampPalette(c("blue", "navy"))(100)
unique_p <- sort(unique(Filtered$p))
bar_colors <- rose_to_navy_muted_gradient[match(Filtered$FDR, unique_fdr)]

par(mar = c(5, 14, 3, 0.5))
barplot(
  Filtered$enrichmentRatio ~ Filtered$description,
  main = "Common Down Regulated Genes",
  horiz = TRUE,
  col = bar_colors,
  las = 1,
  xlab = "EnrichRatio",
  ylab = " ",
  cex.names = 0.8
)

