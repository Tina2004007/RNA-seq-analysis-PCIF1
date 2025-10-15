library(tximport)
library(edgeR)
library(openxlsx)
### TXIMPORT
setwd("/Users/tinarabbani/Desktop/PCIF/newfiles/sal_quant")
dir_in = "/Users/tinarabbani/Desktop/PCIF/newfiles/sal_quant/"
subdirs = list.files(dir_in)
subdirs
sam_path = paste0(dir_in,subdirs,'/quant.sf')
sam_path
tx2gene=read.delim('/Users/tinarabbani/Desktop/PCIF/SALMON/index/tx2gene.txt')

#txi.salmon <- tximport(sam_path, type = "salmon", txOut=TRUE)
txi.salmon <- tximport(sam_path, type = "salmon", tx2gene = tx2gene)
head(txi.salmon$counts)

sample<- c("shPCIF1_1_1_S138_L006", "shPCIF1_1_2_S139_L006", "shPCIF1_1_3_S140_L006", 
           "shPCIF1_2_1_S141_L006", "shPCIF1_2_2_S142_L006", "shPCIF1_2_3_S143_L006", 
           "shSCR_1_rep_S85_L008_", "shSCR_2_S136_L006", "shSCR_3_S137_L006")

colnames(txi.salmon$abundance) = sample
colnames(txi.salmon$counts) = sample
colnames(txi.salmon$length) = sample

### METADATA

sample<- c("shPCIF1_1_1_S138_L006", "shPCIF1_1_2_S139_L006", "shPCIF1_1_3_S140_L006", 
           "shPCIF1_2_1_S141_L006", "shPCIF1_2_2_S142_L006", "shPCIF1_2_3_S143_L006", 
           "shSCR_1_rep_S85_L008_", "shSCR_2_S136_L006", "shSCR_3_S137_L006")
condition<-rep(c("PCIF1_1", "PCIF1_2", "shSCR"), each = 3)
replicates<-c("1", "2", "3", "1", "2", "3", "1", "2", "3")

metadata<-data.frame(row.names=sample, Condition=condition, Replicates=replicates)


### BUILD DGElist

cts <- txi.salmon$counts

normMat <- txi.salmon$length

### SCALE FACTOR BY LENGTH
normMat <- normMat/exp(rowMeans(log(normMat)))

### SCALE FACTOR BY RNA COMPOSITION

normCts <- cts/normMat

#effective library size

eff.lib <- calcNormFactors(normCts) * colSums(normCts)
normMat <- sweep(normMat, 2, eff.lib, "*")
normMat <- log(normMat)

# Creating a DGEList object for use in edgeR.

y <- DGEList(cts)
y <- scaleOffset(y, normMat)
dim(y)

design <- model.matrix(~0+Condition, data = metadata)
keep <- filterByExpr(y, design)
table(keep)
y <- y[keep, ]
dim(y)
norm_cpms <- edgeR::cpm(y, offset = y$offset, log = FALSE)
dim(norm_cpms)

# EXPLORATORT ANALYSIS ----------------------------------------------------
###dispersion
plotMDS(log2(norm_cpms+1))
y = estimateDisp(y)
plotBCV(y)
fit <- glmQLFit(y, design)

###PCA
plotPCA <- function(exp_table, metadata) {
  conditions <- metadata$Condition
  unique_conditions <- unique(conditions)
  condition_colors <- setNames(rainbow(length(unique_conditions)), unique_conditions)
  sample_colors <- condition_colors[conditions]
  
  # PCA
  data <- exp_table[, ]
  pca_data <- prcomp(t(data), scale. = TRUE)
  
  # Variance explained
  var_explained <- (pca_data$sdev^2) / sum(pca_data$sdev^2) * 100
  x_lab <- paste0("PC1 (", round(var_explained[1], 2), "%)")
  y_lab <- paste0("PC2 (", round(var_explained[2], 2), "%)")
  
  # Save current graphics parameters
  op <- par(no.readonly = TRUE)
  
  # Greatly expand margins to accommodate long names
  par(mar = c(10, 6, 4, 6) + 0.1)
  
  # Expand plot limits to make room for labels
  x_range <- range(pca_data$x[,1])
  y_range <- range(pca_data$x[,2])
  xlim <- c(x_range[1] - 0.15 * diff(x_range), x_range[2] + 0.15 * diff(x_range))
  ylim <- c(y_range[1] - 0.15 * diff(y_range), y_range[2] + 0.15 * diff(y_range))
  
  # Plot PCA
  plot(pca_data$x[,1], pca_data$x[,2], pch = 20, col = sample_colors,
       xlab = x_lab, ylab = y_lab, main = "PCA Plot",
       xlim = xlim, ylim = ylim, cex.axis = 0.9, cex.lab = 1, cex.main = 1.1)
  
  # Add sample labels with smaller font size and slight offset
  text(pca_data$x[,1], pca_data$x[,2], labels = rownames(pca_data$x),
       col = sample_colors, pos = 3, cex = 0.7, offset = 0.6)
  
  # Legend
  legend("bottomleft", legend = unique_conditions, col = condition_colors,
         pch = 20, cex = 0.8, bty = "n")
  
  # Reset graphics parameters
  par(op)
}
plotPCA(norm_cpms,metadata)
dim(norm_cpms)

###PCA OLD VS NEW sample 135

#METADATA (refined for old vs. new samples)
sample <- c("shPCIF1_1_1_S138_L006", "shPCIF1_1_2_S139_L006", "shPCIF1_1_3_S140_L006", 
            "shPCIF1_2_1_S141_L006", "shPCIF1_2_2_S142_L006", "shPCIF1_2_3_S143_L006", 
            "shSCR_1_rep_S85_L008_", "shSCR_2_S136_L006", "shSCR_3_S137_L006", "shSCR_1_S135_L006")

condition <- c(rep(c("PCIF1_1", "PCIF1_2", "shSCR"), each = 3), "shSCR*")

replicates <- c(rep(1:3, 3), 1)

metadata <- data.frame(
  row.names = sample,
  Condition = condition,
  Replicates = replicates
)

#COLLECT CPMS(norm cpms + old sample cpm)

norm_cpms_all <- merge(norm_cpms_old, norm_cpms, by = 0 , all = TRUE)
dim(norm_cpms_all)
norm_cpms_sel <- norm_cpms_all[,c(1:10,17)]
rownames(norm_cpms_sel) <- norm_cpms_sel$Row.names
norm_cpms_sel$Row.names <- NULL
colnames(norm_cpms_sel)<-c("shPCIF1_1_1_S138_L006", "shPCIF1_1_2_S139_L006", "shPCIF1_1_3_S140_L006", 
                           "shPCIF1_2_1_S141_L006", "shPCIF1_2_2_S142_L006", "shPCIF1_2_3_S143_L006", 
                           "shSCR_1_rep_S85_L008_", "shSCR_2_S136_L006", "shSCR_3_S137_L006", "shSCR_1_S135_L006")
#SCALING

norm_cpms_sel[norm_cpms_sel < 0] <- 0  # clamp negatives to zero
logcounts <- log2(norm_cpms_sel + 1)
logcounts <- as.matrix(logcounts)
mat <- t(logcounts)
vars <- apply(mat, 2, var, na.rm = TRUE)
mat <- mat[, vars > 0 & !is.na(vars)]
mat[!is.finite(mat)] <- 0
ScNormCts <- scale(mat)
PCA <- prcomp(ScNormCts, center = TRUE, scale. = TRUE)

#PLOTTING

plotPCA(PCA, metadata, colour = 'Condition')


# DIFFERNTIAL EXP ANALYSIS ------------------------------------------------
my.contrasts <- makeContrasts(SH1vsSCR=ConditionPCIF1_1 - ConditionshSCR,
                              SH2vsSCR=ConditionPCIF1_2 - ConditionshSCR,
                              levels=design)


qlf_1 <- glmQLFTest(fit, contrast=my.contrasts[,"SH1vsSCR"])                                
qlf_2 <- glmQLFTest(fit, contrast=my.contrasts[,"SH2vsSCR"])                                


dge_results_1=topTags(qlf_1,n = length(row.names(y$counts)))
dge_results_2=topTags(qlf_2,n = length(row.names(y$counts)))
dge_results_1=dge_results_1$table
dge_results_2=dge_results_2$table
dim(dge_results_1)
dim(dge_results_2)
dim(dge_results_1[dge_results_1$FDR < 0.05,])
dim(dge_results_2[dge_results_2$FDR < 0.05,])

condition1 = row.names(metadata[metadata$Condition=='shSCR',])
condition2 = row.names(metadata[metadata$Condition=='PCIF1_1',])
condition3 = row.names(metadata[metadata$Condition=='PCIF1_2',])

merged_df1 = merge.data.frame(dge_results_1,norm_cpms[,c(condition1,condition2)],by.x=0,by.y=0)

merged_df1$SCR<- rowMeans(merged_df1[,condition1])
merged_df1$shPCIF1<- rowMeans(merged_df1[,condition2])

merged_df1[merged_df1$FDR < 0.05,c("logFC",'FDR','SCR','shPCIF1')]
dim(merged_df1)


#dge2
#dge2
merged_df2 = merge.data.frame(dge_results_2,norm_cpms[,c(condition1,condition3)],by.x=0,by.y=0)

merged_df2$SCR<- rowMeans(merged_df2[,condition1])
merged_df2$shPCIF2<- rowMeans(merged_df2[,condition3])

merged_df2[merged_df2$FDR < 0.05,c("logFC",'FDR','SCR','shPCIF2')]
dim(merged_df2)



# VOLACNO PLOT ------------------------------------------------------------
library(ggplot2)
plotVOL <- function(dge_results, plot_title = "Volcano Plot") {
  # Classify genes
  dge_results$DEAnalysis <- "INVARIANT"
  dge_results$DEAnalysis[dge_results$logFC >= 0 & dge_results$FDR < 0.05] <- "UP"
  dge_results$DEAnalysis[dge_results$logFC <= -0 & dge_results$FDR < 0.05] <- "DOWN"
  
  # Prepare data for plotting
  dge_results$log10padj <- -log10(dge_results$FDR)
  
  # Plot
  volcano_plot <- ggplot(data = dge_results, aes(x = logFC, y = log10padj, col = DEAnalysis)) + 
    geom_point() +
    geom_vline(xintercept = c(-0.59, 0.59), col = "black", linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), col = "black", linetype = "dashed") +
    xlim(-4, 4) +
    ylim(0, 10) +
    scale_colour_manual(values = c("DOWN" = "navy", "UP" = "goldenrod3", "INVARIANT" = "grey")) +
    labs(title = plot_title, x = "log2 Fold Change", y = "-log10 FDR") +
    theme_classic()
  
  return(volcano_plot)
}
###VOLCAN0 DGE2
plotVOL(dge_results_1, "SH1 vs SCR Volcano Plot")

###VOLCAN0 DGE2
plotVOL(dge_results_2, "SH2 vs SCR Volcano Plot")
