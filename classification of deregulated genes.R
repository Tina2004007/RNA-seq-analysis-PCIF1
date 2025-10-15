
# CLASSIFICATION of deregulated genes -------------------------------------
###logFC 0 & -0
dge_results_1$DEAnalysis <- "INVARIANT"
dge_results_1$DEAnalysis[dge_results_1$logFC >= 0 & dge_results_1$FDR < 0.05] <- "UP"
dge_results_1$DEAnalysis[dge_results_1$logFC <= -0 & dge_results_1$FDR < 0.05] <- "DOWN"
table(dge_results_1$DEAnalysis)
dge1_sig <- dge_results_1[dge_results_1$DEAnalysis %in% c("UP","DOWN"), ]


dge_results_2$DEAnalysis <- "INVARIANT"
dge_results_2$DEAnalysis[dge_results_2$logFC >= 0 & dge_results_2$FDR < 0.05] <- "UP"
dge_results_2$DEAnalysis[dge_results_2$logFC <= -0 & dge_results_2$FDR < 0.05] <- "DOWN"
table(dge_results_2$DEAnalysis)
dge2_sig <- dge_results_2[dge_results_2$DEAnalysis %in% c("UP","DOWN"), ]


barplot(table(dge1_sig$DEAnalysis),
        col = c("midnightblue", "burlywood3"),
        main = "DGE1 Summary",
        ylab = "Number of Genes",
        xlab = "DE-regulated Genes")

barplot(table(dge2_sig$DEAnalysis),
        col = c("midnightblue", "burlywood3"),
        main = "DGE2 Summary",
        ylab = "Number of Genes",
        xlab = "DE-regulated Genes")

# Venn diagram ------------------------------------------------------------
library(VennDiagram)
library(futile.logger)
library(grid)
###UP
dge1_UP<-subset(dge_results_1, DEAnalysis == "UP")
dim(dge1_UP)
dge2_UP<-subset(dge_results_2, DEAnalysis == "UP")
dim(dge2_UP)
length(intersect(rownames(dge1_UP), rownames(dge2_UP)))
# Ensure rownames are the gene IDs
genes1 <- rownames(dge1_UP)
length(genes1)
genes2 <- rownames(dge2_UP)
length(genes2)

# Calculate overlap
overlap_count <- length(intersect(genes1, genes2))
union_count <- length(union(genes1, genes2))
overlap_percent <- round((overlap_count / union_count) * 100, 1)  

#Venn diagram
venn.plot <- draw.pairwise.venn(
  area1 = length(genes1),
  area2 = length(genes2),
  cross.area = overlap_count,
  category = c("PCIF1-1 UP", "PCIF1-2 UP"),
  fill = c("steelblue4", "burlywood3"),
  lty = "blank",
  cex = 2,
  cat.cex = 1.5,
  cat.pos = c(-20, 20),
  )
grid.text("30.6%", x = 0.5, y = 0.9, gp = gpar(col="black", fontsize=16))

G
###DOWN
dge1_down<-subset(dge_results_1, DEAnalysis == "DOWN")
dim(dge1_down)
dge2_down<-subset(dge_results_2, DEAnalysis == "DOWN")
dim(dge2_down)
length(intersect(rownames(dge1_down), rownames(dge2_down)))
# Ensure rownames are the gene IDs
genes1 <- rownames(dge1_down)
length(genes1)
genes2 <- rownames(dge2_down)
length(genes2)
#Calculate overlap
overlap_count <- length(intersect(genes1, genes2))
union_count <- length(union(genes1, genes2))
overlap_percent <- round((overlap_count / union_count) * 100, 1)
#plot
venn.plot <- draw.pairwise.venn(
  area1 = length(genes1),
  area2 = length(genes2),
  cross.area = length(intersect(genes1, genes2)),
  category = c("PCIF1-1 DOWN", "PCIF1-2 DOWN"),
  fill = c("navyblue", "rosybrown4"),
  lty = "blank",
  cex = 2,
  cat.cex = 1.5,
  cat.pos = c(-20, 20)
)
grid.text("6.6%", x = 0.5, y = 0.9, gp = gpar(col="black", fontsize=16))
# Heatmap -----------------------------------------------------------------

###gene filtering
#common UP

dge1_UP<-subset(dge_results_1, DEAnalysis == "UP")
dim(dge1_UP)
dge2_UP<-subset(dge_results_2, DEAnalysis == "UP")
dim(dge2_UP)
length(intersect(rownames(dge1_UP), rownames(dge2_UP)))

#extracting common up gene IDs
genes1up <- rownames(dge1_UP)
length(genes1up)
genes2up <- rownames(dge2_UP)
length(genes2up)
length(intersect(genes1up, genes2up))
comUP<-intersect(genes1up, genes2up)

#common DOWN

dge1_down<-subset(dge_results_1, DEAnalysis == "DOWN")
dim(dge1_down)
dge2_down<-subset(dge_results_2, DEAnalysis == "DOWN")
dim(dge2_down)
length(intersect(rownames(dge1_down), rownames(dge2_down)))

#extracting common egen IDs
genes1down <- rownames(dge1_down)
length(genes1down)
genes2down  <- rownames(dge2_down)
length(genes2down)
length(intersect(genes1down, genes2down))
comDOWN<-intersect(genes1down, genes2down)

#common GENES

COM_DEREG<-c(comUP,comDOWN)
length(COM_DEREG) 

### EXPRESSION MATRIX

norm_cpms <- edgeR::cpm(y, offset = y$offset, log = FALSE)
NormCPM=as.data.frame(norm_cpms)
dim(NormCPM)
colnames(NormCPM)

### ZSCORE

manual_zscore <- function(expr_matrix) {
  # Ensure it's a numeric matrix
  expr_matrix <- as.matrix(expr_matrix)
  z_matrix <- matrix(NA, nrow = nrow(expr_matrix), ncol = ncol(expr_matrix))
  rownames(z_matrix) <- rownames(expr_matrix)
  colnames(z_matrix) <- colnames(expr_matrix)
  for (i in 1:nrow(expr_matrix)) {
    gene_values <- expr_matrix[i, ]
    gene_mean <- mean(gene_values, na.rm = TRUE)
    gene_sd <- sd(gene_values, na.rm = TRUE)
    if (gene_sd == 0 || is.na(gene_sd)) {
      z_matrix[i, ] <- 0
    } else {
      z_matrix[i, ] <- (gene_values - gene_mean) / gene_sd
    }
  }
  
  return(z_matrix)
}
z_score_matrix <- manual_zscore(NormCPM)

#HEATMAP
library(ComplexHeatmap)
gold_to_navy_muted_gradient <- colorRampPalette(c("darkgoldenrod3", "midnightblue"))(100)
Heatmap(z_score_matrix[COM_DEREG,], col = gold_to_navy_muted_gradient, name = "Z-score")


