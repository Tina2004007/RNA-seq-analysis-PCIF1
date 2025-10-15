install.packages("BiocManager")
BiocManager::install("biomaRt")
setwd("~/Desktop")
library("biomaRt")
HOST<-"http://jan2024.archive.ensembl.org/"
listMarts(host=HOST)
?useMart
?listDatasets
MART <- "ENSEMBL_MART_ENSEMBL"
DATASET <- "hsapiens_gene_ensembl"
ensembl <- useMart(MART, dataset = DATASET, host = HOST)
listFilters(ensembl)

  
transcriptome <- getBM(
  attributes = c("ensembl_transcript_id", "ensembl_gene_id", "transcript_length", "chromosome_name", "strand", "transcript_biotype"),
  mart = ensembl)

transcript_ids <- unique(transcriptome$ensembl_transcript_id)
length(transcript_ids)

transcript_sequences <- getSequence(
  id = transcript_ids,  
  type = "ensembl_transcript_id",
  seqType = "cdna",
  mart = ensembl)
transattr_df <- merge.data.frame(transcriptome,transcript_sequences)
?exportFASTA
setwd("~/Desktop")
fasta_file <- "human_transcriptome.fasta"

exportFASTA(transcript_sequences, fasta_file)
readLines("human_transcriptome.fasta")

fasta_file <- "human_transcriptome.fasta"
write.table(
  paste0(">", transcript_sequences$ensembl_transcript_id, "\n", transcript_sequences$cdna),
  file = fasta_file,
  quote = FALSE, row.names = FALSE, col.names = FALSE)





#excersise
HOST1 <- "http://jan2024.archive.ensembl.org/"
listMarts(host = HOST1)
MART1 <- "ENSEMBL_MART_ENSEMBL"
martobj<-useMart(MART1, DATASET, host = HOST1)
?useMart
listDatasets(martobj)
DATASET<- "hsapiens_gene_ensembl"
print(martobj)
listFilters(martobj)
listAttributes(martobj)
?getBM

gene_info <- getBM(
  attributes = c("ensembl_transcript_id", "transcript_biotype", "external_gene_name", "ensembl_gene_id", "chromosome_name", "start_position", "end_position", "gene_biotype", "description"),
  filters = "hgnc_symbol",
  values = "PCIF1",
  mart = ensembl)
gene_info  

sequences_desired <- getSequence(id = ensembl_transcript_ids, 
                                  type="ensembl_transcript_id",
                                  seqType="cdna", 
                                  mart=ensembl)


#gene mapping
setwd("/Users/tinarabbani/Desktop/PCIF/scripts/salmon index/")
library("biomaRt")
HOST<-"http://jan2024.archive.ensembl.org/"
listMarts(host=HOST)
MART <- "ENSEMBL_MART_ENSEMBL"
DATASET <- "hsapiens_gene_ensembl"
ensembl <- useMart(MART, dataset = DATASET, host = HOST)
listFilters(ensembl)
listAttributes(ensembl)
mapping <- getBM(attributes = c("ensembl_transcript_id", "ensembl_gene_id"), mart = ensembl)
mapping
output_file <- "tx2gene.txt"
write.table(mapping, file = "tx2gene.txt", sep = "\t", quote = F, row.names=F)
