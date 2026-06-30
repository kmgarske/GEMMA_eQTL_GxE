# get the RNA expression data in the same order as the genotyping file

library(tidyverse)

# read in the genotyped samples
geno <- read.table( snakemake@input[["genoIDs"]], sep = " ", header = F)

# read in the gene expression data
exp <- read.table( snakemake@input[["exp"]], sep = "\t", header = T, check.names = F)

# read in the metadata
metaDat <- read.csv( snakemake@input[["RNAmeta"]], header = T) %>% filter( sampleID %in% geno$V1) %>% arrange( match( sampleID, geno$V1))

# put the expression data into the same order
exp <- exp[ , metaDat$sampleID]

# save everything
write.table( metaDat, snakemake@output[["finalMeta"]], sep = ",", quote = F, col.names = T, row.names = F)
write.table( exp, snakemake@output[["finalExp"]], sep = "\t", quote = F, col.names = T, row.names = T)