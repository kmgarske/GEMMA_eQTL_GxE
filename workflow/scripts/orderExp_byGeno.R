# get the RNA expression data in the same order as the genotyping file

library(tidyverse)

# read in the genotyped samples from the plink2 .psam (header line starts with #FID or #IID;
# the pfile may have no FID column, so pick the IID column by name)
psamHeader <- sub( "^#", "", strsplit( readLines( snakemake@input[["genoIDs"]], n = 1), "\t")[[1]])
geno <- read.table( snakemake@input[["genoIDs"]], sep = "\t", header = F, comment.char = "", skip = 1,
                    col.names = psamHeader, colClasses = "character")
genoIDs <- geno$IID

# read in the gene expression data
exp <- read.table( snakemake@input[["exp"]], sep = "\t", header = T, check.names = F)

# read in the metadata
metaDat <- read.csv( snakemake@input[["RNAmeta"]], header = T) %>% filter( sampleID %in% genoIDs) %>% arrange( match( sampleID, genoIDs))

# every genotyped sample must have expression data, since GEMMA reads phenotypes in .psam order
if ( !identical( metaDat$sampleID, genoIDs)) {
    stop( "Samples in the final genotype file and the RNA metadata don't match one-to-one")
}

# put the expression data into the same order
exp <- exp[ , metaDat$sampleID]

# save everything
write.table( metaDat, snakemake@output[["finalMeta"]], sep = ",", quote = F, col.names = T, row.names = F)
write.table( exp, snakemake@output[["finalExp"]], sep = "\t", quote = F, col.names = T, row.names = T)
