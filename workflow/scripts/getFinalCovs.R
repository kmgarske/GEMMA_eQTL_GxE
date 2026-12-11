# get the final covariate file with input covariates and the top genotype PCs

library(tidyverse)

# read in the genotype PCs (plink2 .eigenvec: header "#FID IID PC1 ..." or "#IID PC1 ...")
PCnum <- snakemake@params[["genoPCnum"]]
eigenvec <- read.table( snakemake@input[["genoPCs"]], sep = "\t", header = T, comment.char = "", check.names = F)
colnames( eigenvec) <- sub( "^#", "", colnames( eigenvec))
genoPCs <- eigenvec[ , paste0( "PC", seq_len( PCnum))]
genoPCs <- cbind( 1, genoPCs)

# read in the RNA-seq metadata with the remaining covariates
RNAmeta <- read.csv( snakemake@input[["finalMeta"]], header = T)

# rows of every GEMMA input must be in genotype-file order
if ( !identical( as.character( eigenvec$IID), as.character( RNAmeta$sampleID))) {
    stop( "Sample order differs between the genotype PCs and the RNA metadata")
}

# add the additional covariates to the PCs
nCov <- ncol( RNAmeta) - 2 # sampleID and env
if ( nCov > 0) {

    genoPCs <- cbind( genoPCs, RNAmeta[ , seq( 3, ( 2 + nCov))])
}

write.table( genoPCs, snakemake@output[["int_cov"]], sep = "\t", quote = F, col.names = F, row.names = F)
write.table( RNAmeta %>% select( env), snakemake@output[["env_only"]], quote = F, col.names = F, row.names = F)
write.table( cbind( genoPCs, RNAmeta %>% select( env)), snakemake@output[["full_cov"]], sep = "\t", quote = F, col.names = F, row.names = F)
