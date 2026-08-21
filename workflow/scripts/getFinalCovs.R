# get the final covariate file with input covariates and the top genotype PCs

library(tidyverse)

# read in the genotype PCs
PCnum <- snakemake@params[["genoPCnum"]]
finalCol <- PCnum + 2
genoPCs <- read.table( snakemake@input[["genoPCs"]], sep = " ", header = F)
genoPCs <- cbind( 1, genoPCs[ , 3:finalCol]) # first two columns are FID and IID

# read in the RNA-seq metadata with the remaining covariates
RNAmeta <- read.csv( snakemake@input[["finalMeta"]], header = T)

# add the additional covariates to the PCs
nCov <- ncol( RNAmeta) - 2 # sampleID and env
if ( nCov > 0) {

    genoPCs <- cbind( genoPCs, RNAmeta[ , seq( 3, ( 2 + nCov))])
}

write.table( genoPCs, snakemake@output[["int_cov"]], sep = "\t", quote = F, col.names = F, row.names = F)
write.table( RNAmeta %>% select( env), snakemake@output[["env_only"]], quote = F, col.names = F, row.names = F)
write.table( cbind( genoPCs, RNAmeta %>% select( env)), snakemake@output[["full_cov"]], sep = "\t", quote = F, col.names = F, row.names = F)
