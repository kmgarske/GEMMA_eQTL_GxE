# Use the GEMMA software to run a GxE eQTL analysis

A Snakemake workflow for running cis-eQTL analysis with Gene x Environment (GxE) interactions using GEMMA's linear mixed model framework with leave-one-chromosome-out (LOCO) kinship matrices.

Note this runs two separate models - one specifying the gxe flag to extract the GxE SNP effect and one standard linear model (with the environment covariate*) to extract the main effect of the SNP on gene expression. See [this Github repo]() if you want to extract the effects from the same exact model (i.e., main effect of SNP on gene expression *with* the GxE covariate included in the model) - note this will create millions of jobs because each GxE covariate for each SNP needs to be included in the model to extract the main effect of the SNP on gene expression.

## Overview

This pipeline:
1. Identifies overlapping samples between genotype and expression data
2. Filters and processes genotype files with MAF, missingness, and LD pruning
3. Computes genotype principal components for population structure correction
4. Builds LOCO kinship matrices (one per chromosome) for mixed model analysis
5. Runs per-gene GEMMA analysis with GxE interaction terms
6. Consolidates the top SNP per gene into genome-wide summary tables (main effect and interaction)

## Installation

### Dependencies

Create a conda environment with the required packages:

```bash
conda env create -f workflow/envs/allEnv_GEMMA_withVersions.yml
conda activate gemma_gxe
```

Key dependencies:
- snakemake >= 9.6.0 (plus snakemake-executor-plugin-slurm)
- gemma >= 0.98.3
- plink >= 1.90b7.7
- plink2 >= 2.0.0a.6.9
- bedtools >= 2.31.1
- bcftools >= 1.20
- gatk4 >= 4.5.0.0
- R >= 4.3.3 with tidyverse
- pandas >= 2.1.4

## Input File Formats

### 1. Genotype Files (`inputBfile`)

PLINK binary format (`.bed`, `.bim`, `.fam`). The IID (column 2) in the `.fam` file must match the sampleID in the RNA metadata.

Example `.fam` format:
```
FID IID PID MID SEX PHENO
2018-09-27_1003_9 2018-09-27_1003_9 0 0 0 -9
2018-09-27_1007_13 2018-09-27_1007_13 0 0 0 -9
```

### 2. RNA-seq Expression Data (`RNAseqData`)

Tab-separated file with genes in rows and samples in columns:
- Row 1: Sample IDs (must match sampleID in metadata and IID in genotype files)
- Column 1: Gene IDs (e.g., ENSG00000000419)
- Values: Normalized expression values (e.g., log-CPM, inverse-normal transformed)

Example format:
```
	sample1	sample2	sample3	sample4
ENSG00000000419	-0.203	0.223	-0.058	-1.586
ENSG00000000457	1.751	-0.744	1.576	-0.602
```

Note: The first row contains sample IDs starting at position [0,1]. The first column contains gene IDs. Row names are preserved.

### 3. RNA-seq Metadata (`RNAmetadata`)

CSV file with sample information. Column order matters:
- Column 1: `sampleID` - must match expression data columns and genotype IIDs
- Column 2: `env` - numeric environment variable for GxE interaction (e.g., 0/1 for binary, continuous values allowed)
- Columns 3+ (optional): Additional covariates to include in the model (e.g., batch, RIN, age, sex)

The column headers must be named `sampleID` and `env` (the pipeline keys on these names, not just their position).

Example format:
```
sampleID,env,batch,RIN
2023-09-04_5713_19,1,batch1,8.2
2023-02-17_5106_14,0,batch2,7.9
2023-09-03_5729_14,1,batch1,8.5
```

Important:
- Only include samples you want in the final analysis
- The `sampleID` and `env` columns must be the first two columns
- All additional columns after `env` will be included as covariates in the model

### 4. Gene Location File (`geneLoc`)

BED format file with gene coordinates (no header):
- Column 1: Chromosome (with "chr" prefix, e.g., chr1, chr10)
- Column 2: Start position (0-based)
- Column 3: End position
- Column 4: Gene ID (must match gene IDs in expression data)

Example format:
```
chr10	100042193	100081869	ENSG00000120054
chr10	100105754	100140151	ENSG00000283232
chr1	1000000	1001000	ENSG00000000419
```

Note: A 1Mb window is added on each side of the gene for cis-SNP selection.

## Configuration

Edit `config/config.yaml` to set your paths and parameters:

```yaml
##############################
# Required paths
##############################
inputBfile: "/path/to/genotypes"      # PLINK bfile prefix (without .bed/.bim/.fam)
RNAseqData: "/path/to/expression.tsv" # Normalized expression matrix
RNAmetadata: "/path/to/metadata.csv"  # Sample metadata with env variable
geneLoc: "/path/to/genes.bed"         # Gene locations BED file

##############################
# Analysis parameters
##############################
GENO_PCnum: 5   # Number of genotype PCs as covariates
MAF: 0.05       # Minor allele frequency filter
geno: 0.5       # Max SNP missingness
mind: 0.95      # Min sample call rate

##############################
# Optional
##############################
# gene_subset:           # List of gene IDs to analyze (if unset, all genes used)
#   - ENSG00000000419
#   - ENSG00000000457
# GEMMApath: ""          # Custom GEMMA path (optional, defaults to conda gemma)
```

## Running the Pipeline

### Dry run (check workflow)
```bash
snakemake -n --snakefile workflow/Snakefile
```

### Local execution
```bash
snakemake --snakefile workflow/Snakefile --cores 8 --use-conda
```

### SLURM cluster execution

A ready-to-use SLURM profile is provided in `profiles/slurm/`:
```bash
snakemake --snakefile workflow/Snakefile --workflow-profile profiles/slurm
```

## Output Files

### Main Results
| File | Description |
|------|-------------|
| `results/{gene}/{gene}.assoc.txt` | GEMMA main effect results per gene |
| `results/{gene}/{gene}_interaction.assoc.txt` | GEMMA GxE interaction results per gene |
| `results/mainEffect_topSNPs.tsv` | Top SNP (lowest p_lrt) per gene across all genes, main-effect model |
| `results/interaction_topSNPs.tsv` | Top SNP (lowest p_lrt) per gene across all genes, GxE interaction model |

### Intermediate Files
| File | Description |
|------|-------------|
| `results/final_geno.*` | Filtered genotype files (samples overlapping with RNA-seq) |
| `results/final_geno_pruned.*` | LD-pruned genotype files for PCA/GRM |
| `results/final_geno_PCA.eigenvec` | Genotype principal components |
| `results/nochr{1-22}_GRM.sXX.txt` | LOCO kinship matrices |
| `results/geneExp_genoOverlap.tsv` | Expression data ordered by genotype samples |
| `results/RNAmeta_genoOverlap.csv` | Metadata for overlapping samples |
| `results/GEMMA_env.txt` | Environment variable column for GEMMA -gxe |
| `results/GEMMA_cov_int.tsv` | Covariates for interaction model (PCs + user covariates) |
| `results/GEMMA_cov_all.tsv` | Full covariates including env (PCs + user covariates + env) |
| `results/SNPloc.bed` | SNP locations in BED format |

### GEMMA Output Columns

GEMMA is run with `-lmm 4`, so both the main-effect (`{gene}.assoc.txt`) and interaction (`{gene}_interaction.assoc.txt`) files share the standard GEMMA univariate LMM column structure:
- `chr`: Chromosome
- `rs`: SNP ID
- `ps`: Position
- `n_miss`: Number of missing values
- `allele1`: Effect allele
- `allele0`: Reference allele
- `af`: Allele frequency
- `beta`: Effect size estimate
- `se`: Standard error
- `logl_H1`: Log-likelihood under alternative
- `l_remle`: REML estimate of lambda
- `p_wald`: Wald test p-value
- `p_lrt`: Likelihood ratio test p-value
- `p_score`: Score test p-value

For the interaction run, the `-gxe` flag specifies the environment variable so that `beta` reflects the SNP x environment interaction term; the column names are the same as the main-effect file. The consolidation step ranks SNPs by `p_lrt`.

## Workflow DAG

```
inputBfile ──► get_geno_RNA_overlap ──► convert_to_plink ──┬─► get_geno_PCs ─► get_final_cov ─┐
RNAseqData ──► order_exp ──────────────────────────────────┤                                  │
RNAmetadata ───────────────────────────────────────────────┼─► get_LOCO_GRMs (per chr) ───────┤
geneLoc ──► get_SNP_loc ────────────────────────────────────┘                                  │
                                                                                               │
     ┌─────────────────────────────────────────────────────────────────────────────────────────┘
     │
     └─► run_gene_gemma_batch (per gene) ─┬─► {gene}.assoc.txt ─► collect_main_effect_top_hits ─► mainEffect_topSNPs.tsv
                                          └─► {gene}_interaction.assoc.txt ─► collect_interaction_top_hits ─► interaction_topSNPs.tsv
```

## LOCO Strategy

This pipeline uses Leave-One-Chromosome-Out (LOCO) kinship matrices to avoid proximal contamination:
1. For each chromosome (1-22), a kinship matrix is computed using SNPs from all other chromosomes
2. When testing SNPs on chromosome N, the kinship matrix `nochrN_GRM.sXX.txt` is used
3. This prevents the tested SNPs from appearing in both the fixed effects and the random effects (kinship)

Each chromosome's GRM is computed as a separate job for parallelization.

## Troubleshooting

### Sample ID mismatches
Ensure sample IDs are consistent across:
- Expression data column headers
- Metadata `sampleID` column (first column)
- Genotype `.fam` file IID column (second column)

### Gene ID mismatches
Ensure gene IDs match between:
- Expression data row names (first column)
- Gene location file (column 4)

### Chromosome naming
- Gene location file should use "chr" prefix (chr1, chr2, etc.)
- Genotype files should use numeric chromosomes (1, 2, etc.) - the pipeline adds "chr" prefix when needed

### No SNPs for a gene
If a gene has no cis-SNPs within the 1Mb window, the pipeline creates empty output files and logs a message. This is expected behavior for genes in low-coverage regions.

### Memory issues with GRM computation
LOCO GRM computation can be memory-intensive. If jobs fail, consider:
- Increasing memory allocation in your SLURM profile
- Further LD-pruning the genotype data

## Citation
If you use this pipeline, please cite GEMMA:

> Zhou X, Stephens M. Genome-wide efficient mixed-model analysis for association studies. *Nature Genetics*. 2012;44(7):821–824.

See the [GEMMA GitHub repository](https://github.com/genetics-statistics/GEMMA) for the latest citation information.
