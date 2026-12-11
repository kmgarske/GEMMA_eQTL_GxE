# Use the GEMMA software to run a GxE eQTL analysis

A Snakemake workflow for running cis-eQTL analysis with Gene x Environment (GxE) interactions using GEMMA's linear mixed model framework with leave-one-chromosome-out (LOCO) kinship matrices.

Note this runs two separate models - one specifying the gxe flag to extract the GxE SNP effect and one standard linear model (with the environment covariate*) to extract the main effect of the SNP on gene expression. If you want to extract the effects from the same exact model (i.e., main effect of SNP on gene expression *with* the GxE covariate included in the model, you need to provide the GxE covariate in the covariate file in the GEMMA run, which means a per-SNP run, which will add up to many many runs. One suggestion is to only do this for a follow-up analysis on top/candidate SNPs of interest. 

## Overview

This pipeline:
1. Identifies overlapping samples between genotype and expression data
2. Filters and processes genotype files with MAF, missingness, and LD pruning (plink2); long-range high-LD regions (`highLDregions`) are excluded before pruning, so they're left out of the PCA and GRMs but still tested
3. Computes genotype principal components for population structure correction
4. Builds LOCO kinship matrices (one per chromosome) for mixed model analysis
5. Runs per-gene GEMMA analysis with GxE interaction terms, on either genotype **dosages** or **hard calls** (`genotypeMode`)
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
- plink2 >= 2.0.0a.6.9
- bedtools >= 2.31.1
- bcftools >= 1.20
- gatk4 >= 4.5.0.0
- R >= 4.3.3 with tidyverse
- pandas >= 2.1.4
- gsl and openblas (to build the patched GEMMA)

### Patched GEMMA (needed for dosage mode)

GEMMA 0.98.5 (the bioconda release, and still GEMMA master) cannot run a GxE test on BIMBAM
(dosage) genotypes: `AnalyzeBimbamGXE` opens `file_gene` (never set) instead of `file_geno`, so
`gemma -g ... -gxe ...` always fails with
`Parsing input file '' failed in function AnalyzeBimbamGXE`
([GEMMA issue #261](https://github.com/genetics-statistics/GEMMA/issues/261)). Hard-call (`-bfile`)
GxE and BIMBAM runs without `-gxe` are unaffected.

`workflow/scripts/build_patched_gemma.sh` downloads GEMMA 0.98.5, fixes that one word, and builds
it against a conda env's GSL/OpenBLAS. Run it once from the pipeline directory, on a node with
internet access:

```bash
conda activate gemma_gxe
bash workflow/scripts/build_patched_gemma.sh   # or pass an env prefix as the first argument
```

It installs `tools/gemma-0.98.5-gxefix/bin/gemma`; set `GEMMApath` to its full path. The binary
links to that env's libraries, so keep the env. On `-bfile -gxe` input the patched build gives
byte-identical output to the conda GEMMA.

## Input File Formats

### 1. Genotype Files (`inputPfile`)

PLINK 2 binary format (`.pgen`, `.pvar`, `.psam`), with dosages if you want dosage mode. The IID column of the `.psam` must match the `sampleID` in the RNA metadata; an FID column is optional. Phenotype columns in the `.psam` are ignored. Variant IDs must be unique and of the form `chr:pos...` or `chrN:pos...` (the chromosome is read from the ID's first `:`-separated field).

Every genotyped sample left after filtering must also be in the RNA metadata and expression data: GEMMA reads phenotypes in `.psam` order, and the pipeline stops if the samples don't match one-to-one.

Example `.psam` format:
```
#IID	SEX
2018-09-27_1003_9	2
2018-09-27_1007_13	1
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
inputPfile: "/path/to/genotypes"      # PLINK 2 pfile prefix (without .pgen/.pvar/.psam)
RNAseqData: "/path/to/expression.tsv" # Normalized expression matrix
RNAmetadata: "/path/to/metadata.csv"  # Sample metadata with env variable
geneLoc: "/path/to/genes.bed"         # Gene locations BED file
genotypeMode: "dosage"                 # "dosage" or "hardcall" (see below)
GEMMApath: "/path/to/tools/gemma-0.98.5-gxefix/bin/gemma"  # patched GEMMA; required for dosage mode,
                                       # optional for hardcall (empty = conda gemma)

##############################
# Analysis parameters
##############################
GENO_PCnum: 5            # Number of genotype PCs as covariates
MAF: 0.05                # Minor allele frequency filter
geno: 0.05               # Max variant missingness (dosage-aware)
mind: 0.05               # Max sample missingness (dosage-aware)
highLDregions: ""        # 0-based BED excluded before LD pruning/PCA/GRM (empty = none)
hardCallThreshold: 0.1   # plink2 --hard-call-threshold for every bed export (max 0.4999)

##############################
# Optional
##############################
# gene_subset:           # List of gene IDs to analyze (if unset, all genes used)
#   - ENSG00000000419
#   - ENSG00000000457
# sharedGenoDir: ""      # reuse genotype files from a `shared_geno` run (see below)
```

Any of these can also be set on the command line with `--config key=value`, which overrides the config file.

### Genotype mode

Both modes use the same filtered pfile, SNP set, covariates and LOCO GRMs; only the genotypes
GEMMA tests differ.

- **`dosage`** (default): for each gene, the cis SNPs are pulled from `results/final_geno.pgen`
  with `plink2 --export Av`, reshaped into a BIMBAM mean-genotype file (ALT-allele dosage, 0–2)
  plus annotation and phenotype files, and run with `gemma -g -p -a`. Needs the patched GEMMA.
- **`hardcall`**: `results/final_geno.pgen` is exported once to `results/final_geno.bed/.bim/.fam`
  with `--hard-call-threshold`, and GEMMA reads it with `-bfile`. Genotypes whose dosage is
  further than the threshold from 0/1/2 are missing; `-miss 1.0` keeps those SNPs and GEMMA
  mean-imputes the missing genotypes.

In both modes `allele1` in the output is the ALT allele and `beta` is per copy of ALT.

Switching `genotypeMode` in an existing run directory reruns every gene (but none of the upstream
steps): the current mode is kept in `results/genotypeMode.txt`, an input of every per-gene job,
and that file is rewritten whenever the mode changes. A dry run (`-n`) in the other mode also
rewrites it, so the next real run will redo the genes even if you switch back.

The LOCO GRMs are always built from hard calls of the LD-pruned SNPs (GEMMA can't read pgen),
using `hardCallThreshold`. `gemma -gk` drops SNPs with more than 5% missing genotypes, so
with a low threshold, check the number of analyzed SNPs in `results/nochr*_GRM.log.txt`.

### Missingness filters

`geno` and `mind` are applied with plink2's `dosage` modifier, so an imputed genotype that has a
dosage but no hard call counts as present. Without it, every genotype further than 0.1 from an
integer dosage would count as missing.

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

A ready-to-use SLURM profile is provided in `profiles/slurm/`; set your partition and account
in it first:
```bash
snakemake --snakefile workflow/Snakefile --workflow-profile profiles/slurm --cores 2
```

The per-gene jobs are grouped (`gene_batch=100`), so each sbatch runs 100 genes, `--cores` at a
time. The profile's comments explain how the group's CPU, memory and time requests follow.

### Whole-node execution

`profiles/single_node/` runs the whole workflow inside one exclusive node with Snakemake's local
executor, so every core runs a gene. This is often cheaper than many small SLURM jobs when
the cluster bills whole nodes. Submit the controller itself as a node job:

```bash
#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --exclusive
#SBATCH --time 30:00:00

conda activate gemma_gxe
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

snakemake -d /path/to/run_dir \
    --snakefile workflow/Snakefile \
    --configfile config/config.yaml \
    --profile profiles/single_node \
    --cores ${SLURM_CPUS_ON_NODE}
```

Set the profile's `mem_mb` budget to your node's memory. If the job hits its time limit,
resubmit it: finished genes are kept and only the genes that were mid-run are redone.

### Several runs on the same genotypes (`sharedGenoDir`)

Everything genotype-derived depends only on `inputPfile`, the sample IDs in `RNAmetadata`,
`MAF`/`geno`/`mind`, `highLDregions`, `hardCallThreshold` and the number of PCs computed. That
covers the filtered pfile, `SNPloc.bed`, the genotype PCs, the 22 LOCO GRMs and the hard-call
bed. Runs that differ only in expression data, covariates, `GENO_PCnum` (up to 10) or
`genotypeMode` can build these once and share them:

1. **Build once** in its own directory with the `shared_geno` target. It builds the hard-call bed
   too, so one build serves both modes:
   ```bash
   snakemake shared_geno -d /path/to/shared_geno --snakefile workflow/Snakefile \
       --configfile config.yaml --profile profiles/slurm
   ```
2. **Each run** adds `--config sharedGenoDir=/path/to/shared_geno`. It reads those files from
   `/path/to/shared_geno/results/` and runs only `order_exp`, `get_final_cov`, the per-gene GEMMA
   jobs and the two collect steps. Results are byte-identical to a run that builds everything itself.

Start the runs only after the shared build has finished, e.g. `sbatch --dependency=afterok:<job>`.
Otherwise they stop with "sharedGenoDir is set but .../genoSettings.json doesn't exist".
The shared build records its genotype settings in `results/genoSettings.json`. A run whose
config differs in any of them (including a different set of RNA sample IDs) stops and lists the
differences, rather than reusing files built with other settings. If the shared files are ever
rebuilt, they become newer than each run's outputs, so those runs redo their downstream steps.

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
| `results/IDs_keep.tsv` | One-column `#IID` list of genotyped samples with RNA-seq |
| `results/final_geno.pgen/.pvar/.psam` | Filtered genotype pfile (samples overlapping with RNA-seq) |
| `results/final_geno.bed/.bim/.fam` | Hard calls of the filtered pfile (hardcall mode and `shared_geno` only) |
| `results/final_geno_pruned.pgen/.pvar/.psam` | LD-pruned genotype pfile for PCA/GRM |
| `results/final_geno_PCA.eigenvec` | Genotype principal components |
| `results/nochr{1-22}_GRM.sXX.txt` | LOCO kinship matrices |
| `results/geneExp_genoOverlap.tsv` | Expression data ordered by genotype samples |
| `results/RNAmeta_genoOverlap.csv` | Metadata for overlapping samples |
| `results/GEMMA_env.txt` | Environment variable column for GEMMA -gxe |
| `results/GEMMA_cov_int.tsv` | Covariates for interaction model (PCs + user covariates) |
| `results/GEMMA_cov_all.tsv` | Full covariates including env (PCs + user covariates + env) |
| `results/SNPloc.bed` | SNP locations in BED format |
| `results/genotypeMode.txt` | Genotype mode of the current per-gene results |
| `results/genoSettings.json` | Genotype settings of a `shared_geno` build |

### GEMMA Output Columns

GEMMA is run with `-lmm 4`, so both the main-effect (`{gene}.assoc.txt`) and interaction (`{gene}_interaction.assoc.txt`) files share the standard GEMMA univariate LMM column structure:
- `chr`: Chromosome
- `rs`: SNP ID
- `ps`: Position
- `n_miss`: Number of missing values
- `allele1`: Effect (counted) allele: the ALT allele in both genotype modes
- `allele0`: Other allele (REF)
- `af`: Frequency of allele1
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
inputPfile ──► get_geno_RNA_overlap ──► convert_to_plink ──┬─► get_geno_PCs ─► get_final_cov ─┐
RNAseqData ──► order_exp ──────────────────────────────────┤                                  │
RNAmetadata ───────────────────────────────────────────────┼─► get_LOCO_GRMs (per chr) ───────┤
geneLoc ───────────────────────────────────────────────────┼─► get_SNP_loc ───────────────────┤
                                                           └─► make_hardcall_bed (hardcall) ──┤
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
- Genotype `.psam` IID column

### Gene ID mismatches
Ensure gene IDs match between:
- Expression data row names (first column)
- Gene location file (column 4)

### Chromosome naming
- Gene location file should use "chr" prefix (chr1, chr2, etc.)
- Genotype `.pvar` should use numeric chromosomes (1, 2, etc.) - the pipeline adds "chr" prefix when needed
- Variant IDs may start with `chrN:` or `N:`; the LOCO GRM for a gene is picked from the first cis SNP's ID

### "genotypeMode 'dosage' needs GEMMApath set to the patched GEMMA"
Build the patched GEMMA (see Installation) and set `GEMMApath` to the full path of
`tools/gemma-0.98.5-gxefix/bin/gemma`, or run with `--config genotypeMode=hardcall`.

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
