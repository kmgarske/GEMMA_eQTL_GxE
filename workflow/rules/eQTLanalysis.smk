from pathlib import Path
import os
import shlex
from snakemake.exceptions import WorkflowError


##########
## Genotype mode and GEMMA binary
##########

GENO_MODE = str( config.get( "genotypeMode", "dosage")).lower()
if GENO_MODE not in ( "dosage", "hardcall"):
    raise WorkflowError( f"genotypeMode must be 'dosage' or 'hardcall', not '{GENO_MODE}'")

if GENO_MODE == "dosage":
    _gemma_path = config.get( "GEMMApath")
    if not _gemma_path or not Path( str( _gemma_path)).is_file():
        raise WorkflowError(
            "genotypeMode 'dosage' needs GEMMApath set to the patched GEMMA "
            "(GEMMA 0.98.5 crashes on BIMBAM + -gxe). Build it with "
            "`bash workflow/scripts/build_patched_gemma.sh` and set GEMMApath in the config."
        )


# Marker file holding the current genotype mode, an input of every per-gene job. It is
# rewritten only when the mode changes, so switching genotypeMode in an existing run
# directory makes it newer than the per-gene results and every gene reruns. (A params
# rerun trigger can't do this: the two modes' rules have different temp outputs, so
# Snakemake has no provenance for the other mode's jobs.)
GENO_MODE_FILE = "results/genotypeMode.txt"
_mode_path = Path( GENO_MODE_FILE)
if not _mode_path.exists() or _mode_path.read_text().strip() != GENO_MODE:
    _mode_path.parent.mkdir( parents=True, exist_ok=True)
    _mode_path.write_text( GENO_MODE + "\n")


def _gemma_executable():
    path = config.get( "GEMMApath")
    if not path:
        path = "gemma"
    return shlex.quote( str( path))


##########
## Per-gene helpers shared by both modes
##########

def _write_cis_snps( gene, gene_loc, snp_loc, snps_out):
    """Write the IDs of SNPs within 1 Mb of the gene (empty file if none)."""
    shell(
        r"""
        set -euo pipefail
        : > {snps_out}
        if grep -w {gene} {gene_loc} | \
            awk -v OFS='\t' '{{print $1,$2-1000000,$3+1000000,$4}}' | \
            awk -v OFS='\t' '{{if ($2<0) $2=0; print}}' | \
            intersectBed -wo -a {snp_loc} -b - | \
            cut -f4 > {snps_out}; then
            true
        else
            true
        fi
        """
    )


def _gene_expression( expr_table, gene):
    """Return the gene's expression values (genotype-sample order) as strings."""
    with open( expr_table) as handle:
        handle.readline()  # header: sample IDs
        for line in handle:
            parts = line.rstrip( "\n").split( "\t")
            if parts[0] == gene:
                return parts[1:]
    raise WorkflowError( f"{gene} not found in {expr_table}")


def _test_chromosome( snps_file):
    """Chromosome of the gene's cis SNPs, from the first SNP ID (chr1:123:A:G or 1:123...)."""
    with open( snps_file) as handle:
        first = handle.readline().strip()
    chrom = first.split( ":")[0]
    return chrom[3:] if chrom.startswith( "chr") else chrom


def _write_empty( paths, gene, log_path):
    for path in paths:
        Path( path).write_text( "")
    Path( log_path).write_text( f"No SNPs available for {gene}; GEMMA skipped.\n")


##########
## Per-gene GEMMA: hard calls (PLINK bed) or dosages (BIMBAM)
##########

if GENO_MODE == "hardcall":

    rule run_gene_gemma_batch:
        group: "gene_batch"
        input:
            gene_loc=config["geneLoc"],
            snp_loc=f"{GENO_DIR}/SNPloc.bed",
            expr_table="results/geneExp_genoOverlap.tsv",
            final_fam=f"{GENO_DIR}/final_geno.fam",
            final_bed=f"{GENO_DIR}/final_geno.bed",
            final_bim=f"{GENO_DIR}/final_geno.bim",
            env_only="results/GEMMA_env.txt",
            int_cov="results/GEMMA_cov_int.tsv",
            full_cov="results/GEMMA_cov_all.tsv",
            LOCOgrms=expand(f"{GENO_DIR}/nochr{{chr}}_GRM.sXX.txt", chr=chromosomes),
            mode_file=GENO_MODE_FILE
        output:
            snps="results/{gene}/SNPs.txt",
            fam=temp("results/{gene}/{gene}.fam"),
            bed=temp("results/{gene}/{gene}.bed"),
            bim=temp("results/{gene}/{gene}.bim"),
            int_assoc="results/{gene}/{gene}_interaction.assoc.txt",
            assoc="results/{gene}/{gene}.assoc.txt",
            log="results/{gene}/{gene}.log.txt",
        conda: "../envs/allEnv_GEMMA_withVersions.yml"
        run:
            gene_dir = Path( f"results/{wildcards.gene}")
            gene_dir.mkdir( parents=True, exist_ok=True)

            _write_cis_snps( wildcards.gene, input.gene_loc, input.snp_loc, output.snps)

            # per-gene .fam: first five .fam columns + this gene's expression as the phenotype
            # (plink2 writes a tab-delimited .fam, so split on whitespace rather than ' ')
            expr = _gene_expression( input.expr_table, wildcards.gene)
            fam_rows = [line.split()[:5] for line in Path( input.final_fam).read_text().splitlines() if line.strip()]
            if len( fam_rows) != len( expr):
                raise WorkflowError(
                    f"{wildcards.gene}: {len( expr)} expression values but {len( fam_rows)} samples in {input.final_fam}"
                )
            Path( output.fam).write_text( "".join( " ".join( row + [value]) + "\n" for row, value in zip( fam_rows, expr)))
            # symlink the genome-wide bed/bim rather than copying them (~577 MB per gene);
            # only the .fam differs per gene, since it carries that gene's phenotype
            os.symlink( os.path.relpath( input.final_bed, gene_dir), output.bed)
            os.symlink( os.path.relpath( input.final_bim, gene_dir), output.bim)

            snp_file = Path( output.snps)
            if not snp_file.exists() or snp_file.stat().st_size == 0:
                _write_empty( [output.assoc, output.int_assoc], wildcards.gene, output.log)
                return

            gemma_bin = _gemma_executable()
            thisChr = _test_chromosome( output.snps)
            grm = f"{GENO_DIR}/nochr{thisChr}_GRM.sXX.txt"
            shell(
                r"""
                set -euo pipefail
                {gemma_bin} \
                    -bfile results/{wildcards.gene}/{wildcards.gene} \
                    -k {grm} \
                    -c {input.int_cov} \
                    -snps {output.snps} \
                    -gxe {input.env_only} \
                    -miss 1.0 -lmm 4 \
                    -outdir results/{wildcards.gene} \
                    -o {wildcards.gene}_interaction

                {gemma_bin} \
                    -bfile results/{wildcards.gene}/{wildcards.gene} \
                    -k {grm} \
                    -c {input.full_cov} \
                    -snps {output.snps} \
                    -miss 1.0 -lmm 4 \
                    -outdir results/{wildcards.gene} \
                    -o {wildcards.gene}
                """
            )

else:

    rule run_gene_gemma_batch:
        group: "gene_batch"
        input:
            gene_loc=config["geneLoc"],
            snp_loc=f"{GENO_DIR}/SNPloc.bed",
            expr_table="results/geneExp_genoOverlap.tsv",
            final_geno=expand(f"{GENO_DIR}/final_geno.{{ext}}", ext=["pgen", "pvar", "psam"]),
            env_only="results/GEMMA_env.txt",
            int_cov="results/GEMMA_cov_int.tsv",
            full_cov="results/GEMMA_cov_all.tsv",
            LOCOgrms=expand(f"{GENO_DIR}/nochr{{chr}}_GRM.sXX.txt", chr=chromosomes),
            mode_file=GENO_MODE_FILE
        output:
            snps="results/{gene}/SNPs.txt",
            geno=temp("results/{gene}/{gene}.geno.txt"),
            pheno=temp("results/{gene}/{gene}.pheno.txt"),
            anno=temp("results/{gene}/{gene}.anno.txt"),
            int_assoc="results/{gene}/{gene}_interaction.assoc.txt",
            assoc="results/{gene}/{gene}.assoc.txt",
            log="results/{gene}/{gene}.log.txt",
        conda: "../envs/allEnv_GEMMA_withVersions.yml"
        run:
            gene_dir = Path( f"results/{wildcards.gene}")
            gene_dir.mkdir( parents=True, exist_ok=True)

            _write_cis_snps( wildcards.gene, input.gene_loc, input.snp_loc, output.snps)

            # BIMBAM phenotype file: one value per line, in .psam sample order
            expr = _gene_expression( input.expr_table, wildcards.gene)
            Path( output.pheno).write_text( "".join( value + "\n" for value in expr))

            snp_file = Path( output.snps)
            if not snp_file.exists() or snp_file.stat().st_size == 0:
                _write_empty( [output.geno, output.anno, output.assoc, output.int_assoc], wildcards.gene, output.log)
                return

            # cis-SNP dosages: plink2 can't write BIMBAM, so export variant-major dosages (.traw,
            # which count REF) and reshape to BIMBAM mean genotypes of the ALT allele, matching
            # A1 = ALT in hardcall mode. Annotation file is "rs, bp, chr".
            gemma_bin = _gemma_executable()
            thisChr = _test_chromosome( output.snps)
            grm = f"{GENO_DIR}/nochr{thisChr}_GRM.sXX.txt"
            plinkOut = f"results/{wildcards.gene}/{wildcards.gene}_dosage"
            genoPrefix = f"{GENO_DIR}/final_geno"
            shell(
                r"""
                set -euo pipefail
                plink2 --pfile {genoPrefix} --extract {output.snps} --export Av --threads 1 --memory 4000 --out {plinkOut} > /dev/null
                awk -v OFS=', ' 'NR > 1 {{
                        line = $2 OFS $6 OFS $5
                        for ( i = 7; i <= NF; i++) line = line OFS ( $i == "NA" ? "NA" : 2 - $i)
                        print line
                    }}' {plinkOut}.traw > {output.geno}
                awk -v OFS=', ' 'NR > 1 {{ print $2, $4, $1 }}' {plinkOut}.traw > {output.anno}
                nSamp=$(head -1 {plinkOut}.traw | awk '{{print NF - 6}}')
                nPheno=$(wc -l < {output.pheno})
                if [ "$nSamp" -ne "$nPheno" ]; then
                    echo "{wildcards.gene}: $nSamp genotyped samples but $nPheno phenotype values" >&2
                    exit 1
                fi
                rm {plinkOut}.traw {plinkOut}.log

                {gemma_bin} \
                    -g {output.geno} \
                    -p {output.pheno} \
                    -a {output.anno} \
                    -k {grm} \
                    -c {input.int_cov} \
                    -snps {output.snps} \
                    -gxe {input.env_only} \
                    -miss 1.0 -lmm 4 \
                    -outdir results/{wildcards.gene} \
                    -o {wildcards.gene}_interaction

                {gemma_bin} \
                    -g {output.geno} \
                    -p {output.pheno} \
                    -a {output.anno} \
                    -k {grm} \
                    -c {input.full_cov} \
                    -snps {output.snps} \
                    -miss 1.0 -lmm 4 \
                    -outdir results/{wildcards.gene} \
                    -o {wildcards.gene}
                """
            )
