rule get_geno_PCs:
    input:
        plinkFiles = expand("results/final_geno_pruned.{ext}", ext=["pgen", "pvar", "psam"])
    output:
        genoPCs = expand("results/final_geno_PCA.{ext}", ext=["eigenval", "eigenvec", "log"])
    params:
        nPCs = max( 10, int( config["GENO_PCnum"])),
        plinkMem = _plink_mem
    threads: 2
    conda:
        "../envs/allEnv_GEMMA_withVersions.yml"
    shell:
        "plink2 --pfile results/final_geno_pruned --pca {params.nPCs} --threads {threads} --memory {params.plinkMem} --out results/final_geno_PCA"

rule get_final_cov:
    input:
        genoPCs = f"{GENO_DIR}/final_geno_PCA.eigenvec",
        finalMeta = "results/RNAmeta_genoOverlap.csv"
    output:
        env_only="results/GEMMA_env.txt",
        int_cov="results/GEMMA_cov_int.tsv",
        full_cov="results/GEMMA_cov_all.tsv"
    params:
        genoPCnum = config["GENO_PCnum"]
    conda:
        "../envs/allEnv_GEMMA_withVersions.yml"
    script:
        "../scripts/getFinalCovs.R"

rule get_SNP_loc:
    input:
        finalSNPs = "results/final_geno.pvar"
    output:
        SNPloc = "results/SNPloc.bed"
    shell:
        """grep -v '^#' {input.finalSNPs} | awk -v OFS="\t" '{{print "chr"$1,$2-1,$2,$3}}' > {output.SNPloc}"""

rule get_LOCO_GRMs:
    input:
        plinkFiles = expand("results/final_geno_pruned.{ext}", ext=["pgen", "pvar", "psam"])
    output:
        chrExclBim = temp("results/final_geno_nochr{chromosome}.bim"),
        chrExclBed = temp("results/final_geno_nochr{chromosome}.bed"),
        chrExclFam = temp("results/final_geno_nochr{chromosome}.fam"),
        LOCOgrms = "results/nochr{chromosome}_GRM.sXX.txt"
    params:
        hardCallThresh = config["hardCallThreshold"],
        plinkMem = _plink_mem
    threads: 2
    conda:
        "../envs/allEnv_GEMMA_withVersions.yml"
    # GEMMA can't read pgen, so the pruned SNPs are hard-called into a bed for the GRM (both modes)
    shell:
        r"""
        set -euo pipefail
        plink2 --pfile results/final_geno_pruned --not-chr {wildcards.chromosome} --hard-call-threshold {params.hardCallThresh} --make-bed --threads {threads} --memory {params.plinkMem} --out results/final_geno_nochr{wildcards.chromosome}
        awk -F ' ' '{{if($6 == -9) {{$6 = 1}}; print $0}}' results/final_geno_nochr{wildcards.chromosome}.fam > results/final_geno_nochr{wildcards.chromosome}_tmp && mv results/final_geno_nochr{wildcards.chromosome}_tmp results/final_geno_nochr{wildcards.chromosome}.fam
        gemma -bfile results/final_geno_nochr{wildcards.chromosome} -gk 2 -o nochr{wildcards.chromosome}_GRM -outdir results
        """


# Target for building the genotype-derived files once, to share between runs that differ only
# in expression data or genotypeMode (point their sharedGenoDir at this run's directory):
#   snakemake shared_geno -d /path/to/shared_geno --configfile ... --profile ...
# Builds the hard-call bed too, so the shared files serve both genotype modes.
rule shared_geno:
    input:
        settings = "results/genoSettings.json",
        finalGeno = expand("results/final_geno.{ext}", ext=["pgen", "pvar", "psam"]),
        hardcallBed = expand("results/final_geno.{ext}", ext=["bed", "bim", "fam"]),
        SNPloc = "results/SNPloc.bed",
        genoPCs = "results/final_geno_PCA.eigenvec",
        LOCOgrms = expand("results/nochr{chr}_GRM.sXX.txt", chr=chromosomes)
